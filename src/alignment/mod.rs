mod args;
mod fetch;
mod header;
mod io;
mod model;
mod stream;
mod util;

pub use args::{Alignment, SubsamplingStrategy};
pub use header::{is_query_grouped, make_program_id_unique, program_entry};

use std::collections::HashSet;
use std::num::NonZeroUsize;

use anyhow::{Context, Result};
use log::info;
use noodles::sam::Header;
use rustc_hash::FxBuildHasher;

use crate::threading::build_alignment_reader;
use crate::Runner;
use io::AlignmentWriter;
use util::extract_name;

/// Set of read (QNAME) bytes, keyed with a fast non-cryptographic hasher since these are
/// populated/queried heavily in paired-end mate recovery and offer no adversarial-input risk.
pub(super) type NameSet = HashSet<Vec<u8>, FxBuildHasher>;

impl Runner for Alignment {
    fn run(&mut self) -> Result<()> {
        match self.strategy {
            SubsamplingStrategy::Stream => self.run_stream(),
            SubsamplingStrategy::Fetch => self.run_fetch(),
        }
    }
}

impl Alignment {
    // a function which infers data type (paired and or single end) by looking at the first 10 records
    fn check_pair(&self) -> Result<bool> {
        // set up reader. Only the first 10 records are read below, so multithreaded BGZF
        // decoding would pay worker-pool spin-up costs for no benefit - always use 1 thread here.
        let mut reader = build_alignment_reader(&self.aln, NonZeroUsize::new(1).unwrap())?;

        let header = reader.read_header()?;

        // read records only to check what type of the data
        for result in reader.records(&header).take(10) {
            let record = result.context("Failed to parse BAM record")?;
            if record.flags()?.is_segmented() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    // a helper function to calculate target depth based on their input
    fn get_target_depth(&self, is_paired: bool) -> u32 {
        if is_paired {
            // divide the original target by 2 because we will add the mates back later
            (self.coverage / 2).max(1) // in case we hit 0
        } else {
            self.coverage
        }
    }

    // a helper function to scan the file linearly to find mates, only relevent on paired end illumina data
    fn recover_mates(
        &self,
        survivor_names: &mut NameSet,
        header: &Header,
        writer: &mut AlignmentWriter,
    ) -> Result<()> {
        info!("Recovering mates (last segment records)");
        let mut reader = build_alignment_reader(&self.aln, self.threads)?;

        let _ = reader.read_header()?; // skip header

        for result in reader.records(header) {
            let record = result.context("Failed to parse BAM record")?;

            // only care about the last segment (read 2)
            if !record.flags()?.is_last_segment() {
                continue;
            }

            let qname: Vec<u8> = extract_name(&record);

            if survivor_names.contains(&qname) {
                writer
                    .write_record(header, &record)
                    .context("Failed to write mate records")?;
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use noodles::sam::alignment::RecordBuf;
    use noodles_util::alignment;
    use noodles_util::alignment::io::Format;
    use std::path::{Path, PathBuf};
    use tempfile::NamedTempFile;

    // because it doesn't require index anymore
    // helper function to run subsamping aln and get the resulted read names
    fn run_aln_get_reads_result(
        input: &Path,
        seed: Option<u64>,
        strategy: SubsamplingStrategy,
    ) -> Vec<String> {
        run_aln_get_reads_result_with_threads(input, seed, strategy, NonZeroUsize::new(1).unwrap())
    }

    // as above, but with a configurable thread count - used to check that `--threads` doesn't
    // change which records get selected, only how the BAM is (de)compressed.
    fn run_aln_get_reads_result_with_threads(
        input: &Path,
        seed: Option<u64>,
        strategy: SubsamplingStrategy,
        threads: NonZeroUsize,
    ) -> Vec<String> {
        run_aln_get_records(input, 3, seed, strategy, threads)
            .iter()
            .map(|rec| String::from_utf8_lossy(rec.name().unwrap()).to_string())
            .collect()
    }

    // run aln at the given depth and get the full records that were written
    fn run_aln_get_records(
        input: &Path,
        target_depth: u32,
        seed: Option<u64>,
        strategy: SubsamplingStrategy,
        threads: NonZeroUsize,
    ) -> Vec<RecordBuf> {
        let out = NamedTempFile::new().unwrap();

        let mut aln1 = Alignment {
            aln: input.to_path_buf(),
            output: Some(out.path().to_path_buf()),
            output_format: Some(Format::Bam),
            coverage: target_depth,
            seed,
            strategy,
            swap_distance: 5,
            step_size: 100,
            batch_size: 10_000,
            threads,
        };

        aln1.run().expect("Subsampling failed");

        let mut reader = alignment::io::reader::Builder::default()
            .build_from_path(out.path())
            .unwrap();
        let header = reader.read_header().unwrap();

        reader
            .records(&header)
            .map(|r| RecordBuf::try_from_alignment_record(&header, &r.unwrap()).unwrap())
            .collect()
    }

    // write an indexed BAM with a single 20kb reference (chr1) from (name, flags, start, cigar)
    // tuples, which must be sorted by start
    fn write_indexed_bam(dir: &Path, alignments: &[(&str, u16, usize, &str)]) -> PathBuf {
        use noodles::sam::alignment::io::Write as _;

        let mut raw = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20000\n");
        for (name, flags, start, cigar) in alignments {
            raw.push_str(&format!(
                "{name}\t{flags}\tchr1\t{start}\t60\t{cigar}\t*\t0\t0\t*\t*\n"
            ));
        }

        let bam_path = dir.join("in.bam");
        let mut reader = noodles::sam::io::Reader::new(raw.as_bytes());
        let header = reader.read_header().unwrap();
        let mut writer = noodles::bam::io::Writer::new(std::fs::File::create(&bam_path).unwrap());
        writer.write_header(&header).unwrap();
        for record in reader.record_bufs(&header) {
            writer
                .write_alignment_record(&header, &record.unwrap())
                .unwrap();
        }
        writer.try_finish().unwrap();
        drop(writer);
        let index = noodles::bam::fs::index(&bam_path).unwrap();
        noodles::bam::bai::fs::write(dir.join("in.bam.bai"), &index).unwrap();

        bam_path
    }

    // sorted (name, flags, start) of the alignments fetch keeps
    fn fetch_kept(input: &Path, target_depth: u32, seed: u64) -> Vec<(String, u16, usize)> {
        let mut kept: Vec<_> = run_aln_get_records(
            input,
            target_depth,
            Some(seed),
            SubsamplingStrategy::Fetch,
            NonZeroUsize::new(1).unwrap(),
        )
        .iter()
        .map(|rec| {
            (
                String::from_utf8_lossy(rec.name().unwrap()).to_string(),
                rec.flags().bits(),
                rec.alignment_start().unwrap().get(),
            )
        })
        .collect();
        kept.sort();
        kept
    }

    #[test]
    fn test_reproducibility_stream_same_seed() {
        let input_path = Path::new("tests/cases/test.bam");
        let seed = Some(2109);

        let names1 = run_aln_get_reads_result(input_path, seed, SubsamplingStrategy::Stream);
        let names2 = run_aln_get_reads_result(input_path, seed, SubsamplingStrategy::Stream);

        // comapre the length and the read names
        assert_eq!(names1.len(), names2.len(), "Different read count");
        assert_eq!(names1, names2, "Different reads selected")
    }

    #[test]
    fn threads_4_and_threads_1_yield_identical_decoded_records_stream() {
        let input_path = Path::new("tests/cases/test.bam");
        let seed = Some(2109);

        let mut names1 = run_aln_get_reads_result_with_threads(
            input_path,
            seed,
            SubsamplingStrategy::Stream,
            NonZeroUsize::new(1).unwrap(),
        );
        let mut names4 = run_aln_get_reads_result_with_threads(
            input_path,
            seed,
            SubsamplingStrategy::Stream,
            NonZeroUsize::new(4).unwrap(),
        );

        // compare the sorted read set, not raw bytes - multithreaded BGZF reframes blocks
        // differently, so the compressed bytes legitimately differ even though the decoded
        // records don't.
        names1.sort();
        names4.sort();
        assert_eq!(names1, names4);
    }

    #[test]
    fn fetch_honours_step_size_while_below_coverage() {
        // `long` covers 1-150 and `short` 101-110. Depth 3 is never reached, so from position 1
        // fetch should step 100bp to 101 (still inside `long`) and pick up `short` there.
        let dir = tempfile::tempdir().unwrap();
        let bam_path = write_indexed_bam(
            dir.path(),
            &[("long", 0, 1, "150M"), ("short", 0, 101, "10M")],
        );

        let mut names = run_aln_get_reads_result(&bam_path, Some(42), SubsamplingStrategy::Fetch);
        names.sort();
        assert_eq!(names, ["long", "short"]);
    }

    #[test]
    fn fetch_keeps_overlapping_alignments_of_the_same_read() {
        // see issue #246
        let dir = tempfile::tempdir().unwrap();
        let bam_path =
            write_indexed_bam(dir.path(), &[("r1", 2048, 1, "200M"), ("r1", 0, 1, "100M")]);

        for seed in 1..=6 {
            assert_eq!(
                fetch_kept(&bam_path, 10, seed),
                [("r1".to_string(), 0, 1), ("r1".to_string(), 2048, 1)],
                "seed {seed}"
            );
        }
    }

    #[test]
    fn fetch_distinguishes_alignments_of_the_same_read_by_cigar() {
        // `r1` has two copies of a repeat that both align to 1-15000. At depth 2, when `other` is
        // selected at position 1 so is only one of the `r1` alignments. `other` ends after the
        // first 10kb batch, so the cache is refilled at 10501, where the remaining `r1` alignment
        // must not be mistaken for the one that is already selected.
        let dir = tempfile::tempdir().unwrap();
        let bam_path = write_indexed_bam(
            dir.path(),
            &[
                ("other", 0, 1, "10500M"),
                ("r1", 2048, 1, "100H15000M300H"),
                ("r1", 2048, 1, "300H15000M100H"),
            ],
        );

        let mut n_with_other = 0;
        for seed in 1..=10 {
            let kept = fetch_kept(&bam_path, 2, seed);
            if kept.iter().any(|(name, _, _)| name == "other") {
                n_with_other += 1;
                assert_eq!(kept.len(), 3, "seed {seed}: {kept:?}");
            }
        }
        assert!(n_with_other > 0);
    }

    #[test]
    fn fetch_writes_alignment_spanning_batch_cache_refill_once() {
        // the primary is selected from the first 10kb batch and still active when the cache is
        // refilled, at which point its supplementary is seen for the first time
        let dir = tempfile::tempdir().unwrap();
        let bam_path = write_indexed_bam(
            dir.path(),
            &[("r1", 0, 1, "15000M"), ("r1", 2048, 12000, "500M")],
        );

        assert_eq!(
            fetch_kept(&bam_path, 3, 42),
            [("r1".to_string(), 0, 1), ("r1".to_string(), 2048, 12000)]
        );
    }

    #[test]
    fn fetch_keeps_every_mapped_alignment_when_coverage_exceeds_input() {
        let input = Path::new("tests/cases/test.bam");
        let mut reader = alignment::io::reader::Builder::default()
            .build_from_path(input)
            .unwrap();
        let header = reader.read_header().unwrap();
        let mut expected: Vec<_> = reader
            .records(&header)
            .map(|r| RecordBuf::try_from_alignment_record(&header, &r.unwrap()).unwrap())
            .filter(|rec| !rec.flags().is_unmapped())
            .map(|rec| {
                (
                    String::from_utf8_lossy(rec.name().unwrap()).to_string(),
                    rec.flags().bits(),
                    rec.alignment_start().unwrap().get(),
                )
            })
            .collect();
        expected.sort();

        assert_eq!(fetch_kept(input, 50, 1), expected);
    }

    #[test]
    fn test_reproducibility_fetch_same_seed() {
        let input_path = Path::new("tests/cases/test.bam");
        let seed = Some(2109);

        let names1 = run_aln_get_reads_result(input_path, seed, SubsamplingStrategy::Fetch);
        let names2 = run_aln_get_reads_result(input_path, seed, SubsamplingStrategy::Fetch);

        // comapre the length and the read names
        assert_eq!(names1.len(), names2.len(), "Different read count");
        assert_eq!(names1, names2, "Different reads selected")
    }

    #[test]
    fn test_reproducibility_stream_diff_seed() {
        let input_path = Path::new("tests/cases/test.bam");
        let seed1 = Some(21);
        let seed2 = Some(9);

        let names1 = run_aln_get_reads_result(input_path, seed1, SubsamplingStrategy::Stream);
        let names2 = run_aln_get_reads_result(input_path, seed2, SubsamplingStrategy::Stream);

        // comapre the length and the read names
        assert_ne!(names1, names2, "Same reads selected")
    }

    #[test]
    fn test_reproducibility_fetch_diff_seed() {
        let input_path = Path::new("tests/cases/test.bam");
        let seed1 = Some(21);
        let seed2 = Some(9);

        let names1 = run_aln_get_reads_result(input_path, seed1, SubsamplingStrategy::Fetch);
        let names2 = run_aln_get_reads_result(input_path, seed2, SubsamplingStrategy::Fetch);

        // comapre the length and the read names
        assert_ne!(names1, names2, "Same reads selected")
    }

    #[test]
    fn unknown_input_extension_fails() {
        let input = Path::new("tests/cases/test");

        let mut aln = Alignment {
            aln: input.to_path_buf(),
            output: None,
            output_format: Some(Format::Bam),
            coverage: 2,
            seed: Some(2109),
            strategy: SubsamplingStrategy::Stream,
            swap_distance: 5,
            step_size: 100, // not used
            batch_size: 10_000,
            threads: NonZeroUsize::new(1).unwrap(),
        };
        assert!(aln.run().is_err());
    }

    #[test]
    fn unknown_output_extension_fails() {
        let input = Path::new("tests/cases/test.bam");
        let output = Path::new("tests/cases/result");

        let mut aln = Alignment {
            aln: input.to_path_buf(),
            output: Some(output.to_path_buf()),
            output_format: None,
            coverage: 2,
            seed: Some(2109),
            strategy: SubsamplingStrategy::Stream,
            swap_distance: 5,
            step_size: 100, // not used
            batch_size: 10_000,
            threads: NonZeroUsize::new(1).unwrap(),
        };
        assert!(aln.run().is_err());
    }

    #[test]
    fn test_paired_end_retention_stream() {
        let input_path = PathBuf::from("tests/cases/test.paired.bam");

        let target_depth: u32 = 2;
        let output = NamedTempFile::new().unwrap();

        // subsample to 2x depth
        let mut align = Alignment {
            aln: input_path,
            output: Some(output.path().to_path_buf()),
            output_format: Some(Format::Bam),
            coverage: target_depth,
            seed: Some(2109),
            strategy: SubsamplingStrategy::Stream,
            swap_distance: 5,
            step_size: 100,
            batch_size: 1000,
            threads: NonZeroUsize::new(1).unwrap(),
        };

        align.run().expect("Subsampling failed");

        // verify
        let mut reader = alignment::io::reader::Builder::default()
            .build_from_path(output.path())
            .unwrap();
        // read the header, get the length of chromosome
        let header = reader.read_header().unwrap();

        let mut r1_names: Vec<String> = Vec::new();
        let mut r2_names: Vec<String> = Vec::new();

        for result in reader.records(&header) {
            let record = result.unwrap();
            let name = record.name().unwrap().to_string();
            let flags = record.flags().unwrap();

            if flags.is_first_segment() {
                r1_names.push(name);
            } else if flags.is_last_segment() {
                r2_names.push(name);
            }
        }
        // make sure r1 and r2 names are identical because they come from the same template, sam spec guarantees this
        // read more: https://samtools.github.io/hts-specs/SAMv1.pdf
        r1_names.sort();
        r2_names.sort();
        assert_eq!(r1_names, r2_names, "Mismatch!");
    }

    #[test]
    fn test_paired_end_retention_fetch() {
        let input_path = PathBuf::from("tests/cases/test.paired.bam");

        let target_depth: u32 = 2;
        let output = NamedTempFile::new().unwrap();

        // subsample to 2x depth
        let mut align = Alignment {
            aln: input_path,
            output: Some(output.path().to_path_buf()),
            output_format: Some(Format::Bam),
            coverage: target_depth,
            seed: Some(2109),
            strategy: SubsamplingStrategy::Fetch,
            swap_distance: 5,
            step_size: 100,
            batch_size: 10000,
            threads: NonZeroUsize::new(1).unwrap(),
        };

        align.run().expect("Subsampling failed");

        // verify
        let mut reader = alignment::io::reader::Builder::default()
            .build_from_path(output.path())
            .unwrap();
        // read the header, get the length of chromosome
        let header = reader.read_header().unwrap();

        let mut r1_names: Vec<String> = Vec::new();
        let mut r2_names: Vec<String> = Vec::new();

        for result in reader.records(&header) {
            let record = result.unwrap();
            let name = record.name().unwrap().to_string();
            let flags = record.flags().unwrap();

            if flags.is_first_segment() {
                r1_names.push(name);
            } else if flags.is_last_segment() {
                r2_names.push(name);
            }
        }
        // make sure r1 and r2 names are identical because they come from the same template, sam spec guarantees this
        // read more: https://samtools.github.io/hts-specs/SAMv1.pdf
        r1_names.sort();
        r2_names.sort();

        assert_eq!(r1_names, r2_names, "Mismatch!");
    }
}
