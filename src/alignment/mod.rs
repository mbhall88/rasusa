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
        let target_depth = 3;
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
            .map(|r| {
                let rec = r.unwrap();
                // Get name as String from the record
                String::from_utf8_lossy(rec.name().unwrap()).to_string()
            })
            .collect()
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
        use noodles::sam::alignment::io::Write as _;

        // `long` covers 1-150 and `short` 101-110. Depth 3 is never reached, so from position 1
        // fetch should step 100bp to 101 (still inside `long`) and pick up `short` there.
        let dir = tempfile::tempdir().unwrap();
        let bam_path = dir.path().join("in.bam");
        let raw = format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:300\n\
             long\t0\tchr1\t1\t60\t150M\t*\t0\t0\t{}\t*\n\
             short\t0\tchr1\t101\t60\t10M\t*\t0\t0\t{}\t*\n",
            "A".repeat(150),
            "A".repeat(10)
        );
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
        noodles::bam::bai::fs::write(dir.path().join("in.bam.bai"), &index).unwrap();

        let mut names = run_aln_get_reads_result(&bam_path, Some(42), SubsamplingStrategy::Fetch);
        names.sort();
        assert_eq!(names, ["long", "short"]);
    }

    fn write_indexed_bam(dir: &Path, sam: &str) -> PathBuf {
        use noodles::sam::alignment::io::Write as _;

        let bam_path = dir.join("in.bam");
        let mut reader = noodles::sam::io::Reader::new(sam.as_bytes());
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

    // Issue https://github.com/mbhall88/rasusa/issues/246: fetch used to skip any
    // alignment whose QNAME was already selected, so a supplementary (or secondary)
    // record could hide the primary of the same read even when coverage was still
    // below the target.
    #[test]
    fn fetch_keeps_distinct_alignments_that_share_a_read_name() {
        let dir = tempfile::tempdir().unwrap();
        let bam_path = write_indexed_bam(
            dir.path(),
            &format!(
                "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:1000\n\
                 r1\t2048\tc\t1\t60\t200M\t*\t0\t0\t{}\t*\n\
                 r1\t0\tc\t1\t60\t100M\t*\t0\t0\t{}\t*\n",
                "A".repeat(200),
                "A".repeat(100)
            ),
        );

        // The issue reproduced the drop on seeds 1, 4, 5, and 6 of 1..=6.
        for seed in 1..=6 {
            let output = NamedTempFile::new().unwrap();
            let mut aln = Alignment {
                aln: bam_path.clone(),
                output: Some(output.path().to_path_buf()),
                output_format: Some(Format::Bam),
                coverage: 10,
                seed: Some(seed),
                strategy: SubsamplingStrategy::Fetch,
                swap_distance: 5,
                step_size: 1,
                batch_size: 10_000,
                threads: NonZeroUsize::new(1).unwrap(),
            };
            aln.run().expect("Subsampling failed");

            let mut reader = alignment::io::reader::Builder::default()
                .build_from_path(output.path())
                .unwrap();
            let header = reader.read_header().unwrap();
            let mut flags: Vec<u16> = reader
                .records(&header)
                .map(|r| u16::from(r.unwrap().flags().unwrap()))
                .collect();
            flags.sort_unstable();
            assert_eq!(
                flags,
                [0, 2048],
                "seed {seed}: expected primary and supplementary of r1, got {flags:?}"
            );
        }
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
