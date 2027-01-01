# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/), and
this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [5.1.2](https://github.com/mbhall88/rasusa/compare/5.1.1...5.1.2) (2027-01-01)


### Bug Fixes

* **aln:** honour --step-size in fetch while below coverage ([#245](https://github.com/mbhall88/rasusa/issues/245)) ([f347fa3](https://github.com/mbhall88/rasusa/commit/f347fa3bfff4bef394b39e0dcca9452869e68b78))
* **aln:** stop fetch dropping overlapping alignments of the same read ([#250](https://github.com/mbhall88/rasusa/issues/250)) ([45dc373](https://github.com/mbhall88/rasusa/commit/45dc373433b67cb8af8cb4ba65c40e7f0efe10da)), refs [#246](https://github.com/mbhall88/rasusa/issues/246)


### Documentation

* **out-of-scope:** drop stdout workaround fixed in 5.1.1 ([#243](https://github.com/mbhall88/rasusa/issues/243)) ([9a33332](https://github.com/mbhall88/rasusa/commit/9a333322b051a15548ae8fe331c278ede9a255ef))

## [5.1.1](https://github.com/mbhall88/rasusa/compare/5.1.0...5.1.1) (2026-11-20)


### Bug Fixes

* **reads:** honour explicit -O fastq/fasta for SAM/BAM/CRAM input ([#241](https://github.com/mbhall88/rasusa/issues/241)) ([8cef528](https://github.com/mbhall88/rasusa/commit/8cef52891cd685e5e58b38ba72298eefd0dadbad))

## [5.1.0](https://github.com/mbhall88/rasusa/compare/5.0.1...5.1.0) (2026-07-31)


### Features

* **reads:** one-pass probability-based fraction subsampling ([#221](https://github.com/mbhall88/rasusa/issues/221)) ([b686d64](https://github.com/mbhall88/rasusa/commit/b686d64509867edcc530c6c28ad410c957363071))

## [5.0.1](https://github.com/mbhall88/rasusa/compare/5.0.0...5.0.1) (2026-07-24)


### Bug Fixes

* **bench:** correctly identify the rasusa command in README tables ([#206](https://github.com/mbhall88/rasusa/issues/206)) ([50e455a](https://github.com/mbhall88/rasusa/commit/50e455a2034079cb58ad6dfcda091ce07721d67b))

## [5.0.0](https://github.com/mbhall88/rasusa/compare/4.1.0...5.0.0) (2026-07-24)


### ⚠ BREAKING CHANGES

* seeded --num/--frac subsampling now selects a different subset of reads than v4.x for the same --seed, since selection no longer shuffles the full read-index list. --bases and --coverage subsampling are unaffected. See the README's "Random seed" section for details.

### Features

* O(k) sample-aware selection for --num/--frac ([7e52505](https://github.com/mbhall88/rasusa/commit/7e52505e7465156d937395077683a34ea400f92c)), closes [#180](https://github.com/mbhall88/rasusa/issues/180)
* **threading:** add --threads/-@ for multithreaded BAM (de)compression ([e647de6](https://github.com/mbhall88/rasusa/commit/e647de6129127dde7041cce23e2baf33a3df9571))


### Bug Fixes

* **reads:** remove panic/exit hazards + add in-process test seam ([ecf1daf](https://github.com/mbhall88/rasusa/commit/ecf1daf14afefffa8debb774cf9c7903dab6d0ee)), closes [#174](https://github.com/mbhall88/rasusa/issues/174)


### Performance Improvements

* **alignment:** replace ScoredRead with lightweight MappedRead domain type ([27ad94d](https://github.com/mbhall88/rasusa/commit/27ad94df8dfe81196bdda717366dc2f02c505fbe)), closes [#176](https://github.com/mbhall88/rasusa/issues/176)
* **reads:** buffer stdout output + dedupe base-length summation ([2907f25](https://github.com/mbhall88/rasusa/commit/2907f2584d3dfd64000696c767d19aeecb496081)), closes [#173](https://github.com/mbhall88/rasusa/issues/173)

## [4.1.0](https://github.com/mbhall88/rasusa/compare/4.0.0...4.1.0) (2026-04-28)


### Features

* **cite:** add 2026 alignment subsampling paper ([3483366](https://github.com/mbhall88/rasusa/commit/348336656a58f0b7ab5f10d2a919305e02d63b0b))

## [4.0.0](https://github.com/mbhall88/rasusa/compare/3.0.0...4.0.0) (2026-04-01)


### ⚠ BREAKING CHANGES

* **reads:** --output-type has been renamed to --compress-type (-Z) for the reads subcommand. The -O short flag is now used for --output-format.

### Features

* **reads:** support unaligned SAM/BAM/CRAM and refactor CLI flags ([771b388](https://github.com/mbhall88/rasusa/commit/771b3887fea6c35417e4d338ecd8a421600f5a3b))

## [3.0.0](https://github.com/mbhall88/rasusa/compare/2.2.2...3.0.0) (2026-02-19)


### ⚠ BREAKING CHANGES

* **deps:** Subsampling results for a fixed seed will differ from versions < 3.0.0. This is caused by internal algorithmic changes in the rand crate (0.8.5 -> 0.10.0) and requires a major version bump.

### Features

* **deps:** upgrade rand to 0.10.0 and rand_pcg to 0.10.1 ([#129](https://github.com/mbhall88/rasusa/issues/129)) ([23f330a](https://github.com/mbhall88/rasusa/commit/23f330a7ede2606611a2520303bd34c983193053))
* implement sweep-line algorithm for BAM downsampling ([f0dada6](https://github.com/mbhall88/rasusa/commit/f0dada6a1ef7688b4ba2835baf3ae486d3e61f8c))

## [2.2.2](https://github.com/mbhall88/rasusa/compare/2.2.1...2.2.2) (2025-09-09)


### Reverts

* **ci:** rollback release workflow for building binaries ([1dc12d1](https://github.com/mbhall88/rasusa/commit/1dc12d1d32a1bba5d9ec769bd905c23d998bc167))

## [2.2.1](https://github.com/mbhall88/rasusa/compare/2.2.0...v2.2.1) (2025-09-09)


### Reverts

* **deps:** rollback rust-htslib to 0.46.0 ([81023d6](https://github.com/mbhall88/rasusa/commit/81023d6fe0550fc9ae607a0fc7bfe16f1f012916))

## [2.2.0](https://github.com/mbhall88/rasusa/compare/2.1.1...v2.2.0) (2025-09-05)


### Features

* add `--strict` to error if target coverage is not possible ([b69142f](https://github.com/mbhall88/rasusa/commit/b69142f2d0a9c164539b083e481ca915c954f8ad)), closes [#81](https://github.com/mbhall88/rasusa/issues/81)

## [2.1.1](https://github.com/mbhall88/rasusa/compare/2.1.0...2.1.1) (2025-07-25)


### Bug Fixes

* improper shuffling of records with same position in aln subcommand ([d0264ae](https://github.com/mbhall88/rasusa/commit/d0264ae456d65a68bfbc919205bbdee0928cec4b)), closes [#76](https://github.com/mbhall88/rasusa/issues/76)

## [2.1.0](https://github.com/mbhall88/rasusa/compare/2.0.0...2.1.0) (2024-08-19)


### Features

* [aln] add program (`@PG`) entry to header ([0123e54](https://github.com/mbhall88/rasusa/commit/0123e548a70c90fd47200ac5f842f7d844f4bfe3))
* log seed used when --seed not passed ([6e1f37d](https://github.com/mbhall88/rasusa/commit/6e1f37dfe9c2fad606670a15c2de3c2eb667d105))

## [2.0.0](https://github.com/mbhall88/rasusa/compare/1.0.0...2.0.0) (2024-05-03)


### ⚠ BREAKING CHANGES

* paired reads require --output once for each file

### Bug Fixes

* paired reads require --output once for each file ([1427a0b](https://github.com/mbhall88/rasusa/commit/1427a0bd85c1a1b731d23c4b830bbcf7eb49e125))

## [1.0.0](https://github.com/mbhall88/rasusa/compare/0.8.0...1.0.0) (2024-04-29)


### ⚠ BREAKING CHANGES

* move fastq functionality to `reads` subcommand

### Features

* add `cite` command to get citation ([db17612](https://github.com/mbhall88/rasusa/commit/db17612e35d39c2d2b26bebb0b0632de4ade7206))
* add subcommand `aln` to subsample alignments ([b92979a](https://github.com/mbhall88/rasusa/commit/b92979a3165c73c1b40d3661d6dd8ea21099b3e7))
* move fastq functionality to `reads` subcommand ([f48d47b](https://github.com/mbhall88/rasusa/commit/f48d47b5ad26aff767ca52a572f8e442690e5e1c))


### Bug Fixes

* deal with chromosomes with no alignments ([14aa15e](https://github.com/mbhall88/rasusa/commit/14aa15efeed3691adc4cfd20ac0fc4bfb8ec6f87))

## [0.8.0](https://github.com/mbhall88/rasusa/compare/0.7.1...0.8.0) (2024-01-03)


### Features

* add logging message with coverage of input before downsampling ([79445fc](https://github.com/mbhall88/rasusa/commit/79445fc8b40302ed197f8330e61a797b81a47db6))
* support ztsd ([cfa50f8](https://github.com/mbhall88/rasusa/commit/cfa50f8aca00d6e2321ca45ea09579b95da25f7f))
* use default compression level for compression output type ([cfa50f8](https://github.com/mbhall88/rasusa/commit/cfa50f8aca00d6e2321ca45ea09579b95da25f7f))


### Bug Fixes

* update logging so colour not sent to file ([bc62c3f](https://github.com/mbhall88/rasusa/commit/bc62c3fb4db2b9de903440a2d2a9ef9c7a06107f))

## [Unreleased]

## [0.7.1]

### Added

- Install script and support for more binary triple targets

### Changed

- Updated needletail dependecy due to dependency deprecation

## [0.7.0]

### Added

- Fraction (`--frac`) and number (`--num`) options. This allows users to replicate the
  functionality of `seqtk sample` [[#34][34]]

## [0.6.1]

### Added

- Warning if the actual coverage of the file(s) is less than the requested coverage
  [[#36][36]]
- JOSS manuscript

### Changed

- Use `rasusa` as the entry command for docker container [[#35][35]]

## [0.6.0]

### Addedd

- `--bases` option to allow for manually setting the target number of bases to keep
  [[#30][30]]
- `--genome-size` can now take a FASTA/Q index file and the sum of all reference
  sequences will be used as the genome size [[#31][31]]

## [0.5.0]

### Added

- Support for LZMA, Bzip, and Gzip output compression (thanks to
  [`niffler`](https://github.com/luizirber/niffler/)). This is either inferred from the
  file extension or manually via the `-O` option.
- Option to specify the compression level for the output via `-l`

### Changed

- Use a `Vec<bool>` instead of `HashSet` to store the indices of reads to keep. This
  gives a nice little speedup (see [#28][28]), A big thank you to
  [@natir](https://github.com/natir) for this.

### Fixed

- Restore compression of output files [[#27][27]]

## [0.4.2]

### Fixed

- I had stupidly forgetten to merge the fix for [#22][22] onto master 🤦

## [0.4.1]

### Fixes

- Releasing cross-compiled binaries didn't work for version 0.4.0
- Docker image is now correctly built

## [0.4.0]

### Changed

- Switch from using `snafu` and `failure` for error handling to `anyhow` and
  `thiserror`. Based on the procedure outlined in [this excellent blog
  post][error-blog].
- Switched fasta/q parsing to use [needletail](https://github.com/onecodex/needletail)
  instead of rust-bio. See [benchmark] for improvement in runtimes.
- Changed the way Illumina paired reads are subsampled. Previously, there was an
  assumption made that the reads of a pair were both the same length as the R1 read. We
  are now more careful and look at each read's length individually [[#22][22]]
- Moved container hosting to quay.io

## [0.3.0]

Version 0.3.0 may give different results to previous versions. If so, the differences
will likely be a handful of extra reads (possibly none). The reason for this is
`--coverage` is now treated as a float. Previously we immediately round coverage down to
the nearest integer. As the number of reads to keep is based on the target total number
of bases, which is coverage * genome size. So if coverage is 10.7 and genome size is
100, previously our target number of bases would have been 1000, whereas now, it would
be 1070.

### Changed

- `--coverage` is now treated as a `f32` instead of being converted immediately to an
  integer [#19][19].
- Updated `rust-bio` to version 0.31.0. This means `rasusa` now handles wrapped fastq
  files.
- Preallocate fastx records instead of using iterator. Gives marginal speedup.
- Added `bash` to the docker image b47a8b75943098bdd845b7758cf2eab01ef5a3d8

## [0.2.0]

### Added

- Support paired Illumina [#15](https://github.com/mbhall88/rasusa/issues/15)

[0.2.0]: https://github.com/mbhall88/rasusa/releases/tag/0.2.0

[0.3.0]: https://github.com/mbhall88/rasusa/releases/tag/0.3.0

[0.4.0]: https://github.com/mbhall88/rasusa/releases/tag/0.4.0

[0.4.1]: https://github.com/mbhall88/rasusa/releases/tag/0.4.1

[0.4.2]: https://github.com/mbhall88/rasusa/releases/tag/0.4.2

[0.5.0]: https://github.com/mbhall88/rasusa/releases/tag/0.5.0

[0.6.0]: https://github.com/mbhall88/rasusa/releases/tag/0.6.0

[0.6.1]: https://github.com/mbhall88/rasusa/releases/tag/0.6.1

[0.7.0]: https://github.com/mbhall88/rasusa/compare/0.6.1...0.7.0

[0.7.1]: https://github.com/mbhall88/rasusa/compare/0.7.0...0.7.1

[19]: https://github.com/mbhall88/rasusa/issues/19

[22]: https://github.com/mbhall88/rasusa/issues/22

[27]: https://github.com/mbhall88/rasusa/issues/27

[28]: https://github.com/mbhall88/rasusa/pull/28

[30]: https://github.com/mbhall88/rasusa/issues/30

[31]: https://github.com/mbhall88/rasusa/issues/31

[34]: https://github.com/mbhall88/rasusa/issues/34

[35]: https://github.com/mbhall88/rasusa/issues/35

[36]: https://github.com/mbhall88/rasusa/issues/36

[benchmark]: https://github.com/mbhall88/rasusa#benchmark

[error-blog]: https://nick.groenen.me/posts/rust-error-handling/

[unreleased]: https://github.com/mbhall88/rasusa/compare/0.7.0...HEAD
