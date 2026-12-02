# Changelog

## [2.2.2] - 02-12-2026
### Added
- **Plotting:** `upset-plot` supports PNG, PDF, and SVG output selected by the `--out` filename extension.
- **Plotting:** UpSet plot height scales with the number of samples for more readable matrix rows and labels.
- **Plotting:** `upset-plot` accepts `--skip-single-dots` to omit single-sample intersections from the plot.
- **Module:** `core-range-detector` supports optional `--soft-core` classification for ranges present in all but approximately 5% of genomes. For 30 genomes, ranges present in 28-29 genomes are soft-core.
- **Module:** `hapclusters` clusters near-identical haplotypes within each reference range (canonical k-mers, Mash distance, complete linkage; default `--max-dist 0.001`). Sequences are read from the PHG AGC archive using the hVCF regions, in memory, with an MD5 check of single-region haplotypes; `--from-distances` re-clusters without AGC.
- **Plotting:** `haplopainting --hap-clusters` continues conserved blocks through near-identical haplotypes of the same cluster and reports `n_ranges_near_identical` per block.
- **Plotting:** `haplopainting --conserve-blocks` relabels imputed paths with the fewest donor changes when several pangenome genotypes carry the same haplotype, and writes `plots/conserved_blocks.tsv`.
- **Plotting:** Core-range analysis plots scale their width to the number of genome-count categories and rotate bar-chart labels to improve readability in large pangenomes.

### Changed
- **Plotting:** `haplopainting` x-axis padding is proportional to the plotted length (short chromosomes and regions were padded by a fixed 0.5 Mb).
- **Plotting:** `haplopainting` uses a palette of distinct colours without repeats (two genotypes previously shared `#ffd92f`), and imputed genotypes no longer use up palette slots.
- **Module:** UpSet processing reads input in chunks and uses compact integer membership masks to reduce memory use and accelerate intersection aggregation.
- **Module:** Optimized UpSet matrix rendering.

## [2.2.1] - 23-09-2026
### Added
- **Module:** `plot-imputed-hvcf` accepts optional `--imputed-bed` and `--reference-bed` inputs alongside hVCF files.
- **Plotting:** BED tracks use reference coordinates, preserve empty `.` regions, and warn when reference BED rows lack genome values.

### Changed
- **CLI:** `plot-imputed-hvcf` now uses explicit `--pangenome-hvcf-folder`, `--imputed-hvcf`, and `--reference-hvcf` options.

## [2.2.0] - 23-09-2026
### Added
- **CLI:** `mask-unsure-imputed-haplotypes` masks imputed BED haplotypes with insufficient read support and can generate confidence plots.
- **Example database:** Added a runnable low-read-support masking workflow and generated example outputs.

### Fixed
- **Packaging:** Updated the PEP 621 license declaration so modern setuptools can build the package.

## [2.1.1] - 20-05-2026
### Changed
- **Module:** `haplopainting` now supports output plot formats `png`, `pdf`, and `svg` via `-f/--format`.
- **Module:** `core-range-detector`  fixed bug

## [2.1.0] - 19-05-2026
### Added
- **CLI:** `upset-plot` command to generate UpSet plots from `hapIDranges.tsv`.
- **Module:** `core-range-detector` now supports output plot formats `png`, `pdf`, and `svg` via `-f/--format`.

### Changed
- **README:** improved documentation and updated example images for plotting and analysis commands.

## [2.0.0] - 19-01-2026
### Added
- Created `CHANGELOG.md` to track version history.
- **Core CLI:** `phgtools` now uses `cli.py` with argument parsing and rich UI.
- **UI:** Added `rich` library for beautiful terminal output and help menus.
- **CLI:** Added `--version` flag to display package version.
- **CLI:** Added `--check-setup` flag to verify all dependencies are installed.
- **Module:** Added `hvcf2bed` for converting hVCF files to BED format.
- **Module:** Added `haplopainting` for visualizing haplotype blocks.
- **Module:** Added `vcf-distance` for calculating and plotting distance matrices (uses g.vcf files, outputs matrix + clustered heatmap with dendrogram).
- **Module:** Added `manage-hbed-inversions` for extracting, collapsing, summarizing, and plotting inversion blocks from `.h.bed` files.

### Changed
- Refactored all scripts to use `src` layout structure.
- Updated `pyproject.toml` to replace `setup.py`.
- **Module:** `check-imputated-haplotype` - improved data management, prints summary, calculates % in bp coverage, updated plotting.
- **Module:** `plot-imputed-hvcf` - now uses matplotlib instead of pygenometracks (faster and cleaner). Added verbose flag with summary output.
- **Module:** `check-setup` - updated to check only required dependencies (removed phg, bcftools, agc, anchorwave, tiledb, perl, pygenometracks).
- **Dependencies:** Added `seaborn` to requirements. Removed `pygenometracks` dependency.
- **README:** Complete rewrite with updated documentation for all modules.
- **EXAMPLE DATABASE:** New example database with documentation along all pipeline, creating a PHG database from scratch and to take advantage of the phgtools.

### Removed
- **Module:** `plot-pangenome-chromosomes` - functionality replaced by `haplopainting`.
- **Dependency:** Removed `pygenometracks` - no longer needed.

### Fixed
- Fixed regex matching issue in `hvcf2bed` regarding duplicate checksums.
- Fixed `ImportError` issues by standardizing the package structure.


# Previous Versions

## [1.2.0] - 2025-04-02
### Added
- **Module:** `fastaFromKey` - extract FASTA sequences from ranges using MD5 keys.
- **Module:** `CheckSetup` - validate dependencies and system requirements.
- **Module:** `RangePangenomeEvolution` - study range acquisition patterns during genome addition.
- **Module:** `GenomeIntersection` - analyze genome intersection metrics and identity percentages.
- **Module:** `CoreRangeDetector` - identify and visualize core, unique, and accessory genomic ranges.
- **Module:** `GenomeIntersectionFromMapKmers` - process PHGv2 map_kmers output for genome analysis.
- **Module:** `PlotImputedHvcf` - create ideogram visualizations of imputed h.VCF files.
- **Module:** `PlotPangenomeChromosomes` - visualize pangenome haplotypes across chromosomes.
- **Module:** `CheckHaplotypeAllelesInPangenome` - query hapIDranges.tsv files for overlapping genomic ranges.
