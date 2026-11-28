# Changelog

All notable changes to **QTL-seq** are documented in this file.

## [3.0.0] - Unreleased

### Breaking Changes / Migration from v2.x
- **100% Java-free dependencies**:
  - Replaced Trimmomatic with [`fastp`](https://github.com/OpenGene/fastp) for read trimming (**enabled by default** for FASTQ inputs; skip via `--no-trim`). Users who specifically require Trimmomatic should use `QTL-seq <= 2.2.9` (preserved on the `v2` branch).
  - Replaced SnpEff as the primary variant annotator with a built-in pure-Python GFF3/GTF annotator (`-g / --gff`). Legacy SnpEff databases remain supported via optional `-e / --snpEff`.
- **QC-driven `auto` default parameters**:
  - `-d / --min-depth`, `-D / --max-depth`, `-w / --window`, `-s / --step`, `--min-contig-len`, and `fastp -l` now default to `auto`, adapting to sample depth, chromosome size, variant density, and read length; `--seed` defaults to `42`. Pass `--no-auto-params` to restore classic fixed defaults (`-d 8 -D 250 -w 2000 -s 100 --min-contig-len 0`) with out-of-band QC warnings.
  - Resolved parameters, selection rationales, and a copy-pasteable `reproducible_command` are recorded in `summary.json` and `qc/qc_summary.tsv`.
- **`minibwa` default aligner**: Switched default read alignment from `bwa` to [`minibwa`](https://github.com/lh3/minibwa), while retaining `--aligner bwa` and `--aligner bwa-mem2`.
- **Strictly biallelic focus**: Variant calling (`INFO/MQ >= min_mq && N_ALT == 1`) and filtering (`len(AD) == 2`) now focus exclusively on biallelic sites (removing the fragile legacy triallelic branch).
- **Clean-slate modular rewrite**: Rebuilt the package from scratch into clean single-responsibility modules under `qtlseq/` (`cli`, `pipeline`, `autoparams`, `exec`, `preprocess`, `align`, `calling`, `annotate`, `index`, `window`, `qc`, `plotting`), and migrated packaging to PEP 621 `pyproject.toml`.

### Added
- **Two-parent mode (`-p2 / --parent2` and `qtlplot --has-parent2`)**: Enforces opposite homozygous genotypes between Parent 1 and Parent 2 (`0/0` vs `1/1`).
- **Backcross population model (`--pop BC`)**: Supports backcross (`BC1` with `-F 2`, `BC2` with `-F 3`, etc.) null threshold simulations alongside F-generation (`--pop Fn`; `-m` defaults to `0.0` in BC mode and `0.3` in Fn mode).
- **Clean role-based v3 output layout**: Unified `qtlseq` and `qtlplot` around a flat, role-based directory layout (`plots/`, `candidates/`, `tables/`, `qc/`, `vcf/`, `bam/`, `ref/`, `fastq/`, `logs/`, `summary.json`), eliminating QC file duplication and redundant `.p95.tsv`/`.p99.tsv` outlier copies.
- **Runtime QC extraction & parameter diagnostics (`qc/qc_metrics.json`, `qc/qc_summary.tsv`)**: Automatically summarizes FASTQ (`fastp.json` or sampled), BAM (`samtools stats`, `coverage`, `markdup -f`), VCF depth/MQ distributions, and sliding-window variant densities, emitting actionable parameter warnings.
- **Colorblind-safe plots & genome-wide Manhattan view**: Redesigned per-chromosome plots (4-sided editorial frame, Okabe-Ito palette with `>p95` peak highlight, impact markers) and added side-by-side `plots/delta_snp_index_manhattan.<fmt>` with `Other (N)` unplaced contig grouping.
- **Automated reporting & summaries**: Writes `tables/filter_summary.tsv`, `candidates/candidate_regions.tsv`, `candidates/candidate_variants.tsv` (with alleles and gene/impact annotations), and top-level `summary.json`.
- **Workflow & plotting controls**: Added `--resume` state validation, thread-independent `--seed`, `--minibwa-low-mem`, `--chroms`, `--max-contigs`, `--min-contig-len`, and automatic `--dpi` clamping for large figures.
- **Public Python library API**: Exported `PipelineConfig`, `PlotConfig`, `run_full_pipeline`, `run_plot_pipeline`, `VariantAnnotator`, `VariantFilter`, `collect_fastq_metrics`, `collect_bam_metrics`, and `diagnose_parameters`.
- **Interactive viewer (`SNPindexViewer`)**: Added client-side browser and local CLI exploration via [SNPindexViewer](https://yusugihara.github.io/SNPindexViewer/) ([repository](https://github.com/YuSugihara/SNPindexViewer)).

### Improved
- Natural chromosome ordering (`chr1`, `chr2`, ..., `chr10`), low-memory streaming FASTA handling in GFF3/GTF annotation (including GTF `stop_codon`, splice-core priority, and inframe indel stop checks), BAM-only execution without requiring an aligner, and vectorized null simulation with $O(N + W)$ sliding-window smoothing (Python >= 3.9).

## [2.2.9] and earlier
- Legacy pipeline using `bwa`, Trimmomatic, and SnpEff (recommended for users requiring Trimmomatic compatibility).
