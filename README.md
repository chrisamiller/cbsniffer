# cbsniffer

Native R/Bioconductor implementation of [cb_sniffer](https://github.com/sridnona/cb_sniffer) for single-cell variant allele counting directly from indexed BAM or CRAM files, built in C++17 on top of `Rhtslib`.

Run variant genotyping right next to **Seurat** (v4 or v5) or **SingleCellExperiment** without calling external Python or CLI tools.

## Features

- **Full feature parity with `cb_sniffer.py`:**
  - SNVs, MNPs, insertions, deletions (dash or VCF style), and complex unequal-length substitutions.
  - Clean CIGAR calling on the fast path, repeat-aware left/right alignment (with dynamic `RefWindow` widening up to 8 kb), and local Gotoh Smith-Waterman haplotype realignment (`MIN_MARGIN = 3`, third-allele rejection).
  - Exact `htslib`-compatible `MateOverlap` quality resolution for paired-end reads, primary-over-supplementary deduplication, and 75% UMI consensus calling.
  - **scATAC-seq mode** (`atac = TRUE`): counts each fragment once and skips PCR duplicates, secondary, and QC-fail reads.
  - **Custom BAM tags** (`cell_tag`, `umi_tag`): supports 10x Genomics (`CB`/`UB`), Visium HD (`sb`/`UB`), PacBio (`CB`/`XM`), Drop-seq (`XC`/`XM`), BD Rhapsody (`CB`/`MA`, including integer tags), DRAGEN (`XB`/`RX`), and Parse (`CB`/`pN`).
  - **Input flexibility:** VCF, gzipped/bgzipped VCF, BCF (no index needed), cb_sniffer TSV (with strict 1-based allele/coordinate validation), or in-memory `data.frame`, `GRanges`, and `VRanges`.
  - **Outputs:** Bioconductor `SingleCellExperiment` with sparse `dgCMatrix` `alt` and `ref` assays, Seurat v4/v5 attachment (`sniffSeurat()`, `addVariantsToSeurat()`), 4-state cell calls (`callVariantCells()`), and legacy TSV / 10x Matrix Market exporters (`writeSnifferTsv()`, `writeSnifferMtx()`).
- **Performance:** C++17 HTSlib streaming with coordinate sorting, nearby-site fetch coalescing, per-variant realignment memoization, and `BiocParallel` chunk parallelism.
- **Platform note:** BAM is supported on Linux, macOS, and Windows. CRAM is supported on Linux and macOS (Windows CRAM is not currently supported).

## Installation

```r
# Install Bioconductor dependencies
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c("Rhtslib", "SingleCellExperiment", "BiocParallel"))

# Install cbsniffer from GitHub
remotes::install_github("chrisamiller/cbsniffer")
```

## Quick Start

### With Seurat (v4 or v5)

```r
library(cbsniffer)
library(Seurat)

# Count variants directly for the cells in an existing Seurat object
seurat_obj <- sniffSeurat(
    seurat_obj,
    bam       = "possorted_genome_bam.bam",
    variants  = "variants.vcf.gz",
    reference = "genome.fa",
    BPPARAM   = BiocParallel::MulticoreParam(workers = 4)
)

# Compute per-cell VAF and 4-state call ("mutant", "ref only", "no coverage", "not tested")
calls <- callVariantCells(seurat_obj, "1:13625741:T>C")
seurat_obj$vaf  <- calls$vaf
seurat_obj$call <- calls$call

DimPlot(seurat_obj, group.by = "call")
FeaturePlot(seurat_obj, "vaf")
```

> **Note on merged Seurat objects:** `sniffSeurat()` and `addVariantsToSeurat()` currently operate on one BAM per sample (recommended: run per sample prior to `Seurat::merge()`, or pass `barcode_prefix`/`barcode_suffix` for a single sample). Direct multi-BAM attachment into an already-merged Seurat object is planned for a future release.

### With `SingleCellExperiment`

```r
library(cbsniffer)
library(SummarizedExperiment)

sce <- sniffVariants(
    bam       = "possorted_genome_bam.bam",
    variants  = "variants.vcf.gz",
    reference = "genome.fa",
    barcodes  = "barcodes.tsv.gz"
)

rowData(sce)[, c("gene", "kind", "depth", "alt_count", "vaf")]
assay(sce, "alt") # sparse dgCMatrix
assay(sce, "ref") # sparse dgCMatrix
```

## License

GPL-3
