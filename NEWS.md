# cbsniffer 0.99.0

* Initial Bioconductor-ready release of `cbsniffer`, a native R/C++17 (`Rhtslib`)
  implementation of `cb_sniffer`.
* Full feature parity with Python `cb_sniffer`: SNVs, MNPs, indels, complex
  variants, repeat-aware left/right alignment, dynamic `RefWindow` widening,
  local Gotoh Smith-Waterman realignment, `MateOverlap` quality resolution,
  75% UMI consensus, scATAC fragment mode, custom BAM tags, VCF/BCF/TSV input,
  and legacy TSV + 10x Matrix Market exporters.
* Returns `SingleCellExperiment` objects with sparse `alt` and `ref` assays and
  provides optional Seurat v4 and v5 integration (`sniffSeurat()`,
  `addVariantsToSeurat()`, `callVariantCells()`).
* Supports `BiocParallel` chunk parallelism for large variant lists.
