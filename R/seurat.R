# Seurat v4 and v5 integration helpers (SeuratObject in Suggests)
#
# NOTE (Future enhancement): Current helpers target one BAM per sample (run
# before Seurat::merge(), or using barcode_prefix/barcode_suffix for a single
# sample). A future release may add support for attaching variant calls from a
# named vector of BAMs directly into an already-merged multi-sample Seurat
# object (e.g., mapped via a sample metadata column).

.require_seurat_object <- function() {
    if (!requireNamespace("SeuratObject", quietly = TRUE)) {
        stop("Package 'SeuratObject' is required for Seurat integration. ",
             "Install it with install.packages('SeuratObject').", call. = FALSE)
    }
}

.align_sparse_columns <- function(mat, target_cells) {
    missing <- setdiff(target_cells, colnames(mat))
    if (length(missing) > 0L) {
        empty <- Matrix::sparseMatrix(
            i = integer(), j = integer(), x = numeric(),
            dims = c(nrow(mat), length(missing)),
            dimnames = list(rownames(mat), missing),
            repr = "C"
        )
        mat <- cbind(mat, empty)
    }
    mat <- mat[, target_cells, drop = FALSE]
    as(mat, "CsparseMatrix")
}

.make_seurat_assay <- function(counts, object, assay_version = c("auto", "v5", "v4")) {
    assay_version <- match.arg(assay_version)
    has_v5 <- exists("CreateAssay5Object", envir = asNamespace("SeuratObject"), mode = "function")

    use_v5 <- switch(
        assay_version,
        v5 = {
            if (!has_v5) {
                stop("`assay_version = 'v5'` requires SeuratObject >= 5.0.0", call. = FALSE)
            }
            TRUE
        },
        v4 = FALSE,
        auto = {
            if (!has_v5) {
                FALSE
            } else {
                def <- SeuratObject::DefaultAssay(object)
                is(object[[def]], "Assay5")
            }
        }
    )

    if (use_v5) {
        SeuratObject::CreateAssay5Object(counts = counts)
    } else {
        SeuratObject::CreateAssayObject(counts = counts)
    }
}

.get_seurat_counts <- function(object, assay) {
    .require_seurat_object()
    if (!(assay %in% SeuratObject::Assays(object))) {
        stop(sprintf("Assay '%s' not found in Seurat object", assay), call. = FALSE)
    }
    aobj <- object[[assay]]
    if (utils::packageVersion("SeuratObject") >= "5.0.0" &&
        exists("LayerData", envir = asNamespace("SeuratObject"), mode = "function")) {
        SeuratObject::LayerData(aobj, layer = "counts")
    } else {
        SeuratObject::GetAssayData(object, assay = assay, slot = "counts")
    }
}

#' Add cbsniffer variant count assays to a Seurat object
#'
#' Attaches sparse `ALT` and `REF` UMI/fragment count assays from a
#' [sniffVariants()] `SingleCellExperiment` to an existing Seurat v4 or v5
#' object, aligning barcodes and recording which cells were tested.
#'
#' @details
#' Currently supports one BAM per sample. For multi-sample analyses, run
#' `sniffVariants()` / `addVariantsToSeurat()` per sample prior to
#' `Seurat::merge()`, or supply `barcode_prefix`/`barcode_suffix` when matching
#' a single sample's barcodes. Support for attaching calls directly into an
#' already-merged multi-sample Seurat object from multiple BAMs is planned for
#' a future release.
#'
#' @param object A `Seurat` object (v4 or v5).
#' @param variants_sce A `SingleCellExperiment` returned by [sniffVariants()].
#' @param alt_assay Character name for the alternate allele assay (default
#'   `"ALT"`).
#' @param ref_assay Character name for the reference allele assay (default
#'   `"REF"`).
#' @param tested_col Character metadata column name recording whether each
#'   Seurat cell was present in the barcode list (default `"cbsniffer_tested"`).
#' @param barcode_prefix Optional prefix prepended to BAM barcodes to match
#'   `colnames(object)` (e.g., `"sampleA_"`).
#' @param barcode_suffix Optional suffix appended to BAM barcodes to match
#'   `colnames(object)` (e.g., `"_1"`).
#' @param strip_dash1 Logical; strip a trailing `"-1"` from BAM barcodes before
#'   applying `barcode_prefix`/`barcode_suffix`. Default `FALSE`.
#' @param barcode_map Optional named character vector mapping BAM barcodes
#'   (names) to Seurat cell names (values). Overrides `barcode_prefix`,
#'   `barcode_suffix`, and `strip_dash1`.
#' @param assay_version Character; `"auto"` (default, matches the Seurat
#'   object's default assay class), `"v5"` (`Assay5`), or `"v4"` (`Assay`).
#' @param verbose Logical; print barcode matching summary via `message()`.
#'   Default `TRUE`.
#'
#' @return The updated `Seurat` object with `alt_assay`, `ref_assay`, and
#'   `tested_col` added. The default assay is not changed.
#' @export
#' @examples
#' if (requireNamespace("SeuratObject", quietly = TRUE)) {
#'     ext <- system.file("extdata", package = "cbsniffer")
#'     bcs <- readBarcodes(file.path(ext, "barcodes.tsv"))
#'     sce <- sniffVariants(
#'         file.path(ext, "test.bam"),
#'         file.path(ext, "variants.tsv"),
#'         file.path(ext, "reference.fa.gz"),
#'         bcs
#'     )
#'     counts <- Matrix::sparseMatrix(
#'         i = seq_len(5), j = seq_len(5), x = 1,
#'         dims = c(5, length(bcs)),
#'         dimnames = list(paste0("Gene", seq_len(5)), bcs)
#'     )
#'     obj <- SeuratObject::CreateSeuratObject(counts = counts)
#'     obj <- addVariantsToSeurat(obj, sce, verbose = FALSE)
#'     SeuratObject::Assays(obj)
#' }
addVariantsToSeurat <- function(object,
                                variants_sce,
                                alt_assay = "ALT",
                                ref_assay = "REF",
                                tested_col = "cbsniffer_tested",
                                barcode_prefix = "",
                                barcode_suffix = "",
                                strip_dash1 = FALSE,
                                barcode_map = NULL,
                                assay_version = c("auto", "v5", "v4"),
                                verbose = TRUE) {
    .require_seurat_object()
    if (!is(object, "Seurat")) {
        stop("`object` must be a Seurat object", call. = FALSE)
    }
    if (!is(variants_sce, "SingleCellExperiment")) {
        stop("`variants_sce` must be a SingleCellExperiment returned by sniffVariants()",
             call. = FALSE)
    }
    assay_version <- match.arg(assay_version)

    alt <- SummarizedExperiment::assay(variants_sce, "alt")
    ref <- SummarizedExperiment::assay(variants_sce, "ref")
    bam_cells <- colnames(alt)

    if (!is.null(barcode_map)) {
        if (!is.character(barcode_map) || is.null(names(barcode_map))) {
            stop("`barcode_map` must be a named character vector (names = BAM barcodes, values = Seurat cell names)",
                 call. = FALSE)
        }
        mapped <- unname(barcode_map[bam_cells])
        keep <- !is.na(mapped)
        alt <- alt[, keep, drop = FALSE]
        ref <- ref[, keep, drop = FALSE]
        mapped_cells <- mapped[keep]
    } else {
        base_cells <- if (isTRUE(strip_dash1)) sub("-1$", "", bam_cells) else bam_cells
        mapped_cells <- paste0(barcode_prefix, base_cells, barcode_suffix)
    }

    if (anyDuplicated(mapped_cells)) {
        stop("Mapped barcodes contain duplicates; check `barcode_prefix`, `barcode_suffix`, `strip_dash1`, or `barcode_map`",
             call. = FALSE)
    }
    colnames(alt) <- mapped_cells
    colnames(ref) <- mapped_cells

    obj_cells <- colnames(object)
    tested <- obj_cells %in% mapped_cells
    if (isTRUE(verbose)) {
        message(sprintf("%d of %d Seurat cells matched cbsniffer barcodes.",
                        sum(tested), length(obj_cells)))
    }
    if (!any(tested)) {
        stop("No barcodes match between the Seurat object and cbsniffer results. ",
             "Check `barcode_prefix`, `barcode_suffix`, `strip_dash1`, or `barcode_map`.",
             call. = FALSE)
    }

    alt_aligned <- .align_sparse_columns(alt, obj_cells)
    ref_aligned <- .align_sparse_columns(ref, obj_cells)

    alt_obj <- .make_seurat_assay(alt_aligned, object, assay_version = assay_version)
    ref_obj <- .make_seurat_assay(ref_aligned, object, assay_version = assay_version)

    # Store variant annotation table in assay misc slot for downstream queries
    rd <- as.data.frame(SummarizedExperiment::rowData(variants_sce))
    SeuratObject::Misc(alt_obj, slot = "variants") <- rd
    SeuratObject::Misc(ref_obj, slot = "variants") <- rd

    def_assay <- SeuratObject::DefaultAssay(object)
    object[[alt_assay]] <- alt_obj
    object[[ref_assay]] <- ref_obj
    object[[tested_col]] <- tested
    SeuratObject::DefaultAssay(object) <- def_assay
    object
}

#' Count variants from a BAM/CRAM and attach results directly to a Seurat object
#'
#' Convenience wrapper combining [sniffVariants()] and [addVariantsToSeurat()].
#' Derives the BAM barcode whitelist automatically from `colnames(object)`.
#'
#' @details
#' Targets one BAM per sample (for multi-sample studies, call `sniffSeurat()`
#' on each sample prior to `Seurat::merge()`, or pass `barcode_prefix`/
#' `barcode_suffix`). Direct multi-BAM attachment to an already-merged Seurat
#' object is planned for a future release.
#'
#' @param object A `Seurat` object (v4 or v5).
#' @param bam Path to an indexed BAM or CRAM file.
#' @param variants Variant file path (VCF/BCF/TSV) or R object (`data.frame`,
#'   `GRanges`, `VRanges`).
#' @param reference Path to an indexed reference FASTA.
#' @param alt_assay,ref_assay,tested_col,barcode_prefix,barcode_suffix,strip_dash1,barcode_map,assay_version
#'   Passed to [addVariantsToSeurat()].
#' @param ... Additional arguments passed to [sniffVariants()] (such as `mapq`,
#'   `baseq`, `atac`, `cell_tag`, `umi_tag`, `pass_only`, `BPPARAM`, `verbose`).
#'
#' @return The updated `Seurat` object with `alt_assay`, `ref_assay`, and
#'   `tested_col` added.
#' @export
#' @examples
#' if (requireNamespace("SeuratObject", quietly = TRUE)) {
#'     ext <- system.file("extdata", package = "cbsniffer")
#'     bcs <- readBarcodes(file.path(ext, "barcodes.tsv"))
#'     counts <- Matrix::sparseMatrix(
#'         i = seq_len(5), j = seq_len(5), x = 1,
#'         dims = c(5, length(bcs)),
#'         dimnames = list(paste0("Gene", seq_len(5)), bcs)
#'     )
#'     obj <- SeuratObject::CreateSeuratObject(counts = counts)
#'     obj <- sniffSeurat(
#'         obj,
#'         bam = file.path(ext, "test.bam"),
#'         variants = file.path(ext, "variants.tsv"),
#'         reference = file.path(ext, "reference.fa.gz")
#'     )
#'     SeuratObject::Assays(obj)
#' }
sniffSeurat <- function(object,
                        bam,
                        variants,
                        reference,
                        alt_assay = "ALT",
                        ref_assay = "REF",
                        tested_col = "cbsniffer_tested",
                        barcode_prefix = "",
                        barcode_suffix = "",
                        strip_dash1 = FALSE,
                        barcode_map = NULL,
                        assay_version = c("auto", "v5", "v4"),
                        ...) {
    .require_seurat_object()
    if (!is(object, "Seurat")) {
        stop("`object` must be a Seurat object", call. = FALSE)
    }
    assay_version <- match.arg(assay_version)

    if (!is.null(barcode_map)) {
        if (!is.character(barcode_map) || is.null(names(barcode_map))) {
            stop("`barcode_map` must be a named character vector (names = BAM barcodes, values = Seurat cell names)",
                 call. = FALSE)
        }
        bam_barcodes <- names(barcode_map)
    } else {
        bcs <- colnames(object)
        if (nzchar(barcode_prefix)) {
            esc <- gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", barcode_prefix)
            bcs <- sub(paste0("^", esc), "", bcs)
        }
        if (nzchar(barcode_suffix)) {
            esc <- gsub("([.|()\\^{}+$*?\\[\\]])", "\\\\\\1", barcode_suffix)
            bcs <- sub(paste0(esc, "$"), "", bcs)
        }
        if (isTRUE(strip_dash1)) {
            bcs <- paste0(bcs, "-1")
        }
        bam_barcodes <- unique(bcs)
    }

    sce <- sniffVariants(
        bam = bam,
        variants = variants,
        reference = reference,
        barcodes = bam_barcodes,
        ...
    )
    addVariantsToSeurat(
        object = object,
        variants_sce = sce,
        alt_assay = alt_assay,
        ref_assay = ref_assay,
        tested_col = tested_col,
        barcode_prefix = barcode_prefix,
        barcode_suffix = barcode_suffix,
        strip_dash1 = strip_dash1,
        barcode_map = barcode_map,
        assay_version = assay_version
    )
}

#' Compute per-cell VAF and 4-state genotype calls for a variant
#'
#' Works on both a [SingleCellExperiment::SingleCellExperiment] returned by
#' [sniffVariants()] and a `Seurat` object (v4 or v5) annotated with
#' [addVariantsToSeurat()] or [sniffSeurat()].
#'
#' @param object A `SingleCellExperiment` or `Seurat` object.
#' @param variant Character variant feature name (e.g., `"1:13625741:T>C"`) or
#'   integer row index.
#' @param alt_assay Character name of the alt count assay (default `"ALT"` for
#'   Seurat, `"alt"` for `SingleCellExperiment`).
#' @param ref_assay Character name of the ref count assay (default `"REF"` for
#'   Seurat, `"ref"` for `SingleCellExperiment`).
#' @param tested_col Character cell metadata column for Seurat objects
#'   indicating tested cells (default `"cbsniffer_tested"`).
#' @return A `data.frame` indexed by cell barcode with columns `alt`, `ref`,
#'   `depth`, `vaf`, and factor `call` (`"mutant"`, `"ref only"`,
#'   `"no coverage"`, `"not tested"`).
#' @export
#' @examples
#' ext <- system.file("extdata", package = "cbsniffer")
#' sce <- sniffVariants(
#'     file.path(ext, "test.bam"),
#'     file.path(ext, "variants.tsv"),
#'     file.path(ext, "reference.fa.gz"),
#'     file.path(ext, "barcodes.tsv")
#' )
#' calls <- callVariantCells(sce, "1:13625741:T>C")
#' table(calls$call)
callVariantCells <- function(object,
                             variant,
                             alt_assay = NULL,
                             ref_assay = NULL,
                             tested_col = "cbsniffer_tested") {
    if (is(object, "SingleCellExperiment") || is(object, "SummarizedExperiment")) {
        if (is.null(alt_assay)) alt_assay <- "alt"
        if (is.null(ref_assay)) ref_assay <- "ref"
        alt_m <- SummarizedExperiment::assay(object, alt_assay)
        ref_m <- SummarizedExperiment::assay(object, ref_assay)
        cells <- colnames(object)
        tested <- rep(TRUE, length(cells))
    } else if (is(object, "Seurat")) {
        if (is.null(alt_assay)) alt_assay <- "ALT"
        if (is.null(ref_assay)) ref_assay <- "REF"
        alt_m <- .get_seurat_counts(object, alt_assay)
        ref_m <- .get_seurat_counts(object, ref_assay)
        cells <- colnames(object)
        if (tested_col %in% colnames(object[[]])) {
            tested <- as.logical(object[[tested_col, drop = TRUE]])
        } else {
            tested <- rep(TRUE, length(cells))
        }
    } else {
        stop("`object` must be a SingleCellExperiment, SummarizedExperiment, or Seurat object",
             call. = FALSE)
    }

    if (is.character(variant)) {
        if (!(variant %in% rownames(alt_m))) {
            stop(sprintf("Variant '%s' not found in assay '%s'", variant, alt_assay),
                 call. = FALSE)
        }
    } else if (is.numeric(variant)) {
        variant <- as.integer(variant)
        if (variant < 1L || variant > nrow(alt_m)) {
            stop("Variant index out of range", call. = FALSE)
        }
    } else {
        stop("`variant` must be a feature name or integer index", call. = FALSE)
    }

    a <- as.numeric(alt_m[variant, ])
    r <- as.numeric(ref_m[variant, ])
    d <- a + r
    vaf <- ifelse(d > 0, a / d, NA_real_)
    call_str <- ifelse(
        !tested, "not tested",
        ifelse(d == 0, "no coverage",
               ifelse(a > 0, "mutant", "ref only"))
    )
    call_fac <- factor(
        call_str,
        levels = c("mutant", "ref only", "no coverage", "not tested")
    )

    data.frame(
        alt = a,
        ref = r,
        depth = d,
        vaf = vaf,
        call = call_fac,
        row.names = cells,
        stringsAsFactors = FALSE
    )
}
