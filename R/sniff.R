# Core single-cell variant counting entry point (Bioconductor SingleCellExperiment)

#' Count reference and alternate alleles per cell barcode at known variants
#'
#' Inspects an indexed single-cell BAM or CRAM alignment file at known genomic
#' variants, collapsing reads per UMI (75% consensus) or per fragment in
#' scATAC-seq mode (`atac = TRUE`). Supports SNVs, MNPs, insertions, deletions,
#' and complex unequal-length substitutions using CIGAR parsing, repeat-aware
#' left/right alignment, and local Smith-Waterman haplotype realignment.
#'
#' @param bam Path to an indexed BAM or CRAM file (`.bai` or `.crai` required).
#'   Note: CRAM input is supported on Linux and macOS; Windows builds support
#'   BAM only.
#' @param variants Variant specification: path to a VCF/VCF.gz/BCF file or a
#'   7-column TSV file (header optional), or an in-memory `data.frame`,
#'   `GRanges`, or `VRanges`.
#' @param reference Path to an indexed reference FASTA (`.fai` required;
#'   bgzipped FASTA with `.gzi`/`.fai` is supported).
#' @param barcodes Character vector of cell barcodes (e.g., `colnames(obj)`),
#'   or path to a plain/gzipped barcode list (one barcode per line).
#' @param mapq Integer minimum mapping quality (default `0L`).
#' @param baseq Integer minimum base quality (default `1L`). For SNVs/MNPs,
#'   reads with any variant base below `baseq` are skipped. For indels and
#'   complex variants, bases below `baseq` are masked as `N` during realignment.
#' @param atac Logical; scATAC-seq mode (no UMI tags). Counts each fragment
#'   (read pair) once in place of a UMI, and skips duplicate, secondary, and
#'   QC-fail reads. Default `FALSE`.
#' @param cell_tag Two-character BAM tag holding the cell barcode (default
#'   `"CB"`).
#' @param umi_tag Two-character BAM tag holding the UMI (default `"UB"`).
#' @param pass_only Logical; for VCF/BCF input, skip records whose `FILTER` is
#'   not `PASS` or `.`. Default `FALSE`.
#' @param return_ub Logical; if `TRUE`, include per-UMI (or per-fragment) raw
#'   read counts in `S4Vectors::metadata(sce)$ub_counts`. Default `FALSE` to
#'   minimize memory usage at large variant counts (e.g., 20,000 variants).
#' @param return_barcode_strings Logical; if `TRUE`, include comma-separated
#'   `cb_barcodes` and `ub_barcodes` columns in `rowData(sce)` matching
#'   `cb_sniffer.py`'s `_AllCounts.tsv`. Default `FALSE`.
#' @param BPPARAM A `BiocParallelParam` object controlling parallel execution
#'   across variant chunks (default `BiocParallel::SerialParam()`). For small
#'   variant sets (< 500 variants), execution stays serial automatically.
#' @param verbose Logical; print progress messages via `message()`. Default
#'   `FALSE`.
#'
#' @return A [SingleCellExperiment::SingleCellExperiment] with:
#' \describe{
#'   \item{`assays`}{Sparse `dgCMatrix` matrices `"alt"` and `"ref"` (variants
#'     by cell barcodes), storing consensus UMI (or fragment) counts.}
#'   \item{`rowRanges`}{A `GRanges` of variant coordinates with `rowData`
#'     columns `feature_id`, `feature_name`, `chr`, `start_orig`, `end_orig`,
#'     `ref`, `alt`, `type`, `kind`, `gene`, `depth`, `alt_count`, and `vaf`.}
#'   \item{`colData`}{`DataFrame` with `barcode` matching supplied barcodes in
#'     order.}
#'   \item{`metadata`}{Run parameters (`params`) and, if `return_ub = TRUE`,
#'     `ub_counts` (`DataFrame`).}
#' }
#'
#' @export
#' @examples
#' bam <- system.file("extdata", "test.bam", package = "cbsniffer")
#' vcf <- system.file("extdata", "variants.tsv", package = "cbsniffer")
#' ref <- system.file("extdata", "reference.fa.gz", package = "cbsniffer")
#' bcs <- system.file("extdata", "barcodes.tsv", package = "cbsniffer")
#' sce <- sniffVariants(bam, vcf, ref, bcs)
#' sce
#' SummarizedExperiment::rowData(sce)[, c("gene", "kind", "depth", "alt_count", "vaf")]
sniffVariants <- function(bam,
                          variants,
                          reference,
                          barcodes,
                          mapq = 0L,
                          baseq = 1L,
                          atac = FALSE,
                          cell_tag = "CB",
                          umi_tag = "UB",
                          pass_only = FALSE,
                          return_ub = FALSE,
                          return_barcode_strings = FALSE,
                          BPPARAM = BiocParallel::SerialParam(),
                          verbose = FALSE) {
    if (!is.character(bam) || length(bam) != 1L || !file.exists(bam)) {
        stop("BAM/CRAM file not found: ", bam, call. = FALSE)
    }
    if (!is.character(reference) || length(reference) != 1L || !file.exists(reference)) {
        stop("Reference FASTA file not found: ", reference, call. = FALSE)
    }
    mapq <- as.integer(mapq)
    baseq <- as.integer(baseq)
    if (is.na(mapq) || mapq < 0L) stop("`mapq` must be a non-negative integer", call. = FALSE)
    if (is.na(baseq) || baseq < 0L) stop("`baseq` must be a non-negative integer", call. = FALSE)
    cell_tag <- validate_bam_tag(cell_tag, "cell_tag")
    umi_tag <- validate_bam_tag(umi_tag, "umi_tag")
    atac <- isTRUE(atac)
    return_ub <- isTRUE(return_ub)
    return_barcode_strings <- isTRUE(return_barcode_strings)

    bam <- normalizePath(bam, mustWork = TRUE)
    reference <- normalizePath(reference, mustWork = TRUE)
    is_cram <- cpp_is_cram(bam)

    vdf <- readVariants(variants, pass_only = pass_only)
    bcs <- readBarcodes(barcodes)

    if (verbose) {
        message(sprintf("Loaded %d variant(s) and %d unique barcode(s).", nrow(vdf), length(bcs)))
    }

    # Up-front contig validation against FASTA and BAM
    fa_refs <- cpp_faidx_references(reference)
    miss_fa <- missing_chroms_message(vdf$chr, fa_refs, reference)
    if (!is.null(miss_fa)) stop(miss_fa, call. = FALSE)

    if (nrow(vdf) > 0L) {
        ref_warns <- cpp_check_ref_alleles(reference, vdf$chr, vdf$start, vdf$ref, vdf$alt)
        for (w in ref_warns) warning(w, call. = FALSE)
    }

    bam_refs <- cpp_bam_references(bam, reference, is_cram)
    miss_bam <- missing_chroms_message(vdf$chr, bam_refs, bam)
    if (!is.null(miss_bam)) stop(miss_bam, call. = FALSE)

    # Pre-scan BAM for UMI tags and long reads (uses all variants before filtering kind == 'none')
    if (nrow(vdf) > 0L) {
        prescan <- cpp_prescan_bam(
            bam, reference, is_cram,
            vdf$chr, vdf$pos, bcs,
            cell_tag, umi_tag, sample_n = 1000L
        )
        umis <- prescan$has_umis
        if (is.na(umis)) {
            warning(sprintf(
                "%s: no reads at the variants have a listed barcode in their %s tag. If there should be some, check that the barcodes are written the same way in the BAM and the barcodes list (including any -1 suffix), and that `cell_tag` is right",
                bam, cell_tag
            ), call. = FALSE)
        } else if (isFALSE(umis) && !atac) {
            stop(sprintf(
                "%s: none of the reads with a listed cell barcode (%s tag) have a UMI (%s tag). If the UMI is in another tag, give it with `umi_tag`. scATAC BAMs have no UMIs: rerun with `atac = TRUE`",
                bam, cell_tag, umi_tag
            ), call. = FALSE)
        } else if (isTRUE(umis) && atac) {
            warning(sprintf(
                "%s: `atac = TRUE` given, but reads have UMIs (%s tag); is this a scRNA BAM? Counting fragments, not UMIs",
                bam, umi_tag
            ), call. = FALSE)
        }

        if (isTRUE(prescan$is_long_read)) {
            hp_warns <- cpp_check_homopolymers(
                reference, vdf$chr, vdf$start, vdf$pos,
                vdf$ref, vdf$alt, vdf$var_ref, vdf$var_alt, vdf$kind_code
            )
            for (w in hp_warns) warning(w, call. = FALSE)
        }
    }

    # Skip variants with identical ref and alt (matches cb_sniffer.py)
    if (nrow(vdf) > 0L) {
        same_idx <- which(vdf$kind == "none")
        for (idx in same_idx) {
            warning(sprintf(
                "skipping variant with the same ref and alt: %s\t%d\t%s\t%s",
                vdf$chr[idx], vdf$start[idx], vdf$ref[idx], vdf$alt[idx]
            ), call. = FALSE)
        }
        if (length(same_idx) > 0L) {
            vdf <- vdf[-same_idx, , drop = FALSE]
            rownames(vdf) <- NULL
        }
    }

    n_var <- nrow(vdf)
    n_bc <- length(bcs)
    fnames <- make_feature_names(vdf$chr, vdf$start, vdf$ref, vdf$alt)

    if (n_var == 0L) {
        empty_mat <- Matrix::sparseMatrix(
            i = integer(), j = integer(), x = numeric(),
            dims = c(0L, n_bc),
            dimnames = list(character(), bcs)
        )
        rr <- GenomicRanges::GRanges()
        S4Vectors::mcols(rr) <- S4Vectors::DataFrame(
            feature_id = character(), feature_name = character(),
            chr = character(), start_orig = integer(), end_orig = integer(),
            ref = character(), alt = character(),
            type = character(), kind = character(), gene = character(),
            depth = integer(), alt_count = integer(), vaf = numeric()
        )
        meta <- list(params = list(
            bam = bam, reference = reference, mapq = mapq, baseq = baseq,
            atac = atac, cell_tag = cell_tag, umi_tag = umi_tag
        ))
        if (return_ub) {
            meta$ub_counts <- S4Vectors::DataFrame(
                variant_idx = integer(), chrm = character(), start = integer(),
                end = integer(), ref = character(), alt = character(),
                type = character(), gene = character(), barcode = character(),
                ref_count = integer(), alt_count = integer(), total_UB = integer()
            )
        }
        return(SingleCellExperiment::SingleCellExperiment(
            assays = list(alt = empty_mat, ref = empty_mat),
            rowRanges = rr,
            colData = S4Vectors::DataFrame(barcode = bcs, row.names = bcs),
            metadata = meta
        ))
    }

    # Decide serial vs parallel chunking via BiocParallel
    n_workers <- BiocParallel::bpnworkers(BPPARAM)
    use_parallel <- !is(BPPARAM, "SerialParam") && n_workers > 1L && n_var >= 500L

    run_chunk <- function(idx_vec) {
        sub_v <- vdf[idx_vec, , drop = FALSE]
        cpp_count_variants_chunk(
            bam_path = bam,
            ref_path = reference,
            is_cram = is_cram,
            chrs = sub_v$chr,
            starts = sub_v$start,
            ends = sub_v$end,
            orig_refs = sub_v$ref,
            orig_alts = sub_v$alt,
            genes = sub_v$gene,
            events = sub_v$event,
            kinds = sub_v$kind_code,
            positions = sub_v$pos,
            var_refs = sub_v$var_ref,
            var_alts = sub_v$var_alt,
            barcodes = bcs,
            mapq = mapq,
            baseq = baseq,
            atac = atac,
            cell_tag = cell_tag,
            umi_tag = umi_tag,
            return_ub = return_ub,
            return_barcode_strings = return_barcode_strings
        )
    }

    if (!use_parallel) {
        res <- run_chunk(seq_len(n_var))
        for (w in res$warnings) warning(w, call. = FALSE)
        alt_i <- res$alt_i; alt_j <- res$alt_j; alt_x <- res$alt_x
        ref_i <- res$ref_i; ref_j <- res$ref_j; ref_x <- res$ref_x
        depth <- res$depth
        alt_count <- res$alt_count
        vaf <- res$vaf
        cb_barcodes <- if (return_barcode_strings) res$cb_barcodes else NULL
        ub_barcodes <- if (return_barcode_strings) res$ub_barcodes else NULL
        ub_raw <- if (return_ub) res$ub_table else NULL
    } else {
        # Sort by (chr, pos) before splitting so each worker reads a contiguous BAM region
        ord <- order(match(vdf$chr, bam_refs), vdf$pos)
        n_chunks <- min(n_workers * 2L, ceiling(n_var / 250L))
        chunk_ids <- cut(seq_along(ord), breaks = n_chunks, labels = FALSE)
        chunks <- split(ord, chunk_ids)

        chunk_res <- BiocParallel::bplapply(chunks, run_chunk, BPPARAM = BPPARAM)

        depth <- integer(n_var)
        alt_count <- integer(n_var)
        vaf <- numeric(n_var)
        cb_barcodes <- if (return_barcode_strings) character(n_var) else NULL
        ub_barcodes <- if (return_barcode_strings) character(n_var) else NULL

        alt_i_l <- vector("list", length(chunks))
        alt_j_l <- vector("list", length(chunks))
        alt_x_l <- vector("list", length(chunks))
        ref_i_l <- vector("list", length(chunks))
        ref_j_l <- vector("list", length(chunks))
        ref_x_l <- vector("list", length(chunks))
        ub_l <- if (return_ub) vector("list", length(chunks)) else NULL

        for (k in seq_along(chunks)) {
            idxs <- chunks[[k]]
            cr <- chunk_res[[k]]
            for (w in cr$warnings) warning(w, call. = FALSE)
            depth[idxs] <- cr$depth
            alt_count[idxs] <- cr$alt_count
            vaf[idxs] <- cr$vaf
            if (return_barcode_strings) {
                cb_barcodes[idxs] <- cr$cb_barcodes
                ub_barcodes[idxs] <- cr$ub_barcodes
            }
            alt_i_l[[k]] <- idxs[cr$alt_i]
            alt_j_l[[k]] <- cr$alt_j
            alt_x_l[[k]] <- cr$alt_x
            ref_i_l[[k]] <- idxs[cr$ref_i]
            ref_j_l[[k]] <- cr$ref_j
            ref_x_l[[k]] <- cr$ref_x
            if (return_ub && length(cr$ub_table$variant_idx) > 0L) {
                cr$ub_table$variant_idx <- idxs[cr$ub_table$variant_idx]
                ub_l[[k]] <- cr$ub_table
            }
        }

        alt_i <- unlist(alt_i_l, use.names = FALSE)
        alt_j <- unlist(alt_j_l, use.names = FALSE)
        alt_x <- unlist(alt_x_l, use.names = FALSE)
        ref_i <- unlist(ref_i_l, use.names = FALSE)
        ref_j <- unlist(ref_j_l, use.names = FALSE)
        ref_x <- unlist(ref_x_l, use.names = FALSE)

        if (return_ub) {
            non_empty <- Filter(Negate(is.null), ub_l)
            if (length(non_empty) > 0L) {
                ub_raw <- list(
                    variant_idx = unlist(lapply(non_empty, `[[`, "variant_idx"), use.names = FALSE),
                    barcode = unlist(lapply(non_empty, `[[`, "barcode"), use.names = FALSE),
                    ref_count = unlist(lapply(non_empty, `[[`, "ref_count"), use.names = FALSE),
                    alt_count = unlist(lapply(non_empty, `[[`, "alt_count"), use.names = FALSE),
                    total_UB = unlist(lapply(non_empty, `[[`, "total_UB"), use.names = FALSE)
                )
                o <- order(ub_raw$variant_idx, ub_raw$barcode)
                ub_raw <- lapply(ub_raw, `[`, o)
            } else {
                ub_raw <- list(
                    variant_idx = integer(), barcode = character(),
                    ref_count = integer(), alt_count = integer(), total_UB = integer()
                )
            }
        }
    }

    alt_mat <- Matrix::sparseMatrix(
        i = alt_i, j = alt_j, x = as.numeric(alt_x),
        dims = c(n_var, n_bc),
        dimnames = list(fnames$names, bcs),
        repr = "C"
    )
    ref_mat <- Matrix::sparseMatrix(
        i = ref_i, j = ref_j, x = as.numeric(ref_x),
        dims = c(n_var, n_bc),
        dimnames = list(fnames$names, bcs),
        repr = "C"
    )

    # Build GRanges rowRanges
    gr_end <- pmax(vdf$start, vdf$end)
    rr <- GenomicRanges::GRanges(
        seqnames = vdf$chr,
        ranges = IRanges::IRanges(start = vdf$start, end = gr_end)
    )
    names(rr) <- fnames$names

    rd <- S4Vectors::DataFrame(
        feature_id = fnames$ids,
        feature_name = fnames$names,
        chr = vdf$chr,
        start_orig = vdf$start,
        end_orig = vdf$end,
        ref = vdf$ref,
        alt = vdf$alt,
        type = vdf$event,
        kind = vdf$kind,
        gene = vdf$gene,
        depth = as.integer(depth),
        alt_count = as.integer(alt_count),
        vaf = as.numeric(vaf)
    )
    if (return_barcode_strings) {
        rd$cb_barcodes <- cb_barcodes
        rd$ub_barcodes <- ub_barcodes
    }
    S4Vectors::mcols(rr) <- rd

    meta <- list(
        params = list(
            bam = bam, reference = reference, mapq = mapq, baseq = baseq,
            atac = atac, cell_tag = cell_tag, umi_tag = umi_tag
        )
    )
    if (return_ub) {
        vi <- ub_raw$variant_idx
        meta$ub_counts <- S4Vectors::DataFrame(
            variant_idx = vi,
            chrm = vdf$chr[vi],
            start = vdf$start[vi],
            end = vdf$end[vi],
            ref = vdf$ref[vi],
            alt = vdf$alt[vi],
            type = vdf$event[vi],
            gene = vdf$gene[vi],
            barcode = ub_raw$barcode,
            ref_count = ub_raw$ref_count,
            alt_count = ub_raw$alt_count,
            total_UB = ub_raw$total_UB
        )
    }

    SingleCellExperiment::SingleCellExperiment(
        assays = list(alt = alt_mat, ref = ref_mat),
        rowRanges = rr,
        colData = S4Vectors::DataFrame(barcode = bcs, row.names = bcs),
        metadata = meta
    )
}
