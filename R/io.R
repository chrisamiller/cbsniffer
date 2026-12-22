# Legacy cb_sniffer TSV and 10x-style Matrix Market exporters

#' Write cb_sniffer-compatible TSV tables
#'
#' Writes `<prefix>_AllCounts.tsv`, `<prefix>_counts_CB.tsv`, and (when
#' `return_ub = TRUE` was passed to [sniffVariants()]) `<prefix>_counts_UB.tsv`
#' with identical column headers and sorting to `cb_sniffer.py`.
#'
#' @param sce A `SingleCellExperiment` returned by [sniffVariants()].
#' @param prefix Character file path prefix (e.g., `"sample"` or
#'   `file.path(tempdir(), "sample")`).
#' @return Invisibly returns a named character vector of written file paths.
#' @export
#' @examples
#' bam <- system.file("extdata", "test.bam", package = "cbsniffer")
#' vcf <- system.file("extdata", "variants.tsv", package = "cbsniffer")
#' ref <- system.file("extdata", "reference.fa.gz", package = "cbsniffer")
#' bcs <- system.file("extdata", "barcodes.tsv", package = "cbsniffer")
#' sce <- sniffVariants(bam, vcf, ref, bcs,
#'                      return_ub = TRUE, return_barcode_strings = TRUE)
#' out <- writeSnifferTsv(sce, file.path(tempdir(), "example"))
#' out
writeSnifferTsv <- function(sce, prefix) {
    if (!is(sce, "SingleCellExperiment")) {
        stop("`sce` must be a SingleCellExperiment returned by sniffVariants()", call. = FALSE)
    }
    rd <- as.data.frame(SummarizedExperiment::rowData(sce), stringsAsFactors = FALSE)
    alt_m <- SummarizedExperiment::assay(sce, "alt")
    ref_m <- SummarizedExperiment::assay(sce, "ref")
    bcs <- colnames(sce)
    n_var <- nrow(rd)

    all_path <- paste0(prefix, "_AllCounts.tsv")
    cb_path <- paste0(prefix, "_counts_CB.tsv")
    ub_path <- paste0(prefix, "_counts_UB.tsv")

    # 1. _AllCounts.tsv
    cb_str <- if ("cb_barcodes" %in% names(rd)) {
        rd$cb_barcodes
    } else {
        vapply(seq_len(n_var), function(i) {
            nz <- which(alt_m[i, ] >= 1)
            if (length(nz) == 0L) "" else paste(sort(bcs[nz]), collapse = ",")
        }, character(1L))
    }
    ub_str <- if ("ub_barcodes" %in% names(rd)) {
        rd$ub_barcodes
    } else {
        rep("", n_var)
    }

    vaf_str <- ifelse(rd$depth > 0L,
                      sprintf("%g", round(rd$vaf, 2L)),
                      "0.0")
    # Match Python float string formatting for 0.0 / round(..., 2)
    vaf_str <- vapply(seq_len(n_var), function(i) {
        if (rd$depth[i] == 0L) return("0.0")
        val <- round(rd$vaf[i], 2L)
        if (val == floor(val)) sprintf("%.1f", val) else format(val, trim = TRUE, scientific = FALSE)
    }, character(1L))

    all_header <- paste(c("chr", "start", "end", "ref", "alt", "type", "gene",
                          "UB_DEPTH", "UB_ALT", "UB_VAF", "CB_barcodes", "CB:UB_barcodes"),
                        collapse = "\t")
    all_lines <- if (n_var > 0L) {
        sprintf("%s\t%d\t%d\t%s\t%s\t%s\t%s\t%d\t%d\t%s\t%s\t%s",
                rd$chr, rd$start_orig, rd$end_orig, rd$ref, rd$alt,
                rd$type, rd$gene, rd$depth, rd$alt_count, vaf_str,
                cb_str, ub_str)
    } else {
        character()
    }
    writeLines(c(all_header, all_lines), all_path)

    # 2. _counts_CB.tsv (sorted by barcode within each variant)
    cb_header <- paste(c("chrm", "start", "end", "ref", "alt", "type", "gene",
                         "barcode", "ref_count", "alt_count", "total_CB"),
                       collapse = "\t")
    cb_chunks <- vector("list", n_var)
    alt_t <- as(alt_m, "TsparseMatrix")
    ref_t <- as(ref_m, "TsparseMatrix")

    # Group non-zero entries by row (1-based)
    alt_by_row <- split(seq_along(alt_t@i), alt_t@i + 1L)
    ref_by_row <- split(seq_along(ref_t@i), ref_t@i + 1L)

    for (i in seq_len(n_var)) {
        key <- as.character(i)
        ai <- alt_by_row[[key]]
        ri <- ref_by_row[[key]]
        if (is.null(ai) && is.null(ri)) next
        cols <- unique(c(
            if (!is.null(ai)) alt_t@j[ai] + 1L else integer(),
            if (!is.null(ri)) ref_t@j[ri] + 1L else integer()
        ))
        bar_names <- bcs[cols]
        ord <- order(bar_names)
        cols <- cols[ord]
        bar_names <- bar_names[ord]

        r_vals <- integer(length(cols))
        a_vals <- integer(length(cols))
        if (!is.null(ri)) {
            r_vals[match(ref_t@j[ri] + 1L, cols)] <- as.integer(ref_t@x[ri])
        }
        if (!is.null(ai)) {
            a_vals[match(alt_t@j[ai] + 1L, cols)] <- as.integer(alt_t@x[ai])
        }
        tot <- r_vals + a_vals
        cb_chunks[[i]] <- sprintf(
            "%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d",
            rd$chr[i], rd$start_orig[i], rd$end_orig[i], rd$ref[i], rd$alt[i],
            rd$type[i], rd$gene[i], bar_names, r_vals, a_vals, tot
        )
    }
    cb_lines <- unlist(cb_chunks, use.names = FALSE)
    writeLines(c(cb_header, cb_lines), cb_path)

    written <- c(AllCounts = all_path, counts_CB = cb_path)

    # 3. _counts_UB.tsv (if present in metadata)
    ub_df <- S4Vectors::metadata(sce)$ub_counts
    if (!is.null(ub_df)) {
        ub_df <- as.data.frame(ub_df, stringsAsFactors = FALSE)
        ub_header <- paste(c("chrm", "start", "end", "ref", "alt", "type", "gene",
                             "barcode", "ref_count", "alt_count", "total_UB"),
                           collapse = "\t")
        ub_lines <- if (nrow(ub_df) > 0L) {
            sprintf("%s\t%d\t%d\t%s\t%s\t%s\t%s\t%s\t%d\t%d\t%d",
                    ub_df$chrm, ub_df$start, ub_df$end, ub_df$ref, ub_df$alt,
                    ub_df$type, ub_df$gene, ub_df$barcode,
                    ub_df$ref_count, ub_df$alt_count, ub_df$total_UB)
        } else {
            character()
        }
        writeLines(c(ub_header, ub_lines), ub_path)
        written <- c(written, counts_UB = ub_path)
    }

    invisible(written)
}

#' Write 10x-style Matrix Market folders for alt and ref counts
#'
#' Mirrors `cb_sniffer.py --write-mtx`: writes `<dir>/alt/` and `<dir>/ref/`
#' folders each containing `matrix.mtx.gz`, `barcodes.tsv.gz`, and
#' `features.tsv.gz` (compatible with `Seurat::Read10X()` and
#' `scanpy.read_10x_mtx(..., gex_only=False)`), plus `<dir>/variants.tsv`.
#'
#' @param sce A `SingleCellExperiment` returned by [sniffVariants()].
#' @param dir Output directory path.
#' @return Invisibly returns `dir`.
#' @export
#' @examples
#' bam <- system.file("extdata", "test.bam", package = "cbsniffer")
#' vcf <- system.file("extdata", "variants.tsv", package = "cbsniffer")
#' ref <- system.file("extdata", "reference.fa.gz", package = "cbsniffer")
#' bcs <- system.file("extdata", "barcodes.tsv", package = "cbsniffer")
#' sce <- sniffVariants(bam, vcf, ref, bcs)
#' writeSnifferMtx(sce, file.path(tempdir(), "sample_matrix"))
writeSnifferMtx <- function(sce, dir) {
    if (!is(sce, "SingleCellExperiment")) {
        stop("`sce` must be a SingleCellExperiment returned by sniffVariants()", call. = FALSE)
    }
    bcs <- colnames(sce)
    bad_colon <- grep(":", bcs, fixed = TRUE, value = TRUE)
    if (length(bad_colon) > 0L) {
        stop(sprintf(
            "barcode '%s' contains ':', which writeSnifferMtx() cannot safely serialize",
            bad_colon[1L]
        ), call. = FALSE)
    }

    # Clean only known files from earlier runs; never delete unrelated files
    known_files <- c(
        file.path(dir, "alt", c("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")),
        file.path(dir, "ref", c("matrix.mtx.gz", "barcodes.tsv.gz", "features.tsv.gz")),
        file.path(dir, "variants.tsv")
    )
    for (p in known_files) {
        if (file.exists(p)) unlink(p)
    }

    rd <- as.data.frame(SummarizedExperiment::rowData(sce), stringsAsFactors = FALSE)
    ids <- rd$feature_id
    names_clean <- rd$feature_name
    n_var <- nrow(rd)
    n_bc <- length(bcs)

    write_gz_lines <- function(path, lines) {
        con <- gzfile(path, open = "wb")
        on.exit(close(con), add = TRUE)
        if (length(lines) > 0L) {
            writeBin(charToRaw(paste0(paste(lines, collapse = "\n"), "\n")), con)
        }
    }

    for (allele in c("alt", "ref")) {
        sub_dir <- file.path(dir, allele)
        dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
        write_gz_lines(file.path(sub_dir, "barcodes.tsv.gz"), bcs)
        feat_lines <- if (n_var > 0L) {
            sprintf("%s\t%s\tCustom", ids, names_clean)
        } else {
            character()
        }
        write_gz_lines(file.path(sub_dir, "features.tsv.gz"), feat_lines)

        mat <- as(SummarizedExperiment::assay(sce, allele), "TsparseMatrix")
        ord <- order(mat@i, mat@j)
        rows <- mat@i[ord] + 1L
        cols <- mat@j[ord] + 1L
        vals <- as.integer(mat@x[ord])

        hdr <- c(
            "%%MatrixMarket matrix coordinate integer general",
            sprintf("%d %d %d", n_var, n_bc, length(vals))
        )
        body <- if (length(vals) > 0L) {
            sprintf("%d %d %d", rows, cols, vals)
        } else {
            character()
        }
        write_gz_lines(file.path(sub_dir, "matrix.mtx.gz"), c(hdr, body))
    }

    var_hdr <- "name\tchrm\tstart\tend\tref\talt\ttype\tgene"
    var_lines <- if (n_var > 0L) {
        sprintf("%s\t%s\t%d\t%d\t%s\t%s\t%s\t%s",
                names_clean, rd$chr, rd$start_orig, rd$end_orig,
                rd$ref, rd$alt, rd$type, rd$gene)
    } else {
        character()
    }
    writeLines(c(var_hdr, var_lines), file.path(dir, "variants.tsv"))
    invisible(dir)
}
