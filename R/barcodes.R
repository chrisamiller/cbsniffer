# Barcode reading and BAM tag validation helpers

#' Read cell barcodes from a file or character vector
#'
#' Reads one barcode per line from a plain or gzipped text file (such as
#' Cell Ranger's `barcodes.tsv.gz`), or cleans a supplied character vector.
#' Preserves first-occurrence order and collapses duplicates with a warning.
#'
#' @param barcodes Character vector of barcodes, or a scalar file path to a
#'   plain or gzipped barcode list.
#' @return Character vector of unique, non-empty barcodes in original order.
#' @export
#' @examples
#' bc_file <- system.file("extdata", "barcodes.tsv", package = "cbsniffer")
#' bcs <- readBarcodes(bc_file)
#' length(bcs)
readBarcodes <- function(barcodes) {
    if (!is.character(barcodes)) {
        stop("`barcodes` must be a file path or a character vector", call. = FALSE)
    }
    source_label <- "barcodes"
    if (length(barcodes) == 1L && file.exists(barcodes)) {
        source_label <- barcodes
        con <- if (is_gzipped_file(barcodes)) gzfile(barcodes, "rt") else file(barcodes, "rt")
        on.exit(close(con), add = TRUE)
        lines <- readLines(con, warn = FALSE)
    } else {
        lines <- barcodes
    }

    lines <- trimws(lines)
    lines <- lines[nzchar(lines) & !is.na(lines)]
    uniq <- unique(lines)
    n_dup <- length(lines) - length(uniq)
    if (n_dup > 0L) {
        warning(sprintf(
            "%s: %d repeated barcode(s); each barcode gets one matrix column",
            source_label, n_dup
        ), call. = FALSE)
    }
    uniq
}

validate_bam_tag <- function(tag, arg_name) {
    if (!is.character(tag) || length(tag) != 1L || is.na(tag) ||
        !grepl("^[A-Za-z][A-Za-z0-9]$", tag)) {
        stop(sprintf(
            "`%s` ('%s') isn't a valid BAM tag (must be two characters, such as 'CB')",
            arg_name, paste(tag, collapse = ",")
        ), call. = FALSE)
    }
    tag
}
