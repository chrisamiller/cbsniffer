# Variant parsing, normalization, validation, and chromosome checking

.KIND_CODES <- c(snp = 0L, mnp = 1L, ins = 2L, del = 3L, complex = 4L, none = 5L)

#' Normalize a single variant allele pair
#'
#' Mirrors `GenomicPosition.normalize()` in `cb_sniffer.py`: trims shared
#' trailing and leading bases for VCF-style variants and classifies each
#' variant as `snp`, `mnp`, `ins`, `del`, `complex`, or `none`.
#'
#' @param start Integer 1-based start position.
#' @param ref Character reference allele (`"-"`, or `A/C/G/T/N` string).
#' @param alt Character alternate allele (`"-"`, or `A/C/G/T/N` string).
#' @return A list with elements `kind`, `pos`, `var_ref`, and `var_alt`.
#' @keywords internal
normalize_variant <- function(start, ref, alt) {
    start <- as.integer(start)
    ref_raw <- as.character(ref)
    alt_raw <- as.character(alt)
    ref_s <- if (ref_raw == "-") "" else toupper(ref_raw)
    alt_s <- if (alt_raw == "-") "" else toupper(alt_raw)
    pos <- start
    vcf_style <- !(ref_raw == "-" || alt_raw == "-")

    if (vcf_style) {
        if (nchar(ref_s) != nchar(alt_s) &&
            nchar(ref_s) >= 1L && nchar(alt_s) >= 1L &&
            substr(ref_s, 1L, 1L) == substr(alt_s, 1L, 1L)) {
            ref_s <- substr(ref_s, 2L, nchar(ref_s))
            alt_s <- substr(alt_s, 2L, nchar(alt_s))
            pos <- pos + 1L
        }
        while (nchar(ref_s) > 0L && nchar(alt_s) > 0L &&
               substr(ref_s, nchar(ref_s), nchar(ref_s)) ==
               substr(alt_s, nchar(alt_s), nchar(alt_s))) {
            ref_s <- substr(ref_s, 1L, nchar(ref_s) - 1L)
            alt_s <- substr(alt_s, 1L, nchar(alt_s) - 1L)
        }
        while (nchar(ref_s) > 0L && nchar(alt_s) > 0L &&
               substr(ref_s, 1L, 1L) == substr(alt_s, 1L, 1L)) {
            ref_s <- substr(ref_s, 2L, nchar(ref_s))
            alt_s <- substr(alt_s, 2L, nchar(alt_s))
            pos <- pos + 1L
        }
    }

    nr <- nchar(ref_s)
    na <- nchar(alt_s)
    if (nr > 0L && na == 0L) {
        kind <- "del"
    } else if (na > 0L && nr == 0L) {
        kind <- "ins"
        if (vcf_style) {
            pos <- pos - 1L
        }
    } else if (nr > 0L && nr == na) {
        kind <- if (nr == 1L) "snp" else "mnp"
    } else if (nr > 0L) {
        kind <- "complex"
    } else {
        kind <- "none"
    }

    list(kind = kind, pos = pos, var_ref = ref_s, var_alt = alt_s)
}

check_tsv_row <- function(start, end, ref, alt, context = NULL) {
    prefix <- if (is.null(context)) "" else paste0(context, ": ")
    for (nm in c("ref", "var")) {
        allele <- if (nm == "ref") ref else alt
        if (allele != "-" && (!nzchar(allele) || grepl("[^ACGTNacgtn]", allele))) {
            stop(prefix, sprintf(
                "invalid %s allele '%s': expected - or a string of A, C, G, T or N",
                nm, allele
            ), call. = FALSE)
        }
    }
    if (is.na(start) || start < 1L) {
        stop(prefix, sprintf(
            "start must be at least 1 (coordinates are 1-based), found %s", start
        ), call. = FALSE)
    }
    if (ref == "-") {
        if (!(end %in% c(start, start + 1L))) {
            stop(prefix, sprintf(
                "expected stop %d or %d for an insertion after base %d, found %d",
                start, start + 1L, start, end
            ), call. = FALSE)
        }
        return(invisible(TRUE))
    }
    expected <- start + nchar(ref) - 1L
    if (is.na(end) || end != expected) {
        hint <- ""
        if (!is.na(end) && end == expected + 1L) {
            hint <- ". The row looks 0-based (BED-like); start must be 1-based"
        }
        stop(prefix, sprintf(
            "expected stop %d for start %d and a %d-base ref, found %s%s",
            expected, start, nchar(ref), end, hint
        ), call. = FALSE)
    }
    invisible(TRUE)
}

is_gzipped_file <- function(path) {
    con <- file(path, "rb")
    on.exit(close(con), add = TRUE)
    hdr <- readBin(con, what = "raw", n = 2L)
    length(hdr) == 2L && hdr[1L] == as.raw(0x1f) && hdr[2L] == as.raw(0x8b)
}

is_vcf_file <- function(path) {
    con <- if (is_gzipped_file(path)) gzfile(path, "rb") else file(path, "rb")
    on.exit(close(con), add = TRUE)
    hdr <- readBin(con, what = "raw", n = 16L)
    if (length(hdr) < 3L) return(FALSE)
    txt <- rawToChar(hdr[hdr != as.raw(0L)])
    startsWith(txt, "##fileformat=VCF") || startsWith(txt, "BCF")
}

is_tsv_header_line <- function(line) {
    if (startsWith(line, "#")) return(TRUE)
    fields <- strsplit(sub("\r?\n$", "", line), "\t", fixed = TRUE)[[1L]]
    if (length(fields) < 2L) return(FALSE)
    suppressWarnings(is.na(as.integer(fields[2L])))
}

read_tsv_variants <- function(path) {
    con <- if (is_gzipped_file(path)) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con), add = TRUE)
    lines <- readLines(con, warn = FALSE)
    if (length(lines) == 0L) {
        stop(path, ": variant file is empty", call. = FALSE)
    }
    start_idx <- 1L
    if (is_tsv_header_line(lines[1L])) {
        start_idx <- 2L
    }
    if (start_idx > length(lines)) {
        return(data.frame(
            chr = character(), start = integer(), end = integer(),
            ref = character(), alt = character(),
            gene = character(), event = character(),
            stringsAsFactors = FALSE
        ))
    }

    idx_seq <- seq.int(start_idx, length(lines))
    n <- length(idx_seq)
    chrs <- character(n)
    starts <- integer(n)
    ends <- integer(n)
    refs <- character(n)
    alts <- character(n)
    genes <- character(n)
    events <- character(n)

    for (k in seq_len(n)) {
        line_num <- idx_seq[k]
        raw_line <- sub("\r$", "", lines[line_num])
        if (!nzchar(trimws(raw_line))) {
            stop(sprintf("%s: line %d: blank line: '%s'", path, line_num, raw_line),
                 call. = FALSE)
        }
        fields <- strsplit(paste0(raw_line, "\x01"), "\t", fixed = TRUE)[[1L]]
        fields[length(fields)] <- sub("\x01$", "", fields[length(fields)])
        if (length(fields) < 7L) {
            stop(sprintf(
                "%s: line %d: expected at least 7 tab-separated columns, found %d: '%s'",
                path, line_num, length(fields), raw_line
            ), call. = FALSE)
        }
        st <- suppressWarnings(as.integer(fields[2L]))
        en <- suppressWarnings(as.integer(fields[3L]))
        if (is.na(st) || is.na(en) || !grepl("^-?[0-9]+$", fields[2L]) ||
            !grepl("^-?[0-9]+$", fields[3L])) {
            stop(sprintf(
                "%s: line %d: start and stop must be integers: '%s'",
                path, line_num, raw_line
            ), call. = FALSE)
        }
        ctx <- sprintf("%s: line %d", path, line_num)
        check_tsv_row(st, en, fields[4L], fields[5L], context = ctx)

        chrs[k] <- fields[1L]
        starts[k] <- st
        ends[k] <- en
        refs[k] <- fields[4L]
        alts[k] <- fields[5L]
        genes[k] <- fields[6L]
        events[k] <- fields[7L]
    }

    data.frame(
        chr = chrs, start = starts, end = ends,
        ref = refs, alt = alts, gene = genes, event = events,
        stringsAsFactors = FALSE
    )
}

#' Read and normalize variants for cbsniffer
#'
#' Accepts a file path (VCF, gzipped/bgzipped VCF, BCF, or cb_sniffer 7-column
#' TSV with optional header), a `data.frame`/`DataFrame`, a `GRanges`, or a
#' `VRanges` object.
#'
#' @param variants Path to a VCF/BCF/TSV file, or a `data.frame`, `GRanges`,
#'   or `VRanges` describing variants.
#' @param pass_only Logical; for VCF/BCF input, skip records whose `FILTER` is
#'   not `PASS` or `.`. Default `FALSE`.
#' @return A `data.frame` of normalized variants with columns `chr`, `start`,
#'   `end`, `ref`, `alt`, `gene`, `event`, `kind`, `kind_code`, `pos`,
#'   `var_ref`, and `var_alt`.
#' @export
#' @examples
#' vcf <- system.file("extdata", "variants.vcf", package = "cbsniffer")
#' head(readVariants(vcf))
readVariants <- function(variants, pass_only = FALSE) {
    from_vcf <- FALSE

    if (is.character(variants) && length(variants) == 1L) {
        if (!file.exists(variants)) {
            stop("Variant file not found: ", variants, call. = FALSE)
        }
        if (is_vcf_file(variants)) {
            from_vcf <- TRUE
            raw <- cpp_read_vcf_variants(variants, isTRUE(pass_only))
            for (w in raw$warnings) warning(w, call. = FALSE)
            df <- data.frame(
                chr = raw$chr,
                start = as.integer(raw$start),
                end = as.integer(raw$end),
                ref = raw$ref,
                alt = raw$alt,
                gene = raw$gene,
                event = rep(".", length(raw$chr)),
                stringsAsFactors = FALSE
            )
        } else {
            df <- read_tsv_variants(variants)
        }
    } else if (is(variants, "VRanges")) {
        df <- data.frame(
            chr = as.character(GenomicRanges::seqnames(variants)),
            start = as.integer(GenomicRanges::start(variants)),
            end = as.integer(GenomicRanges::end(variants)),
            ref = as.character(S4Vectors::mcols(variants)$ref),
            alt = as.character(S4Vectors::mcols(variants)$alt),
            gene = if ("gene" %in% names(S4Vectors::mcols(variants))) {
                as.character(S4Vectors::mcols(variants)$gene)
            } else {
                rep(".", length(variants))
            },
            event = if ("event" %in% names(S4Vectors::mcols(variants))) {
                as.character(S4Vectors::mcols(variants)$event)
            } else {
                rep(".", length(variants))
            },
            stringsAsFactors = FALSE
        )
        if (is.null(df$ref) || length(df$ref) == 0L) {
            if (requireNamespace("VariantAnnotation", quietly = TRUE)) {
                df$ref <- as.character(VariantAnnotation::ref(variants))
                df$alt <- as.character(VariantAnnotation::alt(variants))
            }
        }
    } else if (is(variants, "GRanges")) {
        mc <- S4Vectors::mcols(variants)
        ref_col <- intersect(c("ref", "REF"), names(mc))[1L]
        alt_col <- intersect(c("alt", "ALT", "var"), names(mc))[1L]
        if (is.na(ref_col) || is.na(alt_col)) {
            stop("GRanges input must have 'ref' and 'alt' metadata columns", call. = FALSE)
        }
        gene_col <- intersect(c("gene", "gene_name", "ID"), names(mc))[1L]
        ev_col <- intersect(c("event", "type", "trv_type"), names(mc))[1L]
        df <- data.frame(
            chr = as.character(GenomicRanges::seqnames(variants)),
            start = as.integer(GenomicRanges::start(variants)),
            end = as.integer(GenomicRanges::end(variants)),
            ref = as.character(mc[[ref_col]]),
            alt = as.character(mc[[alt_col]]),
            gene = if (!is.na(gene_col)) as.character(mc[[gene_col]]) else rep(".", length(variants)),
            event = if (!is.na(ev_col)) as.character(mc[[ev_col]]) else rep(".", length(variants)),
            stringsAsFactors = FALSE
        )
    } else if (is.data.frame(variants) || is(variants, "DataFrame")) {
        vdf <- as.data.frame(variants, stringsAsFactors = FALSE)
        pick_col <- function(candidates, required = TRUE) {
            hit <- intersect(candidates, names(vdf))[1L]
            if (is.na(hit) && required) {
                stop("Variant table missing required column (expected one of: ",
                     paste(candidates, collapse = ", "), ")", call. = FALSE)
            }
            hit
        }
        c_chr <- pick_col(c("chr", "chrm", "chrom", "seqnames"))
        c_st <- pick_col(c("start", "pos", "POS"))
        c_en <- pick_col(c("end", "stop"), required = FALSE)
        c_ref <- pick_col(c("ref", "REF"))
        c_alt <- pick_col(c("alt", "var", "ALT"))
        c_gene <- pick_col(c("gene", "gene_name", "ID"), required = FALSE)
        c_ev <- pick_col(c("event", "type", "trv_type"), required = FALSE)

        chrs <- as.character(vdf[[c_chr]])
        starts <- as.integer(vdf[[c_st]])
        refs <- as.character(vdf[[c_ref]])
        alts <- as.character(vdf[[c_alt]])
        ends <- if (!is.na(c_en)) {
            as.integer(vdf[[c_en]])
        } else {
            ifelse(refs == "-", starts, starts + nchar(refs) - 1L)
        }
        df <- data.frame(
            chr = chrs,
            start = starts,
            end = ends,
            ref = refs,
            alt = alts,
            gene = if (!is.na(c_gene)) as.character(vdf[[c_gene]]) else rep(".", nrow(vdf)),
            event = if (!is.na(c_ev)) as.character(vdf[[c_ev]]) else rep(".", nrow(vdf)),
            stringsAsFactors = FALSE
        )
        for (i in seq_len(nrow(df))) {
            check_tsv_row(df$start[i], df$end[i], df$ref[i], df$alt[i],
                          context = sprintf("row %d", i))
        }
    } else {
        stop("`variants` must be a file path, data.frame, GRanges, or VRanges", call. = FALSE)
    }

    n <- nrow(df)
    if (n == 0L) {
        df$kind <- character()
        df$kind_code <- integer()
        df$pos <- integer()
        df$var_ref <- character()
        df$var_alt <- character()
        return(df)
    }

    kinds <- character(n)
    positions <- integer(n)
    var_refs <- character(n)
    var_alts <- character(n)

    for (i in seq_len(n)) {
        norm <- normalize_variant(df$start[i], df$ref[i], df$alt[i])
        kinds[i] <- norm$kind
        positions[i] <- norm$pos
        var_refs[i] <- norm$var_ref
        var_alts[i] <- norm$var_alt
    }

    if (from_vcf) {
        df$event <- kinds
    }
    df$kind <- kinds
    df$kind_code <- unname(.KIND_CODES[kinds])
    df$pos <- positions
    df$var_ref <- var_refs
    df$var_alt <- var_alts
    df
}

chrom_alias <- function(name) {
    vapply(name, function(nm) {
        if (nm == "chrM") return("MT")
        if (nm == "MT") return("chrM")
        if (startsWith(nm, "chr")) substring(nm, 4L) else paste0("chr", nm)
    }, character(1L), USE.NAMES = FALSE)
}

missing_chroms_message <- function(variant_chrs, references, path) {
    missing <- sort(setdiff(unique(variant_chrs), references))
    if (length(missing) == 0L) return(NULL)
    msg <- sprintf("%s: no chromosome(s) %s", path, paste(missing, collapse = ", "))
    aliases <- chrom_alias(missing)
    hit <- aliases %in% references
    if (any(hit)) {
        renamed <- sprintf("%s vs %s", missing[hit], aliases[hit])
        msg <- paste0(
            msg,
            sprintf(
                ". Are the naming conventions different between the variants and %s (%s)?",
                basename(path), paste(renamed, collapse = ", ")
            )
        )
    }
    msg
}

unique_feature_names <- function(names) {
    names <- as.character(names)
    n <- length(names)
    if (n == 0L || !anyDuplicated(names)) {
        return(names)
    }
    taken <- new.env(hash = TRUE, parent = emptyenv())
    seen <- new.env(hash = TRUE, parent = emptyenv())
    next_i <- new.env(hash = TRUE, parent = emptyenv())
    for (nm in unique(names)) taken[[nm]] <- TRUE
    out <- character(n)
    for (k in seq_len(n)) {
        nm <- names[k]
        if (!exists(nm, envir = seen, inherits = FALSE)) {
            seen[[nm]] <- TRUE
            out[k] <- nm
        } else {
            i <- if (exists(nm, envir = next_i, inherits = FALSE)) next_i[[nm]] else 1L
            cand <- paste0(nm, ".", i)
            while (exists(cand, envir = seen, inherits = FALSE) ||
                   exists(cand, envir = taken, inherits = FALSE)) {
                i <- i + 1L
                cand <- paste0(nm, ".", i)
            }
            next_i[[nm]] <- i + 1L
            seen[[cand]] <- TRUE
            out[k] <- cand
        }
    }
    out
}

make_feature_names <- function(chrs, starts, refs, alts) {
    if (length(chrs) == 0L) {
        return(list(ids = character(), names = character()))
    }
    raw_ids <- sprintf("%s:%d:%s>%s", chrs, as.integer(starts), refs, alts)
    ids <- unique_feature_names(raw_ids)
    # Seurat replaces '_' and '|' with '-'; doing it up front keeps names
    # identical across Seurat, SingleCellExperiment, and 10x matrix exports
    names <- unique_feature_names(gsub("[_|]", "-", ids))
    list(ids = ids, names = names)
}
