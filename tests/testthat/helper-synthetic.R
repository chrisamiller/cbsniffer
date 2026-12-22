# Helper utilities to construct synthetic indexed BAMs and FASTAs via Rhtslib

make_random_ref <- function(seed, fixed = list(), len = 1000L) {
    set.seed(seed)
    bases <- sample(c("A", "C", "G", "T"), len, replace = TRUE)
    for (nm in names(fixed)) {
        idx0 <- as.integer(nm)
        ins <- strsplit(fixed[[nm]], "", fixed = TRUE)[[1L]]
        bases[(idx0 + 1L):(idx0 + length(ins))] <- ins
    }
    paste(bases, collapse = "")
}

read_seq_from_ref <- function(refseq, cigar, start0 = 80L) {
    # Parse CIGAR string into ops and lengths
    m <- gregexpr("([0-9]+)([MIDNSHP=X])", cigar, perl = TRUE)
    toks <- regmatches(cigar, m)[[1L]]
    out <- character()
    r <- start0
    for (tok in toks) {
        op <- substring(tok, nchar(tok), nchar(tok))
        n <- as.integer(substring(tok, 1L, nchar(tok) - 1L))
        if (op %in% c("M", "=", "X")) {
            out <- c(out, substr(refseq, r + 1L, r + n))
            r <- r + n
        } else if (op %in% c("I", "S")) {
            out <- c(out, strrep("A", n))
        } else if (op %in% c("D", "N")) {
            r <- r + n
        }
    }
    paste(out, collapse = "")
}

write_synthetic_dataset <- function(dir, reads, refseq = strrep("A", 1000L),
                                    contig = "1", cells = NULL) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    sam_path <- file.path(dir, "synthetic.sam")
    bam_path <- file.path(dir, "synthetic.bam")
    fa_path <- file.path(dir, "ref.fa")

    hdr <- c(
        "@HD\tVN:1.6\tSO:coordinate",
        sprintf("@SQ\tSN:%s\tLN:%d", contig, nchar(refseq))
    )

    # Sort reads by 1-based POS
    starts1 <- vapply(reads, function(r) as.integer(if (is.null(r$pos1)) 81L else r$pos1), integer(1L))
    ord <- order(starts1)
    reads <- reads[ord]

    sam_lines <- character(length(reads))
    auto_cells <- character()

    for (i in seq_along(reads)) {
        r <- reads[[i]]
        qname <- if (is.null(r$qname)) sprintf("read%d", i - 1L) else r$qname
        flag <- as.integer(if (is.null(r$flag)) 0L else r$flag)
        pos1 <- as.integer(if (is.null(r$pos1)) 81L else r$pos1)
        mapq <- as.integer(if (is.null(r$mapq)) 255L else r$mapq)
        cigar <- if (is.null(r$cigar)) "*" else r$cigar
        rnext <- if (is.null(r$rnext)) "*" else r$rnext
        pnext <- as.integer(if (is.null(r$pnext)) 0L else r$pnext)
        tlen <- as.integer(if (is.null(r$tlen)) 0L else r$tlen)

        seq_s <- r$seq
        if (is.null(seq_s)) {
            seq_s <- if (cigar == "*") strrep("A", 40L) else read_seq_from_ref(refseq, cigar, pos1 - 1L)
        }
        qual_s <- if (is.null(r$qual)) {
            if (seq_s == "*") "*" else strrep("F", nchar(seq_s))
        } else {
            r$qual
        }

        tags <- r$tags
        if (is.null(tags)) {
            cb_val <- if (is.null(r$cb)) sprintf("CELL%d-1", i - 1L) else r$cb
            ub_val <- if (is.null(r$ub)) sprintf("UMI%d", i - 1L) else r$ub
            tags <- c(sprintf("CB:Z:%s", cb_val))
            if (!is.na(ub_val) && nzchar(ub_val)) {
                tags <- c(tags, sprintf("UB:Z:%s", ub_val))
            }
            auto_cells <- c(auto_cells, cb_val)
        }

        core <- sprintf("%s\t%d\t%s\t%d\t%d\t%s\t%s\t%d\t%d\t%s\t%s",
                        qname, flag, contig, pos1, mapq, cigar, rnext, pnext, tlen, seq_s, qual_s)
        if (length(tags) > 0L) {
            core <- paste(c(core, tags), collapse = "\t")
        }
        sam_lines[i] <- core
    }

    writeLines(c(hdr, sam_lines), sam_path)
    cbsniffer:::cpp_sam_to_bam(sam_path, bam_path)

    writeLines(c(paste0(">", contig), refseq), fa_path)
    cbsniffer:::cpp_build_faidx(fa_path)

    bc_vec <- if (is.null(cells)) unique(auto_cells) else cells
    bc_path <- file.path(dir, "bc.tsv")
    writeLines(bc_vec, bc_path)

    list(bam = bam_path, ref = fa_path, barcodes = bc_path, cells = bc_vec)
}
