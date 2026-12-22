test_that("C++ alignment primitives match Python cb_sniffer exactly", {
    # local_score
    expect_equal(cbsniffer:::cpp_local_score("ACGT", "ACGT"), 4L)
    expect_equal(cbsniffer:::cpp_local_score("ACGT", "TTACGTTT"), 4L)
    expect_equal(cbsniffer:::cpp_local_score("ANGT", "ACGT"), 3L)
    expect_equal(cbsniffer:::cpp_local_score(
        paste0(strrep("A", 10), strrep("C", 10)),
        paste0(strrep("A", 10), "GG", strrep("C", 10))
    ), 12L)
    expect_equal(cbsniffer:::cpp_local_score(
        paste0(strrep("A", 10), "G", strrep("A", 10)),
        strrep("A", 21)
    ), 16L)
    expect_equal(cbsniffer:::cpp_local_score("", "ACGT"), 0L)

    # left_align & right_align on homopolymer TTAAAAATT
    expect_equal(cbsniffer:::cpp_left_align(4L, "A", 0L, "TTAAAAATT"), list(pos = 2L, seq = "A"))
    expect_equal(cbsniffer:::cpp_right_align(4L, "A", 1L, 0L, "TTAAAAATT"), list(pos = 6L, seq = "A"))
    expect_equal(cbsniffer:::cpp_left_align(6L, "A", 0L, "TTAAAAATT"), list(pos = 2L, seq = "A"))
    expect_equal(cbsniffer:::cpp_right_align(6L, "A", 0L, 0L, "TTAAAAATT"), list(pos = 7L, seq = "A"))

    # dinucleotide repeat GGCACACAGG
    expect_equal(cbsniffer:::cpp_left_align(6L, "CA", 0L, "GGCACACAGG"), list(pos = 2L, seq = "CA"))
    expect_equal(cbsniffer:::cpp_left_align(5L, "AC", 0L, "GGCACACAGG"), list(pos = 2L, seq = "CA"))
    expect_equal(cbsniffer:::cpp_right_align(2L, "CA", 2L, 0L, "GGCACACAGG"), list(pos = 6L, seq = "CA"))

    # complex_span
    rpt_ref <- make_random_ref(3L, list("80" = paste0("C", strrep("A", 9), strrep("T", 10), strrep("G", 10), "C")))
    expect_equal(unname(cbsniffer:::cpp_complex_span(99L, 1L, "GG", 0L, rpt_ref)), c(90L, 100L))
    expect_equal(unname(cbsniffer:::cpp_complex_span(90L, 1L, "AA", 0L, rpt_ref)), c(89L, 99L))
    expect_equal(unname(cbsniffer:::cpp_complex_span(90L, 1L, "CC", 0L, rpt_ref)), c(89L, 91L))
})

test_that("UMI 75% consensus thresholds and ambiguous UMI dropping work", {
    td <- tempfile("umi_cons_")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    # cell1/umi1: 3 alt + 1 ref -> alt (75%)
    # cell1/umi2: 1 alt + 1 ref -> dropped (50%)
    # cell2/umi3: 4 ref         -> ref (100%)
    # cell3/umi4: 2 ref + 1 alt -> dropped (67%)
    mk <- function(idx, cb, ub, alt) {
        seq <- paste0(strrep("A", 19), if (alt) "C" else "A", strrep("A", 20))
        list(qname = paste0("r", idx), cigar = "40M", seq = seq, cb = cb, ub = ub)
    }
    reads <- list(
        mk(1, "CELL1", "U1", TRUE), mk(2, "CELL1", "U1", TRUE),
        mk(3, "CELL1", "U1", TRUE), mk(4, "CELL1", "U1", FALSE),
        mk(5, "CELL1", "U2", TRUE), mk(6, "CELL1", "U2", FALSE),
        mk(7, "CELL2", "U3", FALSE), mk(8, "CELL2", "U3", FALSE),
        mk(9, "CELL2", "U3", FALSE), mk(10, "CELL2", "U3", FALSE),
        mk(11, "CELL3", "U4", FALSE), mk(12, "CELL3", "U4", FALSE),
        mk(13, "CELL3", "U4", TRUE)
    )
    ds <- write_synthetic_dataset(td, reads, cells = c("CELL1", "CELL2", "CELL3"))
    v <- data.frame(chr = "1", start = 100L, end = 100L, ref = "A", alt = "C", gene = "g", event = "snp")
    sce <- sniffVariants(ds$bam, v, ds$ref, ds$barcodes,
                         return_ub = TRUE, return_barcode_strings = TRUE)
    rd <- as.data.frame(SummarizedExperiment::rowData(sce))
    expect_equal(c(rd$depth, rd$alt_count), c(2L, 1L))
    expect_identical(rd$cb_barcodes, "CELL1")
    expect_identical(rd$ub_barcodes, "CELL1:U1")
    ub <- as.data.frame(S4Vectors::metadata(sce)$ub_counts)
    expect_false("CELL1:U2" %in% ub$barcode)
    expect_false("CELL3:U4" %in% ub$barcode)
})

test_that("SNV third allele, MNP partial/gap/low-bq, and soft-clipped indels work", {
    td <- tempfile("syn_indel_")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    # Soft-clipped insertion + tandem duplication + complex variant shifted into repeats
    ins6 <- "TTGACA"
    ins6_ref <- make_random_ref(2L, list("99" = "C", "100" = "G"))
    ins6_alt <- paste0(substr(ins6_ref, 1, 100), ins6, substr(ins6_ref, 101, 1000))

    # Test clipped at multiple offsets and low-quality inserted bases
    d1 <- file.path(td, "ins6")
    full <- substr(ins6_alt, 81, 126)
    low_q_ins <- paste0(strrep("F", 20), strrep("#", 6), strrep("F", 20))
    reads_ins <- list(
        list(cigar = "20M6I20M", seq = full),
        list(cigar = "20M6I20M", seq = full, qual = low_q_ins),
        list(cigar = "20M26S", seq = full, qual = low_q_ins),
        list(cigar = "20M26S", seq = full),
        list(cigar = "46M", seq = substr(ins6_ref, 81, 126))
    )
    ds1 <- write_synthetic_dataset(d1, reads_ins, refseq = ins6_ref)
    v_ins <- data.frame(chr = "1", start = 100L, end = 100L, ref = "-", alt = ins6, gene = "g", event = "ins")

    sce_bq0 <- sniffVariants(ds1$bam, v_ins, ds1$ref, ds1$barcodes, baseq = 0L)
    expect_equal(c(SummarizedExperiment::rowData(sce_bq0)$depth,
                   SummarizedExperiment::rowData(sce_bq0)$alt_count), c(5L, 4L))

    sce_bq20 <- sniffVariants(ds1$bam, v_ins, ds1$ref, ds1$barcodes, baseq = 20L)
    expect_equal(c(SummarizedExperiment::rowData(sce_bq20)$depth,
                   SummarizedExperiment::rowData(sce_bq20)$alt_count), c(3L, 2L))

    # Complex variant shifted into flanking repeats (review 1.1)
    d2 <- file.path(td, "cpx_rpt")
    rpt_ref <- make_random_ref(3L, list("80" = paste0("C", strrep("A", 9), strrep("T", 10), strrep("G", 10), "C")))
    rpt_alt <- paste0(substr(rpt_ref, 1, 99), "GG", substr(rpt_ref, 101, 1000))
    reads_cpx <- list(
        list(cigar = "10M1D19M2I19M", seq = substr(rpt_alt, 81, 130)),
        list(cigar = "19M1D10M2I19M", seq = substr(rpt_alt, 81, 130)),
        list(cigar = "19M1X10M1I19M", seq = substr(rpt_alt, 81, 130)),
        list(cigar = "50M", seq = substr(rpt_ref, 81, 130))
    )
    ds2 <- write_synthetic_dataset(d2, reads_cpx, refseq = rpt_ref)
    v_cpx <- data.frame(chr = "1", start = 100L, end = 100L, ref = "T", alt = "GG", gene = "g", event = "complex")
    sce_cpx <- sniffVariants(ds2$bam, v_cpx, ds2$ref, ds2$barcodes)
    expect_equal(c(SummarizedExperiment::rowData(sce_cpx)$depth,
                   SummarizedExperiment::rowData(sce_cpx)$alt_count), c(4L, 3L))
})

test_that("read_once, QC-fail, secondary, custom tags, integer tags, and STARsolo '-' work", {
    td <- tempfile("tags_flags_")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    # Custom tags: integer CB (BD Rhapsody) + MA UMI + STARsolo '-' unassigned UMI skipped
    d1 <- file.path(td, "rhapsody")
    alt_seq <- paste0(strrep("A", 19), "C", strrep("A", 20))
    ref_seq <- strrep("A", 40)
    reads <- list(
        list(qname = "r1", cigar = "40M", seq = alt_seq, tags = c("CB:i:7", "MA:Z:U1")),
        list(qname = "r2", cigar = "40M", seq = ref_seq, tags = c("CB:i:70", "MA:Z:U2")),
        list(qname = "r3", cigar = "40M", seq = alt_seq, tags = c("CB:i:7", "MA:Z:-")),    # skipped
        list(qname = "r4", cigar = "40M", seq = alt_seq, flag = 0x100L, tags = c("CB:i:7", "MA:Z:U4")), # secondary skipped
        list(qname = "r5", cigar = "40M", seq = alt_seq, flag = 0x200L, tags = c("CB:i:7", "MA:Z:U5")), # qcfail skipped
        list(qname = "r1", cigar = "40M", seq = ref_seq, flag = 0x800L, tags = c("CB:i:7", "MA:Z:U1"))  # supp loses to primary
    )
    ds <- write_synthetic_dataset(d1, reads, cells = c("7", "70"))
    v <- data.frame(chr = "1", start = 100L, end = 100L, ref = "A", alt = "C", gene = "g", event = "snp")

    sce <- sniffVariants(ds$bam, v, ds$ref, ds$barcodes, umi_tag = "MA", return_barcode_strings = TRUE)
    rd <- as.data.frame(SummarizedExperiment::rowData(sce))
    expect_equal(c(rd$depth, rd$alt_count), c(2L, 1L))
    expect_identical(rd$ub_barcodes, "7:U1")

    # Wrong UMI tag errors with hint
    expect_error(sniffVariants(ds$bam, v, ds$ref, ds$barcodes, umi_tag = "XM"),
                 "have a UMI \\(XM tag\\)")

    # Invalid tag name errors
    expect_error(sniffVariants(ds$bam, v, ds$ref, ds$barcodes, cell_tag = "CBX"),
                 "isn't a valid BAM tag")
})

test_that("long-read homopolymer warning fires only for reads > 600 bp", {
    td <- tempfile("long_hp_")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    refseq <- paste0(substr(strrep("ACGT", 25), 1, 99), "C", strrep("A", 6), "C", strrep("ACGT", 223), "A")
    v <- data.frame(chr = "1", start = 101L, end = 101L, ref = "A", alt = "-", gene = "g", event = "del")

    # 600 bp -> no warning
    d_short <- file.path(td, "short")
    ds_s <- write_synthetic_dataset(d_short, list(
        list(qname = "r1", pos1 = 61L, cigar = "600M", seq = substr(refseq, 61, 660), cb = "CELL1", ub = "U1")
    ), refseq = refseq, cells = "CELL1")
    expect_no_warning(sniffVariants(ds_s$bam, v, ds_s$ref, ds_s$barcodes))

    # 601 bp -> homopolymer warning
    d_long <- file.path(td, "long")
    ds_l <- write_synthetic_dataset(d_long, list(
        list(qname = "r1", pos1 = 61L, cigar = "601M", seq = substr(refseq, 61, 661), cb = "CELL1", ub = "U1"),
        list(qname = "r2", pos1 = 61L, cigar = "43M1D558M",
             seq = paste0(substr(refseq, 61, 103), substr(refseq, 105, 662)), cb = "CELL1", ub = "U2")
    ), refseq = refseq, cells = "CELL1")
    expect_warning(
        sce_l <- sniffVariants(ds_l$bam, v, ds_l$ref, ds_l$barcodes),
        "a run of 6 As"
    )
    expect_equal(c(SummarizedExperiment::rowData(sce_l)$depth,
                   SummarizedExperiment::rowData(sce_l)$alt_count), c(2L, 1L))
})

test_that("MateOverlap handles overlapping proper pairs in RNA mode", {
    td <- tempfile("overlap_")
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    # Proper pair overlapping at pos 100: mate1 has alt 'C' (Q37='F'), mate2 has ref 'A' (Q10='+').
    # Under MateOverlap, mate1 keeps 0.8*37 = 29, mate2 drops to 0.
    # At baseq = 1, only mate1 (alt) survives -> UMI is 1 alt, 0 ref (not 50/50 discordant!).
    alt_seq <- paste0(strrep("A", 19), "C", strrep("A", 20))
    ref_seq <- strrep("A", 40)
    reads <- list(
        list(qname = "pair1", flag = bitwOr(0x1L, bitwOr(0x2L, 0x40L)),
             pos1 = 81L, cigar = "40M", rnext = "=", pnext = 81L, tlen = 40L,
             seq = alt_seq, qual = strrep("F", 40), cb = "CELL1", ub = "U1"),
        list(qname = "pair1", flag = bitwOr(0x1L, bitwOr(0x2L, 0x80L)),
             pos1 = 81L, cigar = "40M", rnext = "=", pnext = 81L, tlen = -40L,
             seq = ref_seq, qual = strrep("+", 40), cb = "CELL1", ub = "U1")
    )
    ds <- write_synthetic_dataset(td, reads, cells = "CELL1")
    v <- data.frame(chr = "1", start = 100L, end = 100L, ref = "A", alt = "C", gene = "g", event = "snp")

    sce <- sniffVariants(ds$bam, v, ds$ref, ds$barcodes, baseq = 1L)
    expect_equal(c(SummarizedExperiment::rowData(sce)$depth,
                   SummarizedExperiment::rowData(sce)$alt_count), c(1L, 1L))

    # At baseq = 30, mate1's reduced quality (29) fails baseq -> 0 depth
    sce30 <- sniffVariants(ds$bam, v, ds$ref, ds$barcodes, baseq = 30L)
    expect_equal(SummarizedExperiment::rowData(sce30)$depth, 0L)
})
