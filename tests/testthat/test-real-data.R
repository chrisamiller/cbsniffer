test_that("test.bam default, MAPQ, BASEQ, VCF, and BiocParallel match Python cb_sniffer", {
    ext <- system.file("extdata", package = "cbsniffer")
    bam <- file.path(ext, "test.bam")
    tsv <- file.path(ext, "variants.tsv")
    vcf_tsv <- file.path(ext, "variants_vcf.tsv")
    vcf <- file.path(ext, "variants.vcf")
    ref <- file.path(ext, "reference.fa.gz")
    bcs <- file.path(ext, "barcodes.tsv")

    sce <- sniffVariants(bam, tsv, ref, bcs,
                         return_ub = TRUE, return_barcode_strings = TRUE)
    expect_s4_class(sce, "SingleCellExperiment")

    rd <- as.data.frame(SummarizedExperiment::rowData(sce))
    expect_equal(rd$start_orig, c(12904213L, 13562395L, 13625741L, 15268954L, 10000001L, 10066353L))
    expect_equal(rd$depth, c(3L, 2L, 28L, 20L, 0L, 95L))
    expect_equal(rd$alt_count, c(1L, 1L, 14L, 13L, 0L, 73L))
    expect_equal(round(rd$vaf, 2L), c(0.33, 0.50, 0.50, 0.65, 0.00, 0.77))

    # Matrix row sums match summary depth and alt_count
    alt_m <- SummarizedExperiment::assay(sce, "alt")
    ref_m <- SummarizedExperiment::assay(sce, "ref")
    expect_equal(unname(Matrix::rowSums(alt_m)), rd$alt_count)
    expect_equal(unname(Matrix::rowSums(alt_m + ref_m)), rd$depth)

    # Exact UB read sums
    ub <- as.data.frame(S4Vectors::metadata(sce)$ub_counts)
    sum_site <- function(st) {
        s <- ub[ub$start == st, ]
        c(sum(s$ref_count), sum(s$alt_count))
    }
    expect_equal(sum_site(12904213L), c(6L, 9L))
    expect_equal(sum_site(13562395L), c(14L, 13L))
    expect_equal(sum_site(13625741L), c(52L, 46L))

    # MAPQ 10 filter
    sce_mq <- sniffVariants(bam, tsv, ref, bcs, mapq = 10L)
    rd_mq <- as.data.frame(SummarizedExperiment::rowData(sce_mq))
    expect_equal(rd_mq$depth[4L], 16L)
    expect_equal(rd_mq$alt_count[4L], 10L)
    expect_equal(rd_mq$depth[-4L], rd$depth[-4L])

    # BASEQ 0, 30, 60 filters (SNV + indels)
    sce_bq0 <- sniffVariants(bam, tsv, ref, bcs, baseq = 0L, return_ub = TRUE)
    ub0 <- as.data.frame(S4Vectors::metadata(sce_bq0)$ub_counts)
    s0 <- ub0[ub0$start == 13625741L, ]
    expect_equal(c(sum(s0$ref_count), sum(s0$alt_count)), c(57L, 52L))

    sce_bq30 <- sniffVariants(bam, tsv, ref, bcs, baseq = 30L, return_ub = TRUE)
    ub30 <- as.data.frame(S4Vectors::metadata(sce_bq30)$ub_counts)
    expect_equal(c(sum(ub30$ref_count[ub30$start == 13625741L]),
                   sum(ub30$alt_count[ub30$start == 13625741L])), c(48L, 42L))
    expect_equal(c(sum(ub30$ref_count[ub30$start == 12904213L]),
                   sum(ub30$alt_count[ub30$start == 12904213L])), c(6L, 9L))
    expect_equal(c(sum(ub30$ref_count[ub30$start == 13562395L]),
                   sum(ub30$alt_count[ub30$start == 13562395L])), c(14L, 9L))

    sce_bq60 <- sniffVariants(bam, tsv, ref, bcs, baseq = 60L, return_ub = TRUE)
    ub60 <- as.data.frame(S4Vectors::metadata(sce_bq60)$ub_counts)
    expect_equal(sum(ub60$start %in% c(12904213L, 13562395L)), 0L)

    # VCF-style TSV matches dash TSV (13625741 TG/CG warns on ref mismatch 'TA')
    expect_warning(
        sce_vtsv <- sniffVariants(bam, vcf_tsv, ref, bcs),
        "ref allele doesn't match"
    )
    rd_vtsv <- as.data.frame(SummarizedExperiment::rowData(sce_vtsv))
    map_sites <- c("12904212" = 12904213L, "13562395" = 13562395L,
                   "13625741" = 13625741L, "10066352" = 10066353L)
    for (i in seq_len(nrow(rd_vtsv))) {
        dash_st <- unname(map_sites[as.character(rd_vtsv$start_orig[i])])
        j <- which(rd$start_orig == dash_st)
        expect_equal(rd_vtsv$depth[i], rd$depth[j])
        expect_equal(rd_vtsv$alt_count[i], rd$alt_count[j])
    }

    # VCF matches TSV, including multi-allelic second ALT (13625741 T>G -> 14/0)
    expect_warning(sce_vcf <- sniffVariants(bam, vcf, ref, bcs), "skipping symbolic/breakend allele")
    rd_vcf <- as.data.frame(SummarizedExperiment::rowData(sce_vcf))
    expect_equal(nrow(rd_vcf), 7L)
    g_row <- rd_vcf[rd_vcf$start_orig == 13625741L & rd_vcf$alt == "G", ]
    expect_equal(c(g_row$depth, g_row$alt_count), c(14L, 0L))

    # pass_only drops LowQual 15268954
    expect_warning(sce_pass <- sniffVariants(bam, vcf, ref, bcs, pass_only = TRUE),
                   "skipping symbolic/breakend allele")
    expect_equal(nrow(sce_pass), 6L)
    expect_false(15268954L %in% SummarizedExperiment::rowData(sce_pass)$start_orig)

    # Same ref/alt skipped with warning
    v_dup <- readVariants(tsv)[, c("chr", "start", "end", "ref", "alt", "gene", "event")]
    v_dup <- rbind(v_dup[1L, ], data.frame(chr = "1", start = 13625741L, end = 13625741L,
                                           ref = "T", alt = "T", gene = "Lactb2", event = "none"),
                   v_dup[-1L, ])
    expect_warning(sce_same <- sniffVariants(bam, v_dup, ref, bcs),
                   "skipping variant with the same ref and alt")
    expect_equal(nrow(sce_same), 6L)

    # BiocParallel chunking (>= 500 variants) matches SerialParam identically
    base_v <- readVariants(tsv)[, c("chr", "start", "end", "ref", "alt", "gene", "event")]
    big_v <- base_v[rep(seq_len(nrow(base_v)), 90L), ]
    rownames(big_v) <- NULL
    sce_ser <- sniffVariants(bam, big_v, ref, bcs, BPPARAM = BiocParallel::SerialParam())
    bp <- if (.Platform$OS.type == "windows") {
        BiocParallel::SnowParam(workers = 2L)
    } else {
        BiocParallel::MulticoreParam(workers = 2L)
    }
    sce_par <- sniffVariants(bam, big_v, ref, bcs, BPPARAM = bp)
    expect_identical(SummarizedExperiment::assay(sce_par, "alt"),
                     SummarizedExperiment::assay(sce_ser, "alt"))
    expect_identical(SummarizedExperiment::assay(sce_par, "ref"),
                     SummarizedExperiment::assay(sce_ser, "ref"))
    expect_identical(as.data.frame(SummarizedExperiment::rowData(sce_par)),
                     as.data.frame(SummarizedExperiment::rowData(sce_ser)))
})

test_that("atac.bam real data matches Python cb_sniffer across default, MAPQ, BASEQ", {
    ext <- system.file("extdata", package = "cbsniffer")
    bam <- file.path(ext, "atac.bam")
    tsv <- file.path(ext, "atac_variants.tsv")
    ref <- file.path(ext, "atac_reference.fa.gz")
    bcs <- file.path(ext, "atac_barcodes.tsv")

    # Missing atac = TRUE fails cleanly
    expect_error(sniffVariants(bam, tsv, ref, bcs), "rerun with `atac = TRUE`")

    sce <- sniffVariants(bam, tsv, ref, bcs, atac = TRUE, return_ub = TRUE)
    rd <- as.data.frame(SummarizedExperiment::rowData(sce))
    expect_equal(rd$depth, c(240L, 132L, 320L, 447L, 10L))
    expect_equal(rd$alt_count, c(121L, 68L, 176L, 182L, 10L))

    # GAPDH overlapping mates: exactly 61 fragments have both mates counted
    ub <- as.data.frame(S4Vectors::metadata(sce)$ub_counts)
    gapdh <- ub[ub$start == 6534761L, ]
    expect_equal(nrow(gapdh), 240L)
    expect_equal(sum(gapdh$total_UB == 2L), 61L)
    expect_equal(max(gapdh$total_UB), 2L)

    # Soft-clipped ATAC insertion mate agrees with its pair
    ins_ub <- ub[ub$start == 5532355L, ]
    sc_row <- ins_ub[ins_ub$barcode == "GCTTGCTCAATGCACT-1:A00519:269:H7FM2DRXX:1:2123:32353:34820", ]
    expect_equal(c(sc_row$ref_count, sc_row$alt_count), c(0L, 2L))

    # MAPQ 30
    sce_mq <- sniffVariants(bam, tsv, ref, bcs, atac = TRUE, mapq = 30L)
    rd_mq <- as.data.frame(SummarizedExperiment::rowData(sce_mq))
    expect_equal(rd_mq$depth, c(240L, 132L, 274L, 447L, 10L))
    expect_equal(rd_mq$alt_count, c(121L, 68L, 130L, 182L, 10L))

    # BASEQ 30
    sce_bq <- sniffVariants(bam, tsv, ref, bcs, atac = TRUE, baseq = 30L)
    rd_bq <- as.data.frame(SummarizedExperiment::rowData(sce_bq))
    expect_equal(rd_bq$depth, c(228L, 126L, 298L, 443L, 8L))
    expect_equal(rd_bq$alt_count, c(119L, 62L, 156L, 181L, 8L))

    # Warning when atac = TRUE is given on scRNA BAM with UMIs
    expect_warning(
        sniffVariants(file.path(ext, "test.bam"), file.path(ext, "variants.tsv"),
                      file.path(ext, "reference.fa.gz"), file.path(ext, "barcodes.tsv"),
                      atac = TRUE),
        "reads have UMIs"
    )
})

test_that("missing chromosome hints and ref allele mismatch warnings work", {
    ext <- system.file("extdata", package = "cbsniffer")
    bam <- file.path(ext, "test.bam")
    ref <- file.path(ext, "reference.fa.gz")
    bcs <- file.path(ext, "barcodes.tsv")

    # chr1 vs 1 naming hint against FASTA
    v_chr <- data.frame(chr = "chr1", start = 13625741L, end = 13625741L,
                        ref = "T", alt = "C", gene = "g", event = "snp")
    expect_error(sniffVariants(bam, v_chr, ref, bcs), "chr1 vs 1")

    # Unknown contig has no naming hint
    v_unk <- data.frame(chr = "contigZ", start = 10L, end = 10L,
                        ref = "A", alt = "C", gene = "g", event = "snp")
    expect_error(sniffVariants(bam, v_unk, ref, bcs), "no chromosome\\(s\\) contigZ")

    # Ref mismatch warns and still counts
    v_mis <- data.frame(chr = "1", start = 13625741L, end = 13625741L,
                        ref = "G", alt = "C", gene = "g", event = "snp")
    expect_warning(sce_mis <- sniffVariants(bam, v_mis, ref, bcs),
                   "ref allele doesn't match the reference \\(T\\)")
    expect_equal(nrow(sce_mis), 1L)
})

test_that("CRAM input matches BAM input on Unix", {
    skip_on_os("windows")
    ext <- system.file("extdata", package = "cbsniffer")
    bam <- file.path(ext, "test.bam")
    tsv <- file.path(ext, "variants.tsv")
    ref <- file.path(ext, "reference.fa.gz")
    bcs <- file.path(ext, "barcodes.tsv")

    td <- tempfile("cram_test_")
    dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    # Build a synthetic BAM + CRAM on contig 1 matching ref so CRAM encodes cleanly
    refseq <- make_random_ref(11L, list("99" = "TC", "101" = "G"))
    ds <- write_synthetic_dataset(td, list(
        list(cigar = "40M", seq = paste0(substr(refseq, 81, 100), "A", substr(refseq, 102, 120))),
        list(cigar = "40M", seq = substr(refseq, 81, 120))
    ), refseq = refseq)
    cram_path <- file.path(td, "synthetic.cram")
    cbsniffer:::cpp_bam_to_cram(ds$bam, cram_path, ds$ref)
    expect_true(cbsniffer:::cpp_is_cram(cram_path))

    v <- data.frame(chr = "1", start = 101L, end = 101L, ref = "C", alt = "A", gene = "g", event = "snp")
    sce_bam <- sniffVariants(ds$bam, v, ds$ref, ds$barcodes)
    sce_cram <- sniffVariants(cram_path, v, ds$ref, ds$barcodes)
    expect_identical(as.matrix(SummarizedExperiment::assay(sce_cram, "alt")),
                     as.matrix(SummarizedExperiment::assay(sce_bam, "alt")))
    expect_identical(as.matrix(SummarizedExperiment::assay(sce_cram, "ref")),
                     as.matrix(SummarizedExperiment::assay(sce_bam, "ref")))
})
