test_that("normalize_variant matches cb_sniffer.py across all variant types", {
    cases <- list(
        list("T", "C", "snp", 100L, "T", "C"),
        list("t", "c", "snp", 100L, "T", "C"),
        list("ATC", "GGC", "mnp", 100L, "AT", "GG"),
        list("CTATG", "CCATA", "mnp", 101L, "TATG", "CATA"),
        list("TG", "CG", "snp", 100L, "T", "C"),
        list("C", "-", "del", 100L, "C", ""),
        list("CAG", "-", "del", 100L, "CAG", ""),
        list("-", "A", "ins", 100L, "", "A"),
        list("-", "AT", "ins", 100L, "", "AT"),
        list("ACT", "A", "del", 101L, "CT", ""),
        list("A", "AC", "ins", 100L, "", "C"),
        list("A", "AA", "ins", 100L, "", "A"),
        list("ACCCC", "ACCC", "del", 101L, "C", ""),
        list("GACT", "GA", "del", 102L, "CT", ""),
        list("CA", "A", "del", 100L, "C", ""),
        list("ATC", "GG", "complex", 100L, "ATC", "GG"),
        list("ACCT", "GCGGGAAA", "complex", 100L, "ACCT", "GCGGGAAA"),
        list("ACCT", "ACGGGAAT", "complex", 102L, "C", "GGGAA"),
        list("ACT", "AGGT", "complex", 101L, "C", "GG"),
        list("A", "A", "none", 100L, "", "")
    )
    for (cs in cases) {
        got <- cbsniffer:::normalize_variant(100L, cs[[1L]], cs[[2L]])
        expect_identical(got$kind, cs[[3L]])
        expect_identical(got$pos, cs[[4L]])
        expect_identical(got$var_ref, cs[[5L]])
        expect_identical(got$var_alt, cs[[6L]])
    }
})

test_that("TSV validation accepts valid rows and rejects malformed alleles/coordinates", {
    td <- tempfile("tsv_val_")
    dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    valid_lines <- c(
        "1\t100\t100\tT\tC\tg\tt",
        "1\t100\t100\tt\tn\tg\tt",
        "1\t1\t1\tT\tC\tg\tt",
        "1\t100\t102\tATC\tGGC\tg\tt",
        "1\t100\t101\tCT\t-\tg\tt",
        "1\t100\t102\tACT\tA\tg\tt",
        "1\t100\t100\tA\tAAC\tg\tt",
        "1\t100\t103\tACCT\tGCGGGAAA\tg\tt",
        "1\t100\t100\t-\tAC\tg\tt",
        "1\t100\t101\t-\tAC\tg\tt",
        "1\t100\t100\tA\tT\tg\tsnp\textra",
        "1\t100\t100\tA\tT\tg\t"
    )
    f_ok <- file.path(td, "ok.tsv")
    writeLines(valid_lines, f_ok)
    v <- readVariants(f_ok)
    expect_equal(nrow(v), length(valid_lines))
    expect_identical(v$event[length(valid_lines)], "")

    # Invalid alleles
    bad_alleles <- c("<DEL>", "*", "", "A-", "--", ".", "A,C", "R", "T[2:100[")
    for (al in bad_alleles) {
        f_bad <- file.path(td, "bad.tsv")
        writeLines(sprintf("1\t100\t100\tA\t%s\tg\tt", al), f_bad)
        expect_error(readVariants(f_bad), "invalid var allele")
        writeLines(sprintf("1\t100\t100\t%s\tA\tg\tt", al), f_bad)
        expect_error(readVariants(f_bad), "invalid ref allele")
    }

    # 0-based BED-like row hint
    f_bed <- file.path(td, "bed.tsv")
    writeLines("1\t99\t100\tT\tC\tg\tt", f_bed)
    expect_error(readVariants(f_bed), "looks 0-based")

    # start < 1
    writeLines("1\t0\t1\tT\tC\tg\tt", f_bed)
    expect_error(readVariants(f_bed), "start must be at least 1")

    # trailing blank line and empty file
    writeLines(c("1\t100\t100\tT\tC\tg\tt", ""), f_bed)
    expect_error(readVariants(f_bed), "line 2: blank line")

    writeLines(character(), f_bed)
    expect_error(readVariants(f_bed), "variant file is empty")

    # Fewer than 7 columns
    writeLines("1\t100\t100\tA\tT", f_bed)
    expect_error(readVariants(f_bed), "expected at least 7 tab-separated columns")
})

test_that("VCF, gzipped VCF, BCF, INFO/END, and pass_only work", {
    ext <- system.file("extdata", package = "cbsniffer")
    vcf_path <- file.path(ext, "variants.vcf")

    expect_warning(v_all <- readVariants(vcf_path), "skipping symbolic/breakend allele")
    expect_equal(nrow(v_all), 7L)
    expect_equal(v_all$start, c(10000001L, 10066352L, 12904212L, 13562395L, 13625741L, 13625741L, 15268954L))
    expect_equal(v_all$event, c("snp", "mnp", "del", "ins", "snp", "snp", "snp"))
    expect_equal(v_all$gene[1L], ".")

    expect_warning(v_pass <- readVariants(vcf_path, pass_only = TRUE), "skipping symbolic/breakend allele")
    expect_equal(nrow(v_pass), 6L)
    expect_false(15268954L %in% v_pass$start)

    # BCF & gzipped VCF
    td <- tempfile("vcf_fmt_")
    dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)
    bcf_path <- file.path(td, "v.bcf")
    cbsniffer:::cpp_vcf_to_bcf(vcf_path, bcf_path)
    expect_warning(v_bcf <- readVariants(bcf_path), "skipping symbolic/breakend allele")
    expect_equal(v_bcf, v_all)

    gz_path <- file.path(td, "v.vcf.gz")
    con <- gzfile(gz_path, "wb")
    writeBin(readBin(vcf_path, "raw", file.info(vcf_path)$size), con)
    close(con)
    expect_warning(v_gz <- readVariants(gz_path), "skipping symbolic/breakend allele")
    expect_equal(v_gz, v_all)

    # VCF INFO/END honored and not rejected by TSV check
    end_vcf <- file.path(td, "end.vcf")
    writeLines(c(
        "##fileformat=VCFv4.2",
        "##contig=<ID=1,length=195471971>",
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        "1\t13625741\t.\tT\tC\t.\tPASS\tEND=13625750"
    ), end_vcf)
    v_end <- readVariants(end_vcf)
    expect_equal(v_end$start, 13625741L)
    expect_equal(v_end$end, 13625750L)
    expect_equal(v_end$kind, "snp")
})

test_that("in-memory data.frame and GRanges variant inputs work", {
    df <- data.frame(
        chr = c("1", "1"),
        start = c(13625741L, 12904213L),
        ref = c("T", "C"),
        alt = c("C", "-"),
        gene = c("Lactb2", "Slco5a1"),
        stringsAsFactors = FALSE
    )
    v_df <- readVariants(df)
    expect_equal(v_df$kind, c("snp", "del"))

    gr <- GenomicRanges::GRanges(
        seqnames = c("1", "1"),
        ranges = IRanges::IRanges(start = c(13625741L, 12904213L), width = 1L),
        ref = c("T", "C"),
        alt = c("C", "-"),
        gene = c("Lactb2", "Slco5a1")
    )
    v_gr <- readVariants(gr)
    expect_equal(v_gr$kind, c("snp", "del"))
})

test_that("chrom_alias, unique_feature_names, and readBarcodes behave identically", {
    expect_identical(cbsniffer:::chrom_alias(c("chr1", "1", "chrX", "X", "chrM", "MT")),
                     c("1", "chr1", "X", "chrX", "MT", "chrM"))
    expect_identical(cbsniffer:::unique_feature_names(c("a", "a", "a")), c("a", "a.1", "a.2"))
    expect_identical(cbsniffer:::unique_feature_names(c("a", "a", "a.1")), c("a", "a.2", "a.1"))
    expect_identical(cbsniffer:::unique_feature_names(c("a.1", "a", "a")), c("a.1", "a", "a.2"))

    expect_warning(bcs <- readBarcodes(c("B-1", "A-1", "B-1", "", "A-1")), "2 repeated barcode")
    expect_identical(bcs, c("B-1", "A-1"))
})
