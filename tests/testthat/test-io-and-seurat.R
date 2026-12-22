test_that("writeSnifferTsv and writeSnifferMtx match cb_sniffer formats", {
    ext <- system.file("extdata", package = "cbsniffer")
    bam <- file.path(ext, "test.bam")
    tsv <- file.path(ext, "variants.tsv")
    ref <- file.path(ext, "reference.fa.gz")
    bcs <- file.path(ext, "barcodes.tsv")

    sce <- sniffVariants(bam, tsv, ref, bcs,
                         return_ub = TRUE, return_barcode_strings = TRUE)

    td <- tempfile("io_test_")
    dir.create(td)
    on.exit(unlink(td, recursive = TRUE), add = TRUE)

    # TSV export
    paths <- writeSnifferTsv(sce, file.path(td, "sample"))
    expect_true(all(file.exists(paths)))
    all_df <- utils::read.delim(paths["AllCounts"], stringsAsFactors = FALSE, check.names = FALSE)
    expect_identical(names(all_df), c(
        "chr", "start", "end", "ref", "alt", "type", "gene",
        "UB_DEPTH", "UB_ALT", "UB_VAF", "CB_barcodes", "CB:UB_barcodes"
    ))
    expect_equal(all_df$UB_DEPTH, c(3L, 2L, 28L, 20L, 0L, 95L))
    expect_equal(all_df$UB_ALT, c(1L, 1L, 14L, 13L, 0L, 73L))

    cb_df <- utils::read.delim(paths["counts_CB"], stringsAsFactors = FALSE, check.names = FALSE)
    expect_identical(names(cb_df), c(
        "chrm", "start", "end", "ref", "alt", "type", "gene",
        "barcode", "ref_count", "alt_count", "total_CB"
    ))
    expect_equal(sum(cb_df$alt_count), sum(all_df$UB_ALT))
    expect_equal(sum(cb_df$total_CB), sum(all_df$UB_DEPTH))

    # MTX export + cleanup of old files while keeping unrelated files
    mtx_dir <- file.path(td, "sample_matrix")
    dir.create(mtx_dir)
    writeLines("keep me", file.path(mtx_dir, "notes.txt"))
    writeSnifferMtx(sce, mtx_dir)

    expect_true(file.exists(file.path(mtx_dir, "notes.txt")))
    expect_true(file.exists(file.path(mtx_dir, "variants.tsv")))
    feats <- utils::read.delim(gzfile(file.path(mtx_dir, "alt", "features.tsv.gz")),
                               header = FALSE, stringsAsFactors = FALSE)
    expect_equal(nrow(feats), 6L)
    expect_true(all(feats[[3L]] == "Custom"))
    expect_identical(feats[3L, 1L], "1:13625741:T>C")

    # Round-trip with Seurat::Read10X if Seurat is available
    if (requireNamespace("Seurat", quietly = TRUE)) {
        alt_10x <- Seurat::Read10X(file.path(mtx_dir, "alt"))
        ref_10x <- Seurat::Read10X(file.path(mtx_dir, "ref"))
        expect_identical(dimnames(alt_10x), dimnames(ref_10x))
        expect_equal(unname(Matrix::rowSums(alt_10x)), all_df$UB_ALT)
        expect_equal(unname(Matrix::rowSums(alt_10x + ref_10x)), all_df$UB_DEPTH)
    }

    # Colon in barcode rejected by writeSnifferMtx
    sce_bad <- sce
    colnames(sce_bad)[1L] <- "A:B"
    expect_error(writeSnifferMtx(sce_bad, file.path(td, "bad_mtx")), "contains ':'")
})

test_that("Seurat v5 and v4 integration helpers work end-to-end", {
    skip_if_not_installed("SeuratObject")

    ext <- system.file("extdata", package = "cbsniffer")
    bam <- file.path(ext, "test.bam")
    tsv <- file.path(ext, "variants.tsv")
    ref <- file.path(ext, "reference.fa.gz")
    bcs <- readBarcodes(file.path(ext, "barcodes.tsv"))

    sce <- sniffVariants(bam, tsv, ref, bcs)

    # Synthetic Seurat object with a subset of tested barcodes + 5 untested cells + prefix
    set.seed(42L)
    obj_cells <- c(paste0("sampA_", bcs[seq_len(200L)]), paste0("sampA_UNTESTED", seq_len(5L), "-1"))
    counts <- Matrix::rsparsematrix(20L, length(obj_cells), density = 0.2)
    counts@x <- abs(round(counts@x * 10)) + 1
    dimnames(counts) <- list(paste0("Gene", seq_len(20L)), obj_cells)

    # Test Seurat v5 (Assay5)
    obj_v5 <- SeuratObject::CreateSeuratObject(counts = counts)
    obj_v5 <- addVariantsToSeurat(obj_v5, sce, barcode_prefix = "sampA_",
                                  assay_version = "v5", verbose = FALSE)
    expect_identical(SeuratObject::DefaultAssay(obj_v5), "RNA")
    expect_true(all(c("ALT", "REF") %in% SeuratObject::Assays(obj_v5)))
    expect_s4_class(obj_v5[["ALT"]], "Assay5")
    expect_equal(sum(obj_v5$cbsniffer_tested), 200L)

    calls_v5 <- callVariantCells(obj_v5, "1:13625741:T>C")
    expect_equal(nrow(calls_v5), length(obj_cells))
    expect_equal(sum(calls_v5$call == "not tested"), 5L)
    expect_gt(sum(calls_v5$call == "mutant"), 0L)
    expect_gt(sum(calls_v5$call == "ref only"), 0L)
    expect_true(all(is.na(calls_v5$vaf[calls_v5$depth == 0])))

    # Test Seurat v4 (Assay) explicitly
    obj_v4 <- SeuratObject::CreateSeuratObject(counts = counts)
    obj_v4 <- addVariantsToSeurat(obj_v4, sce, barcode_prefix = "sampA_",
                                  assay_version = "v4", verbose = FALSE)
    expect_s4_class(obj_v4[["ALT"]], "Assay")
    expect_false(is(obj_v4[["ALT"]], "Assay5"))
    calls_v4 <- callVariantCells(obj_v4, "1:13625741:T>C")
    expect_equal(calls_v4, calls_v5)

    # Test sniffSeurat one-liner with strip_dash1 = TRUE
    cells_nodash <- sub("-1$", "", bcs[seq_len(200L)])
    counts2 <- counts[, seq_len(200L)]
    colnames(counts2) <- cells_nodash
    obj2 <- SeuratObject::CreateSeuratObject(counts = counts2)
    obj2 <- suppressMessages(sniffSeurat(obj2, bam, tsv, ref, strip_dash1 = TRUE))
    expect_true(all(c("ALT", "REF") %in% SeuratObject::Assays(obj2)))
    calls_sce <- callVariantCells(sce[, seq_len(200L)], "1:13625741:T>C")
    calls_obj2 <- callVariantCells(obj2, "1:13625741:T>C")
    expect_equal(unname(calls_obj2$alt), unname(calls_sce$alt))
    expect_equal(unname(calls_obj2$ref), unname(calls_sce$ref))
})
