# Regression tests for the `het_baf` heterozygous-SNP BAF window.
#
# Before v0.2.1 the RRBS path ignored `CamConfig(het_baf=)` entirely: the window
# was hardcoded to 0.15/0.85 in `run_ASCAT.m()` and in
# `run_methylation_data_processing()`. These tests guard both the plumbing and
# the literals that caused it.

test_that("CamConfig resolves and validates het_baf", {
    # cna_caller="ascat" keeps the config constructor off the java/beagle
    # validation path, which needs downloaded references.
    mk <- function(...) CamConfig(outdir = withr::local_tempdir(), lib = "pe",
                                  build = "hg38", cna_caller = "ascat", ...)

    # Protocol defaults
    testthat::expect_equal(get_het_baf(mk(bsseq = "rrbs")), c(0.15, 0.85))
    testthat::expect_equal(get_het_baf(mk(bsseq = "wgbs")), c(0.08, 0.92))

    # Explicit override wins for both protocols
    testthat::expect_equal(get_het_baf(mk(bsseq = "rrbs", het_baf = c(0.2, 0.8))), c(0.2, 0.8))
    testthat::expect_equal(get_het_baf(mk(bsseq = "wgbs", het_baf = c(0.2, 0.8))), c(0.2, 0.8))

    # Malformed windows are rejected at construction, not silently recycled
    testthat::expect_error(mk(bsseq = "rrbs", het_baf = 0.2))
    testthat::expect_error(mk(bsseq = "rrbs", het_baf = c(0.8, 0.2)))
    testthat::expect_error(mk(bsseq = "rrbs", het_baf = c("0.2", "0.8")))

    # Objects predating het_baf still resolve (back-compat path in get_het_baf)
    old <- mk(bsseq = "rrbs")
    old$het_baf <- NULL
    testthat::expect_length(get_het_baf(old), 2)
})

test_that("every het_baf consumer accepts the window as an argument", {
    consumers <- c("run_ASCAT.m", "run_methylation_data_processing",
                   "process_methylation", "preprocess_rrbs_normal",
                   "plot_normal_SNP_info", "ascat.m.plotRawData")
    for (f in consumers) {
        testthat::expect_true(
            "het_baf" %in% names(formals(getFromNamespace(f, "CAMDAC"))),
            info = paste(f, "must take het_baf")
        )
    }
})

test_that("het/hom labelling tracks the configured window", {
    # Mirrors the `type` assignment in run_ASCAT.m(); a SNP at BAF 0.18 is
    # heterozygous under the RRBS default but homozygous under c(0.2, 0.8).
    label <- function(BAF, het_baf) {
        factor(ifelse(BAF < het_baf[1], "Homozygous",
               ifelse(BAF > het_baf[2], "Homozygous",
               ifelse(BAF >= het_baf[1] & BAF <= het_baf[2], "Heterozygous", NA))),
               levels = c("Homozygous", "Heterozygous"))
    }
    baf <- c(0.05, 0.18, 0.50, 0.82, 0.95)
    testthat::expect_equal(
        as.character(label(baf, c(0.15, 0.85))),
        c("Homozygous", "Heterozygous", "Heterozygous", "Heterozygous", "Homozygous")
    )
    testthat::expect_equal(
        as.character(label(baf, c(0.20, 0.80))),
        c("Homozygous", "Homozygous", "Heterozygous", "Homozygous", "Homozygous")
    )
    # A narrower window can only ever call fewer SNPs heterozygous
    testthat::expect_lte(
        sum(label(baf, c(0.20, 0.80)) == "Heterozygous"),
        sum(label(baf, c(0.15, 0.85)) == "Heterozygous")
    )
})

test_that("no BAF window literals remain on numerical code paths", {
    # Guards against the hardcoded 0.15/0.85 creeping back in. Signature
    # defaults are allowed; uses are not.
    paths <- c("run_ASCAT.m.R", "run_methylation_data_processing.R",
               "methylation.R", "helpers.R")
    for (p in paths) {
        f <- testthat::test_path("..", "..", "R", p)
        testthat::skip_if_not(file.exists(f))
        lines <- readLines(f, warn = FALSE)
        bad <- grep("0\\.15|0\\.85", lines)
        bad <- bad[!grepl("het_baf\\s*=\\s*c\\(0\\.15, 0\\.85\\)|baf_min|baf_max|^\\s*#", lines[bad])]
        testthat::expect_equal(
            lines[bad], character(0),
            info = paste("unparameterised BAF literal in", p)
        )
    }
})
