# `clean_read` used to call GenomicAlignments::explodeCigarOps and
# explodeCigarOpLengths once per read, twice over (seq and qual). From
# GenomicAlignments 1.46 those are deprecation shims that format a warning on
# every call, which came to ~63% of allele counting. They are now resolved once
# per distinct cigar. See known issues 4.5.

test_that("exploding distinct cigars once matches exploding per read", {
  skip_if_not_installed("GenomicAlignments")
  set.seed(7)
  mk <- function() {
    parts <- character(); left <- 100L
    while (left > 0) {
      op <- sample(c("M", "M", "M", "I", "D"), 1)
      n <- min(left, sample(1:40, 1))
      if (op == "D") parts <- c(parts, paste0(n, "D"))
      else { parts <- c(parts, paste0(n, op)); left <- left - n }
    }
    paste(parts, collapse = "")
  }
  cig <- replicate(200, mk())
  cig <- c(cig, sample(cig, 600, replace = TRUE))   # heavy repetition
  u <- unique(cig)
  expect_lt(length(u), length(cig))                 # dedup must actually bite

  per_read_ops  <- lapply(cig, function(c) as.character(
    suppressWarnings(GenomicAlignments::explodeCigarOps(c)[[1]])))
  per_read_lens <- lapply(cig, function(c) as.integer(
    suppressWarnings(GenomicAlignments::explodeCigarOpLengths(c)[[1]])))

  ops  <- as.list(suppressWarnings(GenomicAlignments::explodeCigarOps(u)))
  lens <- as.list(suppressWarnings(GenomicAlignments::explodeCigarOpLengths(u)))
  names(ops) <- names(lens) <- u
  cached_ops  <- lapply(cig, function(c) as.character(ops[[c]]))
  cached_lens <- lapply(cig, function(c) as.integer(lens[[c]]))

  expect_identical(cached_ops, per_read_ops)
  expect_identical(cached_lens, per_read_lens)
})

test_that("the per-read explode calls are gone from get_allele_counts", {
  src <- "../../R/get_allele_counts.R"
  skip_if_not(file.exists(src), "package sources not available")
  code <- sub("#.*$", "", readLines(src))
  # the cache must exist
  expect_true(any(grepl("cigar_cache", code)))
  # and the only remaining [[1]] explode calls are the cache-miss fallback
  expect_lte(sum(grepl("explodeCigarOps\\(cigar\\)\\[\\[1\\]\\]", code)), 1L)
})
