# Regression tests for the deconvolution / DMP memory fixes.
#
# Two separate problems, both on the RRBS path:
#   1. The bulk methylation rate HDI was solved once per CpG. It is the HDI of a
#      single Beta(M+1, UM+1), so it depends on nothing but the count pair and
#      collapses onto a few tens of thousands of distinct pairs.
#   2. Deconvolution and DMP calling drove their per-CpG work with
#      `parallel::mcmapply`, which forks over a multi-gigabyte data.table and
#      made peak memory scale with `n_cores x parent heap`.
# See known issues 4.4.

test_that("deduplicated bulk-rate HDI reproduces the per-row loop exactly", {
  set.seed(11)
  M <- rpois(2000, 9)
  UM <- rpois(2000, 7)

  ref <- do.call(rbind, lapply(seq_along(M), function(i) {
    HDIofICDF(ICDFname = qbeta, credMass = .99, shape1 = M[i] + 1, shape2 = UM[i] + 1)
  }))
  new <- as.matrix(calculate_counts_hdi(M, UM, n_cores = 1, digits = NULL))

  expect_equal(unname(new), unname(ref), tolerance = 1e-12)
  # The join must restore input order, not (M, UM) order.
  expect_equal(unname(new[1:50, ]), unname(ref[1:50, ]), tolerance = 1e-12)
})

test_that("calculate_counts_hdi still rounds by default, so WGBS is unchanged", {
  set.seed(12)
  M <- rpois(500, 9); UM <- rpois(500, 7)
  full <- calculate_counts_hdi(M, UM, n_cores = 1, digits = NULL)
  expect_identical(calculate_counts_hdi(M, UM, n_cores = 1), round(full, 5))
})

test_that("the bulk-rate HDI is actually deduplicated", {
  set.seed(13)
  M <- rpois(5000, 9); UM <- rpois(5000, 7)
  u <- unique_calculate_counts_hdi(M, UM, n_cores = 1)
  expect_lt(nrow(u), length(M) / 5)
  expect_identical(nrow(u), nrow(unique(data.table::data.table(M = M, UM = UM))))
})

test_that("chunked m_t HDI is bit-identical to the scalar loop when serial", {
  set.seed(14)
  n <- 600L
  M_b <- rpois(n, 10); UM_b <- rpois(n, 8)
  M_n <- rpois(n, 20); UM_n <- rpois(n, 15)
  CN <- sample(1:4, n, TRUE); CN_n <- rep(2, n); p <- 0.636

  set.seed(99)
  loop <- t(vapply(seq_len(n), function(i) {
    HDIofMCMC(M_b[i], UM_b[i], M_n[i], UM_n[i], p, CN[i], CN_n[i], 0.99)
  }, numeric(2)))
  dimnames(loop) <- NULL

  set.seed(99)
  got <- hdi_mt_chunked(M_b, UM_b, M_n, UM_n, p, CN, CN_n, n_cores = 1)
  expect_identical(got, loop)

  # Chunk size must not change the answer on the serial path.
  set.seed(99)
  expect_identical(hdi_mt_chunked(M_b, UM_b, M_n, UM_n, p, CN, CN_n,
                                  n_cores = 1, chunk = 7), loop)
})

test_that("the parallel m_t HDI path is well formed and independently seeded", {
  set.seed(15)
  n <- 400L
  M_b <- rpois(n, 10); UM_b <- rpois(n, 8)
  M_n <- rpois(n, 20); UM_n <- rpois(n, 15)
  CN <- sample(1:4, n, TRUE); CN_n <- rep(2, n); p <- 0.636

  got <- hdi_mt_chunked(M_b, UM_b, M_n, UM_n, p, CN, CN_n, n_cores = 2, chunk = 100)
  expect_identical(dim(got), c(n, 2L))
  expect_true(all(is.finite(got)))
  expect_true(all(got[, 1] <= got[, 2]))

  # Identical inputs spread across workers must not yield identical draws.
  k <- 200L
  dup <- hdi_mt_chunked(rep(M_b[1], k), rep(UM_b[1], k), rep(M_n[1], k),
                        rep(UM_n[1], k), p, rep(CN[1], k), rep(CN_n[1], k),
                        n_cores = 2, chunk = 100)
  expect_false(identical(dup[1:100, ], dup[101:200, ]))
})

test_that("hdi_mt_chunked validates its inputs", {
  expect_identical(dim(hdi_mt_chunked(numeric(0), numeric(0), numeric(0),
                                      numeric(0), 0.5, numeric(0), numeric(0))),
                   c(0L, 2L))
  expect_error(hdi_mt_chunked(1:3, 1:2, 1:3, 1:3, 0.5, 1:3, 1:3))
})

test_that("run_in_chunks gives the same answer serially and in parallel", {
  parts <- chunk_indices(1000, 100)
  expect_length(parts, 10L)
  expect_identical(unlist(parts, use.names = FALSE), 1:1000)

  f <- function(ii, k) ii * k
  environment(f) <- baseenv()
  expect_identical(run_in_chunks(parts, f, k = 3, n_cores = 1),
                   run_in_chunks(parts, f, k = 3, n_cores = 2))
})

test_that("the DMP probability is unchanged by the switch away from mcmapply", {
  # `h` is deterministic, so this must be bit-identical, not merely close.
  h <- function(alpha_n, beta_n, alpha_b, beta_b) {
    j <- seq.int(0, round(alpha_b) - 1)
    log_vals <- (lbeta(alpha_n + j, beta_n + beta_b) - log(beta_b + j) -
                   lbeta(1 + j, beta_b) - lbeta(alpha_n, beta_n))
    1 - sum(exp(log_vals))
  }
  set.seed(16)
  n <- 800L
  an <- rpois(n, 20) + 1; bn <- rpois(n, 15) + 1
  ab <- rpois(n, 10) + 1; bb <- rpois(n, 8) + 1

  ref <- vapply(seq_len(n), function(i) {
    h(alpha_n = an[i], beta_n = bn[i], alpha_b = ab[i], beta_b = bb[i])
  }, numeric(1))

  h_worker <- h
  environment(h_worker) <- baseenv()
  run_part <- function(z, .h) {
    vapply(seq_along(z$alpha_n), function(k) {
      ph <- .h(alpha_n = z$alpha_n[k], beta_n = z$beta_n[k],
               alpha_b = z$alpha_b[k], beta_b = z$beta_b[k])
      if (is.null(ph)) NA_real_ else as.numeric(ph)
    }, numeric(1))
  }
  environment(run_part) <- baseenv()
  parts <- lapply(chunk_indices(n, 200), function(ii) {
    list(alpha_n = an[ii], beta_n = bn[ii], alpha_b = ab[ii], beta_b = bb[ii])
  })

  expect_identical(unlist(run_in_chunks(parts, run_part, .h = h_worker,
                                        n_cores = 1), use.names = FALSE), ref)
  expect_identical(unlist(run_in_chunks(parts, run_part, .h = h_worker,
                                        n_cores = 2), use.names = FALSE), ref)
})

test_that("the forking drivers are not reintroduced", {
  # Source-tree check only; skipped when the tests run against an install.
  src <- "../../R"
  skip_if_not(dir.exists(src), "package sources not available")
  strip <- function(f) sub("#.*$", "", readLines(file.path(src, f)))

  expect_false(any(grepl("mcmapply", strip("get_pure_tumour_methylation.R"))))
  expect_false(any(grepl("mcmapply", strip("get_differential_methylation.R"))))
  # and the per-row HDI loop is gone from the RRBS path
  expect_false(any(grepl("mclapply", strip("run_methylation_data_processing.R"))))
})
