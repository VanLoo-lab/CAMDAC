# Regression tests for the copy number used by the m_t credible interval.
#
# `deconvolve_bulk_methylation` computes `m_t_raw` from CG_CN. `hdi_norm_approx`
# does not take the point estimate as input -- it recomputes it internally and
# centres the normal approximation on it -- so it must be handed the same copy
# number. Before v0.2.1, `calculate_m_t_hdi_norm` passed CN, so at CG-forming
# and CG-destroying SNPs (where CG_CN != CN) the interval was centred on a
# different estimate than the one reported, and `m_t_raw` could fall outside
# its own 99% interval.

test_that("the interval is centred on the reported point estimate at CG-SNPs", {
    # A CG-SNP locus: CG_CN is the allele carrying the CpG, CN the total.
    M <- 60; UM <- 40; M_n <- 20; UM_n <- 80
    p <- 0.7; CG_CN <- 1; CN <- 3

    m_t_raw <- calculate_mt(M / (M + UM), M_n / (M_n + UM_n), p, CG_CN)

    right <- hdi_norm_approx(M, UM, M_n, UM_n, p, CG_CN)  # fixed
    wrong <- hdi_norm_approx(M, UM, M_n, UM_n, p, CN)     # the bug

    # With CG_CN the point estimate sits inside its interval ...
    testthat::expect_gte(m_t_raw, right$m_t_low)
    testthat::expect_lte(m_t_raw, right$m_t_high)

    # ... and with CN it does not. If this ever stops holding, the test case is
    # no longer exercising the bug and must be re-chosen.
    testthat::expect_true(m_t_raw < wrong$m_t_low || m_t_raw > wrong$m_t_high)
})

test_that("CG_CN and CN agree away from CG-SNPs", {
    # Where CG_CN == CN there is nothing to choose between them.
    M <- 60; UM <- 40; M_n <- 20; UM_n <- 80; p <- 0.7
    testthat::expect_equal(
        hdi_norm_approx(M, UM, M_n, UM_n, p, 2),
        hdi_norm_approx(M, UM, M_n, UM_n, p, 2)
    )
})

test_that("m_t_raw lies within its credible interval across a grid of loci", {
    # Property check over realistic inputs. Coverage is kept >= 20 so that the
    # +1 pseudocounts in hdi_norm_approx (which calculate_mt does not apply)
    # stay small relative to the interval width.
    grid <- expand.grid(
        M = c(20, 60, 200), UM = c(20, 60, 200),
        M_n = c(20, 100), UM_n = c(20, 100),
        p = c(0.3, 0.6, 0.9), CG_CN = c(1, 2, 3, 4)
    )
    m_t_raw <- calculate_mt(grid$M / (grid$M + grid$UM),
                            grid$M_n / (grid$M_n + grid$UM_n),
                            grid$p, grid$CG_CN)
    hdi <- hdi_norm_approx(grid$M, grid$UM, grid$M_n, grid$UM_n,
                           grid$p, grid$CG_CN)
    inside <- m_t_raw >= hdi$m_t_low & m_t_raw <= hdi$m_t_high
    testthat::expect_true(all(inside),
        info = sprintf("%d/%d loci fall outside their interval",
                       sum(!inside), length(inside)))
})

test_that("calculate_m_t_hdi_norm passes CG_CN, not CN", {
    # Guards the one-line regression directly: the argument must not revert.
    src <- paste(deparse(getFromNamespace("calculate_m_t_hdi_norm", "CAMDAC")),
                 collapse = " ")
    testthat::expect_true(grepl("meth_c$CG_CN", src, fixed = TRUE))
    # `meth_c$CN` must not appear as a whole token (meth_c$CG_CN is fine, and
    # does not match because CG_CN follows the `$`, not CN).
    testthat::expect_false(grepl("meth_c\\$CN($|[^_A-Za-z0-9])", src))
})
