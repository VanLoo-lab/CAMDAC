# Guards the fst-inside-fork deadlock (known issues 2.1).
#
# `fst` is OpenMP-backed and registers no `pthread_atfork` handler, so calling
# it from a forked child can block forever -- observed as 157 threads at 0 CPU
# when the RRBS pipeline resumed from existing allele counts. data.table does
# register one and pins itself to a single thread in children, so it is safe.
#
# The workaround in use was `export OMP_NUM_THREADS=1`, which also single-threads
# data.table across the whole run and cost ~2.7x on RRBS wall time (4.3).

refs_fst <- function(e) {
    if (is.name(e)) return(as.character(e) %in% c("read_fst", "write_fst", "fst"))
    if (is.call(e) || is.pairlist(e)) {
        if (is.call(e) && length(e) >= 3 &&
            identical(e[[1]], as.name("::")) && identical(e[[2]], as.name("fst"))) {
            return(TRUE)
        }
        return(any(vapply(as.list(e), refs_fst, logical(1))))
    }
    FALSE
}

is_fork_call <- function(e) {
    if (!is.call(e)) return(FALSE)
    f <- e[[1]]
    if (is.call(f) && identical(f[[1]], as.name("::"))) f <- f[[3]]
    is.name(f) && as.character(f) %in% c("mclapply", "mcmapply", "mcMap")
}

find_fst_in_forks <- function(dir) {
    hits <- character(0)
    walk <- function(e, file) {
        if (is.call(e)) {
            if (is_fork_call(e) && refs_fst(e)) {
                hits <<- c(hits, sprintf("%s: %s", file,
                    substr(paste(deparse(e), collapse = " "), 1, 90)))
            }
            lapply(as.list(e), walk, file = file)
        }
        invisible(NULL)
    }
    for (f in list.files(dir, pattern = "\\.R$", full.names = TRUE)) {
        for (e in parse(f)) walk(e, basename(f))
    }
    hits
}

test_that("no fst call sits inside a forked child", {
    r_dir <- testthat::test_path("..", "..", "R")
    testthat::skip_if_not(dir.exists(r_dir), "package source not available")
    testthat::expect_equal(find_fst_in_forks(r_dir), character(0))
})

test_that("the audit detects the pattern it is meant to catch", {
    # Without this, the test above could pass by being broken.
    d <- withr::local_tempdir()
    writeLines(
        "x <- do.call(rbind, parallel::mclapply(files, fst::read_fst, mc.cores = n))",
        file.path(d, "buggy.R")
    )
    testthat::expect_length(find_fst_in_forks(d), 1L)
})

test_that("pipeline() pins fst but leaves data.table alone", {
    src <- paste(deparse(CAMDAC::pipeline), collapse = " ")
    # fst must be pinned: it is not fork-safe.
    testthat::expect_true(grepl("threads_fst", src, fixed = TRUE))
    # data.table must NOT be pinned here: it is fork-safe, and pinning it
    # globally is what made RRBS ~2.7x slower.
    testthat::expect_false(grepl("setDTthreads", src, fixed = TRUE))
})
