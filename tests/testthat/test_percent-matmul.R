library(testthat)
library(GenomicRanges)

## gUtils used to bind base::`%*%` into its namespace and then register an S4
## method on it.  That combination makes R's *implicit* generic for the
## primitive fall back to a deferred default marker that never resolves, and
## since NAMESPACE exported it, every `x %*% y` in gUtils and in every package
## doing import(gUtils) (gGnome, gTrack, ...) returned a symbol instead of the
## product.  See gGnome issue #164, whose crash comes from exactly that.

test_that('plain matrix multiplication is not intercepted', {
    m = matrix(as.numeric(1:4), 2, 2)
    r = m %*% m
    expect_true(is.matrix(r))
    expect_equal(unname(r), matrix(c(7, 10, 15, 22), 2, 2))
    expect_equal(unname(matrix(c(1, 2), 1, 2) %*% matrix(c(3, 4), 2, 1)), matrix(11))
})

test_that('the GRanges %*% join still dispatches', {
    gr1 = GRanges('1', IRanges(1:3*10, width = 20), score = 1:3)
    gr2 = GRanges('1', IRanges(c(5, 25), width = 10), name = c('a', 'b'))
    res = gr1 %*% gr2
    expect_true(is(res, 'GRanges'))
    expect_equal(length(res), 4)
    expect_true(all(c('score', 'name') %in% names(values(res))))
})
