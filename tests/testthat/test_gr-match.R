library(gUtils)
library(testthat)

context("gr.match")

subject = GRanges("chr1", IRanges(1, 100))

## query with seqnames disjoint from subject, and one partly disjoint
q.disjoint = GRanges("chr5", IRanges(1, 10))
q.partial = GRanges(c("chr1", "chr5"), IRanges(c(1, 1), width = 10))

test_that("gr.match gives NA for a query with no seqlevels in common with subject", {
    ## issue #23: no Seqinfo merge warning, and no empty slices sent to mclapply
    expect_silent(res <- gr.match(q.disjoint, subject))
    expect_identical(res, NA_integer_)
    expect_silent(res.slice <- gr.match(q.disjoint, subject, max.slice = 1))
    expect_identical(res.slice, NA_integer_)
})

test_that("gr.match gives NA for a query that shares seqnames but does not overlap", {
    q.elsewhere = GRanges("chr1", IRanges(200, 300))
    expect_silent(res <- gr.match(q.elsewhere, subject))
    expect_identical(res, NA_integer_)
    expect_identical(gr.match(q.elsewhere, subject, max.slice = 1), NA_integer_)
})

test_that("gr.match returns an integer index vector, named or not, whichever path it takes", {
    ## matched and unmatched queries in the same call => integer NA for the miss
    expect_identical(gr.match(q.partial, subject), c(1L, NA_integer_))
    ## the sliced path concatenates per-slice results: same values, no split names
    res.slice = gr.match(q.partial, subject, max.slice = 1)
    expect_identical(res.slice, c(1L, NA_integer_))
    expect_null(names(res.slice))
    ## empty query
    expect_identical(gr.match(GRanges(), subject), integer(0))
    expect_identical(gr.match(GRanges(), subject, max.slice = 1), integer(0))
})

test_that("gr.match still returns the first subject by subject.id when a query matches several", {
    ## subjects 1-10 (id 1), 20-29 (id 2), 50-59 (id 3)
    subjects = GRanges("chr1", IRanges(c(1, 20, 50), width = 10))
    ## a query in the gap matches nothing
    expect_identical(gr.match(GRanges("chr1", IRanges(30, 40)), subjects), NA_integer_)
    ## a query over all three returns the lowest subject.id
    expect_identical(gr.match(GRanges("chr1", IRanges(1, 60)), subjects), 1L)
    ## a query over the last one only returns it
    expect_identical(gr.match(GRanges("chr1", IRanges(55, 60)), subjects), 3L)
})
