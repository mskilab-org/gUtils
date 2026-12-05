library(gUtils)
library(testthat)

context('parse.grl / parse.gr strand in a colon separated field')

## gUtils#46: a strand written as a third colon separated field (chr:start-end:+ as eg written by
## narrowPeak / bed exports) was not parsed.  Splitting on ": - +" leaves the colon's own empty
## field behind, so "chr1:36568608-36569851:+" has 4 components rather than 3, misses the
## chr:start-end branch and is read as a whole chromosome coordinate - the range silently expands
## to 1-249250621.  A chromosome only coordinate with a strand (chr1:+) fails instead, with
## "'start' or 'end' cannot contain NAs".
##
## seqlengths are passed explicitly so the test does not depend on DEFAULT_GENOME / hg_seqlengths.
sl = c(chr1 = 249250621L, chr2 = 243199373L)

parsed = function(...) parse.grl(..., seqlengths = sl)

test_that('a colon separated strand is parsed as strand, keeping the coordinates', {
    for (st in c('+', '-')) {
        gr = parsed(sprintf('chr1:36568608-36569851:%s', st))[[1]]
        expect_equal(as.character(GenomicRanges::seqnames(gr)), 'chr1')
        expect_equal(GenomicRanges::start(gr), 36568608)
        expect_equal(GenomicRanges::end(gr), 36569851)
        expect_equal(as.character(GenomicRanges::strand(gr)), st)
    }
    ## a space before the strand always worked and must keep working
    gr = parsed('chr1:36568608-36569851 +')[[1]]
    expect_equal(GenomicRanges::start(gr), 36568608)
    expect_equal(GenomicRanges::end(gr), 36569851)
    expect_equal(as.character(GenomicRanges::strand(gr)), '+')
})

test_that('a colon separated strand on a chromosome only coordinate is the whole chromosome', {
    gr = parsed('chr1:+')[[1]]
    expect_equal(GenomicRanges::start(gr), 1)
    expect_equal(GenomicRanges::end(gr), 249250621)
    expect_equal(as.character(GenomicRanges::strand(gr)), '+')
    expect_equal(as.character(GenomicRanges::strand(parsed('chr1:-')[[1]])), '-')
    ## one based point coordinate
    gr = parsed('chr1:100:+')[[1]]
    expect_equal(c(GenomicRanges::start(gr), GenomicRanges::end(gr)), c(100, 100))
    expect_equal(as.character(GenomicRanges::strand(gr)), '+')
})

test_that('the unstranded and already supported forms are unchanged', {
    gr = parsed('chr1:100-200')[[1]]
    expect_equal(c(GenomicRanges::start(gr), GenomicRanges::end(gr)), c(100, 200))
    expect_equal(as.character(GenomicRanges::strand(gr)), '*')
    ## no strand at all: whole chromosome, unstranded
    gr = parsed('chr1')[[1]]
    expect_equal(c(GenomicRanges::start(gr), GenomicRanges::end(gr)), c(1, 249250621))
    expect_equal(as.character(GenomicRanges::strand(gr)), '*')
    ## trailing +/- attached to the coordinates
    for (st in c('+', '-')) {
        gr = parsed(sprintf('chr1:100-200%s', st))[[1]]
        expect_equal(c(GenomicRanges::start(gr), GenomicRanges::end(gr)), c(100, 200))
        expect_equal(as.character(GenomicRanges::strand(gr)), st)
    }
})

test_that('strands are parsed per range and per item of the input vector', {
    grl = parsed(c(a = 'chr1:100-200:+', b = 'chr2:300-400:-,chr1:500-600'))
    expect_equal(names(grl), c('a', 'b'))
    expect_equal(as.character(GenomicRanges::strand(grl[[1]])), '+')
    expect_equal(as.character(GenomicRanges::strand(grl[[2]])), c('-', '*'))
    expect_equal(as.character(GenomicRanges::seqnames(grl[[2]])), c('chr2', 'chr1'))
    expect_equal(GenomicRanges::start(grl[[2]]), c(300, 500))
})

test_that('parse.gr (the unlisted form) carries the strand through', {
    gr = parse.gr('chr1:36568608-36569851:+', seqlengths = sl)
    expect_equal(length(gr), 1)
    expect_equal(c(GenomicRanges::start(gr), GenomicRanges::end(gr)), c(36568608, 36569851))
    expect_equal(as.character(GenomicRanges::strand(gr)), '+')
})
