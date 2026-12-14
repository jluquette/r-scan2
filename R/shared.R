# Very crude method, increases sensitivity compared to requiring PASS
# or RESCUE in both cells.  Only works for 2-way sharing.

#' Classify mutations as shared or private between two cells
#'
#' Joins the candidate tables of two single cells and labels each site that
#' passes in at least one cell as shared, private or indeterminate. Use it to
#' find mutations present in both cells, e.g. to infer lineage, with more
#' sensitivity than requiring a passing call in both.
#'
#' The tables are full-joined on `chr`, `pos`, `refnt` and `altnt`; columns
#' from `d1` get the suffix `.x` and from `d2` the suffix `.y`. A site that
#' passes in at least one cell is then classified, in this order:
#'
#' * `"shared"`: both cells have at least `min.shared.alt` alt reads.
#' * `"private"`: either cell has 0 alt reads (or the site is missing from
#'   it), and both cells have depth above 5 (or missing depth).
#' * `"indeterminate"`: neither of the above.
#'
#' All other sites are `"none"`. This is a crude method and only handles two
#' cells; [shared()] with `method="classifier"` applies it to every pair of
#' cells in a list. Only the `pass` column counts as passing (signature
#' rescue calls are not considered). The default
#' `min.shared.alt=3` was raised from the 2 (`>1`) used in Ganz et al. 2024.
#'
#' @param d1,d2 [data.table::data.table]s of sites for two cells, with
#'   columns `chr`, `pos`, `refnt`, `altnt`, `pass`, `scalt` and `dp`. Both
#'   must have an index (not a key) on `chr`, `pos`, `refnt`, `altnt`: call
#'   `data.table::setindex(d, chr, pos, refnt, altnt)` first.
#' @param min.shared.alt Minimum number of alt reads in each cell for a site
#'   to be called shared.
#' @return The merged [data.table::data.table], with a `classification`
#'   column: `"shared"`, `"private"`, `"indeterminate"` or `"none"`. An error
#'   if either table lacks the index.
#' @family shared mutations
#' @template ai-note
#' @export
#' @examples
#' d1 <- data.table::data.table(chr="22", pos=c(100L, 200L, 300L, 400L),
#'     refnt="C", altnt="T", pass=c(TRUE, TRUE, TRUE, FALSE),
#'     scalt=c(5L, 4L, 6L, 3L), dp=c(20L, 15L, 25L, 10L))
#' d2 <- data.table::data.table(chr="22", pos=c(100L, 200L, 300L, 400L),
#'     refnt="C", altnt="T", pass=c(FALSE, FALSE, NA, FALSE),
#'     scalt=c(4L, 0L, 1L, 3L), dp=c(18L, 12L, 3L, 12L))
#' data.table::setindex(d1, chr, pos, refnt, altnt)
#' data.table::setindex(d2, chr, pos, refnt, altnt)
#' shared_classifier(d1, d2)[, .(pos, scalt.x, scalt.y, classification)]
shared_classifier <- function(d1, d2, min.shared.alt=3) {
    if (!("chr__pos__refnt__altnt" %in% indices(d1)))
        stop("d1 must be index()ed (not keyed) by chr, pos, refnt, altnt")
    if (!("chr__pos__refnt__altnt" %in% indices(d2)))
        stop("d2 must be index()ed (not keyed) by chr, pos, refnt, altnt")

    # Assumes setkey() has been called on d1 and d2
    d <- data.table::merge.data.table(d1, d2, all=TRUE, sort=FALSE, by=c('chr', 'pos', 'refnt', 'altnt'))

    d[, classification := 'none']

    # passing in at least one cell, 2 or more alt reads in the other
    d[((!is.na(pass.x) & pass.x) | (!is.na(pass.y) & pass.y)) &
       # Increased from >1 to >2 Apr. 25 2024.  The method used in
       # Ganz et al (2024) was >1.
       (!is.na(scalt.x) & scalt.x >= min.shared.alt) &
       (!is.na(scalt.y) & scalt.y >= min.shared.alt), classification := 'shared']

    # passing in at least one cell, 0 alt reads in other, >5 total depth in both
    d[classification != 'shared' & 
      ((!is.na(pass.x) & pass.x) | (!is.na(pass.y) & pass.y)) &
      ((is.na(scalt.x) | scalt.x == 0) | (is.na(scalt.y) | scalt.y == 0)) &   # is.na(scalt) sort of implies scalt=0
      (is.na(dp.x) | dp.x > 5) & (is.na(dp.y) | dp.y > 5),
        classification := 'private']

    # passing in one cell, but neither private nor shared definitions above apply
    d[classification != 'shared' & classification != 'private' &
      ((!is.na(pass.x) & pass.x) | (!is.na(pass.y) & pass.y)), classification := 'indeterminate']

    d
}
