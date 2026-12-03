#' vertibound: bounds and prices for longitudinal comparison of AI judges
#'
#' The package exists to be run **before** data are collected, and to answer
#' three questions in the order they bind.
#'
#' @section What it answers:
#'
#' 1. `vb_design_rank()` -- does my panel identify the drift series at all?
#'    If the design rank minus the number of subjects is zero, no amount of
#'    data from this panel recovers the drift, and no downstream statistic
#'    can fix it.
#' 2. `vb_link_price()` -- if I bridge two instrument versions on only `ib`
#'    of `K` items, how much variance do I add? The first term of the
#'    variance does not fall with repeats.
#' 3. `vb_mde()`, `vb_tstar()`, `vb_delta_max()` -- what drift can my
#'    monitoring detect, over how many time points, and how wide a window
#'    may the two versions be scored in?
#'
#' @section What it refuses to do:
#'
#' It does not tell you whether an instrument is "good enough". That verdict
#' requires an external benchmark whose value is bounded but not known; see
#' `vb_threshold_curve()`, which returns the verdict as a function of that
#' benchmark rather than a single pass/fail. It also does not compute
#' cross-sectional generalisability coefficients: the `Gtheory4LLM` package
#' does that, and does it more completely. Use both: that one measures
#' variance shares at one instant, this one asks whether a longitudinal
#' panel can measure change at all.
#'
#' @keywords internal
"_PACKAGE"
