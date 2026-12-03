#' Single-rating reliability of the human anchor, from three or more AI judges
#'
#' Estimates `rho_H = Var(T) / Var(H)`, the reliability of one human rating
#' against the true score, **without** borrowing a two-rater agreement figure.
#'
#' @param y A numeric matrix or data frame, one column per AI judge, one row
#'   per item. Rows must be complete across all columns used.
#' @param h Numeric vector of human scores, same length as `nrow(y)`.
#' @param pairs Optional list of length-2 integer vectors selecting which
#'   judge pairs to use. Default: all pairs.
#'
#' @return A list of class `vb_rho` with `rho` (the median over pairs),
#'   `per_pair`, `n_pairs`, `spread`, `direction`, and `caveats`.
#'
#' @details
#' Under the model `y_j = a_j + b_j T + e_j` (the AI reads the essay, not
#' the human score) and `E[e_j e_k] = 0` for `j != k`,
#'
#'   rho_H = Cov(y_j, H) * Cov(y_k, H) / ( Cov(y_j, y_k) * Var(H) ).
#'
#' If the model is instead mis-specified as `y = b H + e` (the AI reads the
#' human score), the same algebra returns **1 exactly**, regardless of the
#' data. That collapse is a useful self-check but a dangerous default; see
#' `tests/testthat/`.
#'
#' **The estimate is a lower bound, not a point estimate.** Positive
#' correlation between AI errors (`Cov(e_j, e_k) > 0`) inflates the
#' denominator and pushes the ratio down. Positive error correlation is
#' expected here: instruments from the same vendor, and instruments trained
#' on overlapping public data, share errors. A satisfying feature is that
#' this bias runs in the *conservative* direction for the use below, where a
#' smaller `rho_H` makes the threshold stricter.
#'
#' @section What this does not do:
#' It cannot give an upper bound. That would require an instrument with
#' `e = 0` exactly, which cannot be verified from data. So the interval is
#' one-sided by construction, and the function says so instead of pretending
#' otherwise.
#'
#' @examples
#' set.seed(1)
#' T <- rnorm(200)
#' h <- T + rnorm(200, sd = 1.2)
#' y <- cbind(T + rnorm(200), T + rnorm(200), T + rnorm(200))
#' vb_rho_h(y, h)
#'
#' @export
vb_rho_h <- function(y, h, pairs = NULL) {
  y <- as.matrix(y)
  if (!is.numeric(y)) stop("`y` must be numeric", call. = FALSE)
  if (length(h) != nrow(y)) {
    stop("`h` must have one entry per row of `y`", call. = FALSE)
  }
  ok <- stats::complete.cases(y) & is.finite(h)
  y <- y[ok, , drop = FALSE]
  h <- h[ok]
  if (ncol(y) < 3L) {
    stop("need at least 3 AI judges; with 2 the ratio is not identified",
         call. = FALSE)
  }
  n <- nrow(y)
  if (n < 10L) stop("need at least 10 complete items", call. = FALSE)

  vh <- stats::var(h)
  cyh <- apply(y, 2L, function(col) stats::cov(col, h))

  if (is.null(pairs)) {
    cmb <- utils::combn(ncol(y), 2L)
    pairs <- lapply(seq_len(ncol(cmb)), function(k) cmb[, k])
  }

  rows <- lapply(pairs, function(pr) {
    j <- pr[1]; k <- pr[2]
    cyk <- stats::cov(y[, j], y[, k])
    if (!is.finite(cyk) || cyk == 0) return(NULL)
    q <- cyh[j] * cyh[k] / (cyk * vh)
    data.frame(j = colnames(y)[j] %||% j, k = colnames(y)[k] %||% k,
               rho = q, cyj = cyh[j], cyk = cyh[k], cyjk = cyk)
  })
  rows <- do.call(rbind, rows)
  if (is.null(rows) || nrow(rows) == 0L) {
    stop("no usable judge pairs (a covariance was zero)", call. = FALSE)
  }

  rho <- stats::median(rows$rho)
  out <- list(rho = rho, per_pair = rows, n_pairs = nrow(rows),
              n_items = n, spread = stats::quantile(rows$rho, c(0.25, 0.75)),
              direction = "lower bound",
              caveats = c(
                "AI errors are assumed uncorrelated across judges; if they are",
                "positively correlated the estimate is biased low, so treat it",
                "as a lower bound.",
                "A single corpus and a single task; transportability is unknown.",
                "An upper bound would require an instrument with zero error,",
                "which cannot be verified from data."
              ))
  class(out) <- "vb_rho"
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

#' @export
print.vb_rho <- function(x, ...) {
  cat("<vb_rho> single-rating reliability of the human anchor\n")
  cat("  items: ", x$n_items, "   judge pairs: ", x$n_pairs, "\n", sep = "")
  cat("  rho_H (median over pairs): ", sprintf("%.4f", x$rho), "\n", sep = "")
  cat("  interquartile: ", sprintf("%.4f - %.4f", x$spread[1], x$spread[2]),
      "\n", sep = "")
  cat("  This is a LOWER BOUND, not a point estimate.\n")
  invisible(x)
}

#' Threshold curve: verdict as a function of the unknown benchmark
#'
#' The pass/fail boundary for joint distortion depends on `rho_H`, the
#' single-rating reliability of the human anchor. That quantity is bounded
#' but not known (see `vb_rho_h()`). Rather than substitute one borrowed
#' number and emit a verdict, this function returns the verdict **for every
#' plausible value**, so the reader sees how much of the conclusion is
#' carried by the assumption.
#'
#' @param rmse_sd Observed (or anticipated) `RMSE / SD_H` for one instrument.
#' @param rho Numeric vector of candidate `rho_H` values.
#' @param rho_measured Optional value from `vb_rho_h()`. If supplied, the
#'   verdict at that value is reported separately.
#'
#' @return A list of class `vb_curve` with `curve` (a data frame with
#'   `rho`, `threshold`, `margin`, `pass`), `binding_rho` (the `rho` above
#'   which the instrument passes), and `verdict`.
#'
#' @details
#' The threshold is `sqrt(2 * (1 - rho_H))`. It rises as `rho_H` falls: a
#' noisier human anchor is easier to match. So an instrument's verdict is
#' **not a property of the instrument alone** -- it is a joint property of
#' the instrument and the anchor it is compared against. This is why a
#' certificate that prints only "pass" is not interpretable.
#'
#' The `binding_rho` value is the honest summary: it says "this instrument
#' would pass only if the human anchor were noisier than X". If
#' `binding_rho` exceeds every defensible `rho_H`, no borrowed number can
#' rescue the instrument, and the verdict is robust. If `binding_rho` sits
#' inside the plausible range, the verdict is assumption-driven and must be
#' reported as such.
#'
#' @examples
#' # best instrument in the reference panel, against a range of anchors
#' vb_threshold_curve(rmse_sd = 0.9317, rho = c(0.30, 0.45, 0.62, 0.77))
#'
#' @export
vb_threshold_curve <- function(rmse_sd, rho = seq(0.2, 0.9, by = 0.05),
                               rho_measured = NULL) {
  if (length(rmse_sd) != 1L || !is.finite(rmse_sd) || rmse_sd < 0) {
    stop("`rmse_sd` must be a single non-negative number", call. = FALSE)
  }
  if (any(rho <= 0 | rho >= 1)) {
    stop("`rho` must lie strictly between 0 and 1", call. = FALSE)
  }

  thr <- sqrt(2 * (1 - rho))
  df <- data.frame(rho = rho, threshold = thr, margin = rmse_sd - thr,
                   pass = rmse_sd <= thr)

  binding <- if (any(df$pass)) {
    max(df$rho[df$pass])
  } else {
    NA_real_
  }
  # analytic binding value: rmse_sd^2 = 2(1-rho) -> rho = 1 - rmse_sd^2/2
  binding_exact <- 1 - rmse_sd^2 / 2

  verdict <- if (all(df$pass)) {
    "passes at every candidate anchor"
  } else if (!any(df$pass)) {
    "fails at every candidate anchor"
  } else {
    "verdict depends on the anchor"
  }

  out <- list(rmse_sd = rmse_sd, curve = df, binding_rho = binding,
              binding_rho_exact = binding_exact, verdict = verdict,
              rho_measured = rho_measured)
  if (!is.null(rho_measured)) {
    out$threshold_at_measured <- sqrt(2 * (1 - rho_measured))
    out$pass_at_measured <- rmse_sd <= out$threshold_at_measured
  }
  class(out) <- "vb_curve"
  out
}

#' @export
print.vb_curve <- function(x, ...) {
  cat("<vb_curve> verdict as a function of the human anchor\n")
  cat("  RMSE/SD_H = ", sprintf("%.4f", x$rmse_sd), "\n", sep = "")
  cat("  ", sprintf("%-6s %10s %10s %6s", "rho", "threshold", "margin", "pass"),
      "\n", sep = "")
  for (i in seq_len(nrow(x$curve))) {
    r <- x$curve[i, ]
    cat("  ", sprintf("%-6.3f %10.4f %+10.4f %6s", r$rho, r$threshold,
                      r$margin, if (r$pass) "yes" else "no"), "\n", sep = "")
  }
  cat("  verdict: ", x$verdict, "\n", sep = "")
  if (is.finite(x$binding_rho_exact)) {
    cat("  passes only if rho_H >= ", sprintf("%.4f", x$binding_rho_exact),
        "\n", sep = "")
  }
  if (!is.null(x$rho_measured)) {
    cat("  at the measured anchor rho_H = ", sprintf("%.4f", x$rho_measured),
        ": ", if (x$pass_at_measured) "pass" else "fail", "\n", sep = "")
  }
  invisible(x)
}
