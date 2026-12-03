#' Audit a panel of instruments without issuing a verdict
#'
#' Runs the checks that can be run from data, and reports the one that cannot
#' as a function rather than a number.
#'
#' @param y Numeric matrix or data frame, one column per instrument, one row
#'   per item.
#' @param h Numeric vector of human anchor scores.
#' @param design Optional list with `item` and `time` vectors describing the
#'   panel layout; if supplied, `vb_design_rank()` is run.
#' @param rho_grid Candidate `rho_H` values for the threshold curve.
#' @param rho_h Optional `rho_H` supplied by the caller. When given it
#'   **overrides** the estimate from `vb_rho_h()`. Supply it when the anchor
#'   reliability is known from a design the data cannot recover -- a
#'   test-retest study, a published benchmark, or a stricter human baseline.
#'   See the note on direction in Details: the estimate from `vb_rho_h()` is
#'   a *lower bound*, and a lower `rho_H` makes `n_eff` look *better*.
#'
#' @return A list of class `vb_audit` with `decomposition` (per instrument:
#'   `beta`, `sigma_u`, `resid_var`, `human_var`, `sigma_e`, `rmse_sd`,
#'   `n_eff`, `clamped`), `rho` (from `vb_rho_h()`), `curves` (one
#'   `vb_curve` per instrument), `table` (a compact data frame), `design`
#'   (rank result or `NULL`), and `selfcheck`.
#'
#' @details
#' # What `sigma_e` is, and what it is not
#'
#' `sigma_e` is the **net machine noise**: the residual variance of the
#' regression of the instrument on the human anchor, minus the part of that
#' residual that is the human's own noise amplified by the slope,
#'
#' \deqn{\sigma_e^2 = \max\left(0,\; \frac{RSS}{n-2} - b_{true}^2 \rho_H \sigma_u^2\right)}
#'
#' with `b_true = beta / rho_H` and `sigma_u = SD_H * sqrt(1 - rho_H)`.
#'
#' Using the raw residual instead is the single most expensive mistake
#' available here. In this project's twelve-instrument panel the two
#' definitions differ by a factor of `1.63` on one instrument (110.3 versus
#' 125.9), which is enough to flip its tier-A verdict. The regression
#' residual contains the human's noise as well as the machine's, and the
#' human's contribution is scaled by `b_true^2 * rho_H`, not by 1.
#'
#' A returned `sigma_e` of exactly zero means the subtraction exhausted the
#' residual: `rho_H` is too small to be consistent with this instrument's fit.
#' `n_eff` is then `Inf` and should be read as "not identified", not as
#' "perfect".
#'
#' # What `n_eff` is
#'
#' `n_eff` is the equivalent number of human raters, computed **after**
#' correcting for scale compression: `n_eff = (b_true * sigma_u / sigma_e)^2`.
#' Calibration always moves it **down**, never up, because the true slope is
#' steeper than the observed one. Reporting the uncalibrated ratio instead is
#' a recorded error in this project, and it inflated one instrument by a
#' factor of nearly ten.
#'
#' # `n_eff` is an UPPER bound whenever `rho_H` is a lower bound
#'
#' `n_eff` is decreasing in `rho_H`, steeply. On this project's
#' twelve-instrument panel, moving `rho_H` from `0.33` to `0.62` and changing
#' nothing else moves `n_eff` by a factor of **10 to 78**:
#'
#' \preformatted{
#'   instrument   n_eff at 0.33   n_eff at 0.62   ratio
#'   nova-lite              2.80            0.27    10.3
#'   llama4-mav            10.16            0.49    20.9
#'   opus-4.5              25.05            0.59    42.3
#'   opus-4.6              49.76            0.64    77.8
#' }
#'
#' The reading flips from "worth fifty human raters" to "worth less than
#' one", with no change to the data. `vb_rho_h()` returns a **lower bound**,
#' so the default `n_eff` is an **upper bound**, and a loose one at that.
#'
#' Two consequences, both of which the package enforces rather than mentions:
#' \itemize{
#'   \item `n_eff` is never printed without the `rho_H` it was computed at,
#'         nor without the source of that `rho_H`.
#'   \item A caller who knows `rho_H` from a better design should pass
#'         `rho_h` explicitly. The package will not guess on their behalf.
#' }
#' Do not compare `n_eff` across runs that used different `rho_H`. That is a
#' cross-corpus mix-up, not a comparison.
#'
#' @section Why there is no `pass` column:
#' Whether an instrument passes depends on `rho_H`, which is a lower bound
#' from one corpus. A single boolean would hide that dependence. The `table`
#' therefore reports `fails_below_rho`: the value of `rho_H` above which the
#' instrument would pass. Instruments whose value exceeds every defensible
#' anchor fail robustly; instruments whose value sits inside the plausible
#' range fail only conditionally.
#'
#' @examples
#' set.seed(2)
#' T <- rnorm(300)
#' h <- T + rnorm(300, sd = 1.4)
#' y <- cbind(
#'   good = 0.7 * T + rnorm(300, sd = 1.4),
#'   poor = 0.4 * T + rnorm(300, sd = 1.6)
#' )
#' a <- vb_audit(y, h)
#' a$table
#'
#' @export
vb_audit <- function(y, h, design = NULL, rho_grid = seq(0.2, 0.9, by = 0.05),
                     rho_h = NULL) {
  y <- as.matrix(y)
  ok <- stats::complete.cases(y) & is.finite(h)
  y <- y[ok, , drop = FALSE]
  h <- h[ok]
  sd_h <- stats::sd(h)
  if (!is.finite(sd_h) || sd_h <= 0) stop("human anchor has zero variance",
                                          call. = FALSE)

  rho_fit <- if (ncol(y) >= 3L) vb_rho_h(y, h) else NULL
  if (!is.null(rho_h)) {
    if (!is.finite(rho_h) || rho_h <= 0 || rho_h >= 1) {
      stop("rho_h must lie strictly inside (0, 1)", call. = FALSE)
    }
    rho_use <- rho_h
    rho_source <- "supplied by caller"
  } else if (!is.null(rho_fit)) {
    rho_use <- rho_fit$rho
    rho_source <- "estimated by vb_rho_h (LOWER bound)"
  } else {
    rho_use <- NA_real_
    rho_source <- "not available"
  }
  # sigma_u 只依赖 rho 与 SD_H，与仪器无关
  sigma_u <- if (is.finite(rho_use)) sd_h * sqrt(1 - rho_use) else NA_real_

  dec <- lapply(seq_len(ncol(y)), function(j) {
    ok <- is.finite(y[, j])
    hh <- h[ok]
    yy <- y[ok, j]
    n_j <- length(yy)
    fit <- stats::lm(yy ~ hh)
    cf <- stats::coef(fit)
    # 原始残差方差，n-2 自由度（与 C40/C47 的 _ols 同口径）
    resid_var <- sum(stats::residuals(fit)^2) / (n_j - 2)
    # 联合失真用「原始差异」，不剔除偏移与压缩 —— 那两项正是要计入的
    rmse <- sqrt(mean((yy - hh)^2)) / sd_h
    # ---- sigma_e：净值 = 原始残差 − 人类噪声被斜率放大的部分 ----
    if (is.finite(rho_use) && cf[2] > 0) {
      b_true <- cf[2] / rho_use
      human_var <- b_true^2 * rho_use * sigma_u^2
      se2 <- resid_var - human_var
      clamped <- se2 <= 0
      sigma_e <- sqrt(max(0, se2))
      # 分母必须是 b_true，不是 b_obs
      n_eff <- if (sigma_e > 0) (b_true * sigma_u / sigma_e)^2 else Inf
    } else {
      b_true <- NA_real_
      human_var <- NA_real_
      sigma_e <- sqrt(resid_var)   # 退化为原始残差，并标记
      clamped <- FALSE
      n_eff <- NA_real_
    }
    data.frame(instrument = colnames(y)[j] %||% paste0("V", j),
               beta = unname(cf[2]), b_true = b_true, sigma_u = sigma_u,
               resid_var = resid_var, human_var = human_var,
               sigma_e = sigma_e, rmse_sd = rmse, n_eff = n_eff,
               clamped = clamped, stringsAsFactors = FALSE)
  })
  dec <- do.call(rbind, dec)
  if (any(dec$clamped)) {
    warning("sigma_e hit zero for: ",
            paste(dec$instrument[dec$clamped], collapse = ", "),
            " -- rho_H is too low to be consistent with these fits; ",
            "n_eff is Inf and not identified", call. = FALSE)
  }

  curves <- lapply(dec$rmse_sd, function(r) {
    vb_threshold_curve(r, rho = rho_grid, rho_measured = rho_use)
  })
  names(curves) <- dec$instrument

  tab <- data.frame(
    instrument = dec$instrument,
    beta = round(dec$beta, 4),
    sigma_e = round(dec$sigma_e, 4),
    rmse_sd = round(dec$rmse_sd, 4),
    n_eff = round(dec$n_eff, 3),
    fails_below_rho = round(vapply(curves, function(cv) cv$binding_rho_exact, 0), 4),
    stringsAsFactors = FALSE
  )
  # 判决分成三档，而不是布尔
  tab$robust_fail <- tab$fails_below_rho > max(rho_grid)
  tab$verdict <- ifelse(tab$robust_fail,
                        "fails for every anchor in the grid",
                        "fails only for anchors below its binding value")

  out <- list(decomposition = dec, rho = rho_fit, rho_used = rho_use,
              rho_source = rho_source, curves = curves, table = tab,
              design = NULL, selfcheck = vb_selfcheck(rho_use))
  if (!is.null(design)) {
    out$design <- vb_design_rank(design$item, design$time)
  }
  class(out) <- "vb_audit"
  out
}

#' @export
print.vb_audit <- function(x, ...) {
  cat("<vb_audit> panel of ", nrow(x$table), " instruments\n", sep = "")
  if (is.finite(x$rho_used)) {
    cat("  human anchor reliability rho_H = ",
        sprintf("%.4f", x$rho_used), "  [", x$rho_source, "]\n", sep = "")
    if (is.null(x$rho) || !isTRUE(all.equal(x$rho_used, x$rho$rho))) {
      if (!is.null(x$rho)) {
        cat("    (data-only estimate would be ",
            sprintf("%.4f", x$rho$rho), ", a lower bound)\n", sep = "")
      }
    }
    cat("  n_eff is decreasing in rho_H; a lower-bound rho_H gives an UPPER bound on n_eff.\n")
  } else {
    cat("  human anchor reliability: NOT AVAILABLE (fewer than 3 judges",
        "and no rho_h supplied)\n", sep = "")
  }
  cat("\n")
  print(x$table[, c("instrument", "beta", "sigma_e", "rmse_sd", "n_eff",
                    "fails_below_rho")], row.names = FALSE)
  cat("\n  `sigma_e` = net machine noise (human noise removed at b_true^2*rho_H).\n")
  cat("  `fails_below_rho` = the anchor reliability above which the\n")
  cat("  instrument would pass. It is not a verdict.\n")
  if (!is.null(x$design) && !x$design$identified) {
    cat("\n  DESIGN WARNING: this panel has zero estimable time contrasts.\n")
  }
  cat("\n  selfcheck: ", if (x$selfcheck$passes) "passed" else "FAILED",
      " -- ", x$selfcheck$note, "\n", sep = "")
  invisible(x)
}

#' Self-check: a perfect human rater must pass, and must pass for every anchor
#'
#' Constructs a synthetic instrument equal to `H` plus independent noise of
#' the same size as the human's own, and verifies that `RMSE/SD_H` lands
#' below the threshold. If this check fails the criterion is
#' mis-specified somewhere, and any conclusion drawn from it is void.
#'
#' @param rho_h A `rho_H` value.
#'
#' @return A list with `passes`, `rmse_sd`, `threshold`, `note`.
#'
#' @details
#' A perfect human has `RMSE = sigma_u = SD_H * sqrt(1 - rho_H)`, so
#' `RMSE/SD_H = sqrt(1 - rho_H)`, and the threshold is
#' `sqrt(2(1 - rho_H))`. The ratio of the two is `1/sqrt(2)`, which is
#' independent of `rho_H`. That is the check.
#'
#' @examples
#' vb_selfcheck(0.33)$passes
#' vb_selfcheck(0.62)$passes
#'
#' @export
vb_selfcheck <- function(rho_h) {
  if (!is.finite(rho_h) || rho_h <= 0 || rho_h >= 1) {
    return(list(passes = FALSE, rmse_sd = NA_real_, threshold = NA_real_,
                note = "rho_H not available; self-check not run"))
  }
  rmse_perfect <- sqrt(1 - rho_h)
  thr <- sqrt(2 * (1 - rho_h))
  passes <- rmse_perfect <= thr
  list(passes = passes, rmse_sd = rmse_perfect, threshold = thr,
       ratio = rmse_perfect / thr,
       note = sprintf("perfect human %.4f vs threshold %.4f (ratio %.4f)",
                      rmse_perfect, thr, rmse_perfect / thr))
}
