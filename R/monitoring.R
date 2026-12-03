#' Minimum detectable drift, and the extreme-value factor
#'
#' The standard error of a daily drift increment, on the pooled-SD scale, is
#' `SE = sw / sqrt(ib * R) / pooled_sd`. The single-point minimum detectable
#' effect is `MDE = 3 * SE`. But a panel of `T` time points inspects the
#' **largest** of `T - 1` increments, so the honest bound is
#' `MDE * E[max|Z|]`.
#'
#' @param sw Single-version noise SD in score units (or on any scale, as long
#'   as `pooled_sd` is on the same scale).
#' @param ib Number of independent probes scored each time point.
#' @param R Repeats per time point.
#' @param pooled_sd Pooled SD used to put the answer on a standardised scale.
#'   Default 1 (return on the raw score scale).
#' @param n_increments Number of increments inspected, usually `T - 1`.
#' @param k_mde Multiplier turning SE into an MDE (default 3).
#' @param n_sim Monte Carlo sample size for the extreme-value factor.
#' @param seed Integer seed for that Monte Carlo. Never `hash()`: results must
#'   be reproducible across R sessions.
#'
#' @return A list of class `vb_mde` with `se`, `mde_single`, `ez_factor`,
#'   `mde_extreme`, and `method`.
#'
#' @details
#' The extreme-value factor `E[max|Z|]` is computed by Monte Carlo
#' (`n_sim` draws) and cached, not by the asymptotic `sqrt(2 log n)`.
#' The asymptotic form is **biased downward** for two-sided maxima: at
#' `n = 29` it returns 2.595 for `E[max Z]` (one-sided), while the
#' two-sided expectation is 2.310. Mixing the two understates the bound by
#' about 11 percent, which is exactly the direction that makes a monitoring
#' programme look better than it is.
#'
#' `MDE` is a **design property**, not a measurement. It says "I can not see
#' drift smaller than this". It does not say "the drift is this large".
#' Reporting it as an observed drift magnitude is the single most common
#' misuse of this quantity.
#'
#' @examples
#' vb_mde(sw = 0.3994, ib = 40, R = 2, pooled_sd = 2.9009, n_increments = 29)
#'
#' @export
vb_mde <- function(sw, ib, R = 1, pooled_sd = 1, n_increments = 29,
                   k_mde = 3, n_sim = 200000L, seed = 20261205L) {
  if (ib <= 0 || R <= 0) stop("ib and R must be positive", call. = FALSE)
  if (sw < 0) stop("sw must be non-negative", call. = FALSE)
  if (pooled_sd <= 0) stop("pooled_sd must be positive", call. = FALSE)
  if (n_increments < 2) stop("need at least 2 increments", call. = FALSE)

  se <- sw / sqrt(ib * R) / pooled_sd
  mde_single <- k_mde * se
  ez <- vb_ez_factor(n_increments, n_sim = n_sim, seed = seed)

  out <- list(se = se, mde_single = mde_single,
              ez_factor = ez, mde_extreme = mde_single * ez,
              n_increments = n_increments, method = "monte-carlo")
  class(out) <- "vb_mde"
  out
}

#' Extreme-value factor E[max |Z|] for n standard normal draws
#'
#' @param n Number of draws.
#' @param n_sim Monte Carlo sample size.
#' @param seed Integer seed (never `hash()`; results must be reproducible
#'   across R sessions).
#'
#' @return Numeric scalar.
#' @keywords internal
#' @export
vb_ez_factor <- function(n, n_sim = 200000L, seed = 20261205L) {
  key <- paste(n, n_sim, seed)
  if (exists(key, envir = .vb_cache, inherits = FALSE)) {
    return(get(key, envir = .vb_cache))
  }
  old <- if (exists(".Random.seed", envir = globalenv())) {
    get(".Random.seed", envir = globalenv())
  } else NULL
  set.seed(seed)
  m <- matrix(stats::rnorm(n_sim * n), nrow = n_sim, ncol = n)
  val <- mean(apply(abs(m), 1L, max))
  if (!is.null(old)) assign(".Random.seed", old, envir = globalenv())
  assign(key, val, envir = .vb_cache)
  val
}

.vb_cache <- new.env(parent = emptyenv())

#' @export
print.vb_mde <- function(x, ...) {
  cat("<vb_mde> minimum detectable drift\n")
  cat("  SE (per increment): ", format(x$se, digits = 4), "\n", sep = "")
  cat("  MDE, single point : ", format(x$mde_single, digits = 4), "\n", sep = "")
  cat("  E[max|Z|] over ", x$n_increments, " increments: ",
      sprintf("%.4f", x$ez_factor), "  (monte carlo)\n", sep = "")
  cat("  MDE, panel extreme: ", format(x$mde_extreme, digits = 4), "\n", sep = "")
  cat("  This is an upper bound on what monitoring can MISS.\n")
  cat("  It is NOT an estimate of how much the instrument drifted.\n")
  invisible(x)
}

#' Number of time points needed to bound the drift to a tolerance
#'
#' Inverts the random-walk bound `SD(L) = c * sigma_d / sqrt(T) < delta`,
#' giving `T* = (c * sigma_d / delta)^2` with `c = 1.0955`.
#'
#' @param sigma_d SD of the day-to-day drift increments.
#' @param delta Tolerance on the linear-trend functional.
#' @param c Random-walk constant, default 1.0955.
#'
#' @return A list of class `vb_tstar` with `t_star` (ceiling, at least 2) and
#'   `t_star_raw`.
#'
#' @details
#' **Scope condition, and it is severe.** The `1/sqrt(T)` rate holds only
#' for a random walk. For a linear ramp the bound is `max|delta|` and raising
#' `T` does nothing at all; for a single jump the rate is `1/T` (slower); for
#' a symmetric double jump the functional is exactly zero and no time points
#' are needed. Since the drift shape is usually unknown in advance, `T*`
#' must be reported together with the shape it assumes. A number without a
#' shape is not usable.
#'
#' @examples
#' # four time points suffice for a loose tolerance; a tolerance six times
#' # tighter needs 137, because T* scales as 1/delta^2
#' vb_tstar(sigma_d = 0.0473, delta = 0.0288)$t_star
#' vb_tstar(sigma_d = 0.0473, delta = 0.00443)$t_star
#'
#' @export
vb_tstar <- function(sigma_d, delta, c = 1.0955) {
  if (delta <= 0) stop("delta must be positive", call. = FALSE)
  if (sigma_d < 0) stop("sigma_d must be non-negative", call. = FALSE)
  raw <- (c * sigma_d / delta)^2
  out <- list(t_star = max(2L, as.integer(ceiling(raw))), t_star_raw = raw,
              c = c, sigma_d = sigma_d, delta = delta,
              shape = "random-walk")
  class(out) <- "vb_tstar"
  out
}

#' @export
print.vb_tstar <- function(x, ...) {
  cat("<vb_tstar> time points needed\n")
  cat("  sigma_d = ", format(x$sigma_d, digits = 4),
      "  delta = ", format(x$delta, digits = 4), "\n", sep = "")
  cat("  T* = ", x$t_star, "  (raw ", format(x$t_star_raw, digits = 6), ")\n",
      sep = "")
  cat("  SHAPE ASSUMED: random walk. For a linear ramp this bound is\n")
  cat("  independent of T and adding time points does not help.\n")
  invisible(x)
}

#' Maximum window width between the two version scorings of one item
#'
#' If an item is scored by version A and version B at times separated by
#' `Delta`, the drift accrued inside the window leaks into the estimate at
#' rate `rho * Delta`. Requiring that leak to stay below `delta` gives
#' `Delta_max = delta / rho`.
#'
#' @param rho Drift rate per unit time (score units per unit time).
#' @param delta Tolerated leak (same units as `rho * time`).
#' @param unit Conversion factor from the time unit of `rho` to the reported
#'   unit, e.g. 1440 to convert days to minutes.
#'
#' @return A list of class `vb_delta` with `delta_max`.
#'
#' @details
#' Two different `Delta` quantities circulate in this literature and are not
#' interchangeable: the gap **between time points** (the floor moving on its
#' own) and the gap **between the two scorings of one item** (you did not
#' score them simultaneously). This function is the second one. Conflating
#' them is a recorded error in this project.
#'
#' The returned window is usually far wider than what interleaved scoring
#' actually achieves, which is the useful conclusion: window width is almost
#' never the binding constraint, so effort spent tightening it is wasted.
#'
#' @examples
#' # rho in score units per day; report in minutes
#' vb_delta_max(rho = 0.0862, delta = 0.00443, unit = 1440)
#'
#' @export
vb_delta_max <- function(rho, delta, unit = 1440) {
  if (rho <= 0) stop("rho must be positive", call. = FALSE)
  if (delta <= 0) stop("delta must be positive", call. = FALSE)
  out <- list(delta_max = delta / rho * unit, rho = rho, delta = delta,
              unit = unit)
  class(out) <- "vb_delta"
  out
}

#' @export
print.vb_delta <- function(x, ...) {
  cat("<vb_delta> maximum scoring window\n")
  cat("  Delta_max = ", sprintf("%.1f", x$delta_max), " (unit multiplier ",
      x$unit, ")\n", sep = "")
  cat("  This is the gap BETWEEN the two version scorings of one item.\n")
  cat("  It is not the gap between time points.\n")
  invisible(x)
}
