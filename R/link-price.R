#' Linking price: variance cost of bridging two versions on few items
#'
#' With `ib` distinct bridge items drawn without replacement from a pool of
#' `K` items, and `R` independent repeats per time point, the variance of the
#' per-time mean difference between two instrument versions is
#'
#'   Var = (1/ib - 1/K) * S2 + tau2 / (2 * ib * R)
#'
#' The first term is finite-population sampling of item-specific drift. It
#' does **not** fall with `R`: repeating the same few items measures those
#' few items better, not the pool. Only raising `ib` shrinks it.
#'
#' @param ib Number of distinct bridge items (positive integer, `<= K`).
#' @param K Size of the item pool (positive integer).
#' @param S2 Between-item variance of the true drift, in score units squared.
#' @param sw Single-version noise standard deviation, in score units.
#' @param R Independent repeats per time point (default 1).
#' @param noise Which noise convention the second term uses. See Details.
#'
#' @return A list of class `vb_price` with `var`, `sd`, `term_sampling`,
#'   `term_noise`, `share_sampling`, and `var_at_full` (the variance when
#'   every item is bridged, i.e. the irreducible part).
#'
#' @details
#' `noise = "independent"` (default) sets `tau2 = 2 * sw^2`, the variance of
#' the difference of two independently noisy version scores. This is what
#' happens physically when each version is run separately.
#'
#' `noise = "shared"` sets `tau2 = sw^2`, as if both versions shared one
#' noise draw. This is the convention behind the earlier published price
#' table in this project, and it makes the price look **larger** than it is:
#' at `ib = 5, K = 40` the two conventions give 31.2x and 19.6x respectively.
#' They are not interchangeable, and a comparison across papers that silently
#' mixes them is a factor-of-two error. The argument exists so the choice has
#' to be written down.
#'
#' @examples
#' # 5 bridge items out of 40, published (shared-noise) convention
#' vb_link_price(ib = 5, K = 40, S2 = 0.9896, sw = 0.7735, noise = "shared")
#'
#' # the same, independent-noise convention
#' vb_link_price(ib = 5, K = 40, S2 = 0.9896, sw = 0.7735)
#'
#' @export
vb_link_price <- function(ib, K, S2, sw, R = 1,
                          noise = c("independent", "shared")) {
  noise <- match.arg(noise)
  if (ib <= 0 || K <= 0 || R <= 0) stop("ib, K, R must be positive", call. = FALSE)
  if (ib > K) stop("ib cannot exceed K", call. = FALSE)
  if (S2 < 0 || sw < 0) stop("S2 and sw must be non-negative", call. = FALSE)

  tau2 <- if (noise == "independent") 2 * sw^2 else sw^2

  term_sampling <- (1 / ib - 1 / K) * S2
  term_noise <- tau2 / (2 * ib * R)
  v <- term_sampling + term_noise

  out <- list(ib = ib, K = K, R = R, S2 = S2, sw = sw, noise = noise,
              var = v, sd = sqrt(v),
              term_sampling = term_sampling,
              term_noise = term_noise,
              share_sampling = if (v > 0) term_sampling / v else NA_real_,
              var_at_full = tau2 / (2 * K * R))
  out$multiplier <- if (out$var_at_full > 0) v / out$var_at_full else NA_real_
  class(out) <- "vb_price"
  out
}

#' @export
print.vb_price <- function(x, ...) {
  cat("<vb_price> bridging price\n")
  cat("  bridge items   : ", x$ib, " of ", x$K,
      "   repeats R = ", x$R, "\n", sep = "")
  cat("  noise convention: ", x$noise, "\n", sep = "")
  cat("  Var(mean diff) : ", format(x$var, digits = 6), "\n", sep = "")
  cat("    sampling term: ", format(x$term_sampling, digits = 6),
      "  (", sprintf("%.1f%%", 100 * x$share_sampling), " of total)\n",
      sep = "")
  cat("    noise term   : ", format(x$term_noise, digits = 6), "\n", sep = "")
  cat("  vs full bridge : ", sprintf("%.1fx", x$multiplier), "\n", sep = "")
  cat("  NOTE: the sampling term does not fall with R. Only ib shrinks it.\n")
  invisible(x)
}
