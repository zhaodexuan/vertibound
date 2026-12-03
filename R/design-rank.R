#' Design rank: does this panel identify the drift series?
#'
#' Builds the design matrix `[item dummies | time dummies]` and reports its
#' rank. The number of estimable time contrasts is `rank - J`, where `J` is
#' the number of distinct items. If every item is scored at exactly one time
#' point, `rank == J` and there are **zero** estimable time contrasts: a
#' purely interleaved panel has no longitudinal identifying power at all,
#' however many items it contains.
#'
#' @param item Integer or character vector, one entry per observation.
#' @param time Integer or character vector, same length as `item`.
#'
#' @return A list of class `vb_rank` with elements `n_obs`, `n_items`,
#'   `n_times`, `rank`, `contrasts`, `identified`.
#'
#' @details
#' The result is exact linear algebra, not an estimate: no distributional
#' assumption is involved, so the "zero contrasts" verdict is a proof, not a
#' test. This is the only place in the package where a hard threshold is
#' justified without qualification.
#'
#' @examples
#' # every item scored once -> nothing identifiable
#' vb_design_rank(item = 1:40, time = (0:39) %% 30)
#'
#' # the same items scored at every time point -> 29 contrasts
#' vb_design_rank(item = rep(1:40, 30), time = rep(0:29, each = 40))
#'
#' @export
vb_design_rank <- function(item, time) {
  if (length(item) != length(time)) {
    stop("`item` and `time` must have the same length", call. = FALSE)
  }
  if (length(item) == 0L) stop("no observations supplied", call. = FALSE)

  item <- as.character(item)
  time <- as.character(time)
  times <- sort(unique(time))
  items <- unique(item)

  Xa <- stats::model.matrix(~ factor(item, levels = items) - 1)
  Xt <- matrix(0, nrow = length(time), ncol = length(times))
  for (k in seq_along(times)) Xt[, k] <- as.integer(time == times[k])

  r <- qr(cbind(Xa, Xt))$rank
  J <- length(items)
  out <- list(n_obs = length(item), n_items = J, n_times = length(times),
              rank = r, contrasts = r - J)
  out$identified <- out$contrasts > 0L
  class(out) <- "vb_rank"
  out
}

#' @export
print.vb_rank <- function(x, ...) {
  cat("<vb_rank> design matrix rank\n")
  cat("  observations : ", x$n_obs, "\n", sep = "")
  cat("  items x times: ", x$n_items, " x ", x$n_times, "\n", sep = "")
  cat("  rank         : ", x$rank, "   (items = ", x$n_items, ")\n",
      sep = "")
  cat("  time contrasts estimable: ", x$contrasts, "\n", sep = "")
  if (!x$identified) {
    cat("  VERDICT: NOT IDENTIFIED -- this panel cannot recover drift.\n")
    cat("           Repeats per item are a necessary condition; interleaving\n")
    cat("           does not substitute for them.\n")
  } else {
    cat("  VERDICT: identified, ", x$contrasts,
        " independent time contrasts available.\n", sep = "")
  }
  invisible(x)
}
