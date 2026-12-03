# Reproduce manuscript numbers with the GitHub-installed `vertibound`.
# Round 2: every assertion now (a) reads the real JSON field names, (b) computes
# the comparison from the package rather than from a recalled constant, and
# (c) ABORTS LOUDLY if an input is NULL instead of passing silently.

# The library path must be ASCII and must actually contain the package; on
# this project it is C:/Users/zhaod/Rlib (the README explains why a
# non-ASCII home directory breaks R's file handling).
if (nzchar(Sys.getenv("VB_LIB"))) .libPaths(c(Sys.getenv("VB_LIB"), .libPaths()))
suppressPackageStartupMessages(library(vertibound))
suppressPackageStartupMessages(library(jsonlite))

# Paths come from the environment so this script is not tied to one machine.
#   VB_RESULTS : directory holding the archived JSON files
#                (e63_c40_threshold_operability.json,
#                 e75_c51_gauge_sigma_c.json)
if (!nzchar(Sys.getenv("VB_RESULTS"))) {
  stop("set VB_RESULTS to the directory containing the archived result JSONs",
       call. = FALSE)
}
setwd(Sys.getenv("VB_RESULTS"))

OK <- 0L; FAIL <- 0L; BAD <- 0L
need <- function(x, what) {
  if (is.null(x) || length(x) == 0L || (length(x) == 1L && is.na(x))) {
    BAD <<- BAD + 1L
    cat(sprintf("*** INPUT NULL: %s ***\n", what)); stop("null input: ", what)
  }
  invisible(x)
}
chk <- function(id, label, got, want, tol) {
  got <- need(got, label); want <- need(want, label)
  good <- isTRUE(abs(got - want) <= tol)
  if (good) OK <<- OK + 1L else FAIL <<- FAIL + 1L
  cat(sprintf("%-8s %-56s got=%-13.7f want=%-13.7f %s\n",
              id, label, got, want, if (good) "PASS" else "*** FAIL ***"))
}

cat("\n========== 1. Design rank (Theorem 7) ==========\n")
r1 <- vb_design_rank(item = 1:40, time = (0:39) %% 30)
r2 <- vb_design_rank(item = rep(1:40, 30), time = rep(0:29, each = 40))
chk("R1.1", "interleaved: rank == J", r1$rank, r1$n_items, 0)
chk("R1.2", "interleaved: time contrasts == 0", r1$contrasts, 0, 0)
chk("R1.4", "full grid 40x30: rank", r2$rank, 69, 0)
chk("R1.5", "full grid: contrasts == T-1", r2$contrasts, r2$n_times - 1, 0)

cat("\n========== 2. Linking price (Theorem 6) ==========\n")
S2 <- 0.9896; sw <- 0.7735
p_ind <- vb_link_price(5, 40, S2, sw, noise = "independent")
p_sha <- vb_link_price(5, 40, S2, sw, noise = "shared")
chk("R2.1", "shared: noise term is exactly half", p_sha$term_noise * 2,
    p_ind$term_noise, 1e-12)
chk("R2.2", "sampling term identical across conventions",
    p_sha$term_sampling, p_ind$term_sampling, 1e-12)
chk("R2.3", "variance difference is exactly the noise term",
    p_ind$var - p_sha$var, p_sha$term_noise, 1e-12)
chk("R2.4", "independent price > shared price (independent is worse)",
    as.numeric(p_ind$var > p_sha$var), 1, 0)
chk("R2.5", "multiplier at ib=5, shared", p_sha$multiplier, 31.16, 5e-3)
chk("R2.6", "multiplier at ib=5, independent",
    p_ind$var / p_ind$var_at_full, 19.58, 0.02)
a <- vb_link_price(10, 40, 1, 1, R = 1); b <- vb_link_price(10, 40, 1, 1, R = 100)
chk("R2.7", "first term invariant to R", a$term_sampling, b$term_sampling, 1e-15)
chk("R2.8", "second term falls with R", as.numeric(b$term_noise < a$term_noise),
    1, 0)

cat("\n========== 3. Minimum detectable effect (Theorem 8) ==========\n")
# vb_ez_factor allocates an n_sim x n double matrix (200000 x 29 = 44 MB) in
# one go. After the earlier sections hold their objects, that single
# allocation can fail on Windows. Reclaim first; the package caches the
# result, so the cost is paid once.
invisible(gc())
m <- vb_mde(sw = 0.39942624, ib = 40, R = 2, pooled_sd = 2.90097479,
            n_increments = 29)
chk("R3.1", "SE == sw/sqrt(ib*R)/pooled_sd",
    m$se, 0.39942624 / sqrt(40 * 2) / 2.90097479, 1e-15)
chk("R3.2", "MDE single == 3*SE (manuscript's k=3)",
    m$mde_single, 3 * m$se, 1e-15)
chk("R3.3", "E[max|Z|] at n=29 is the MC 2.3098, not 2.595",
    m$ez_factor, 2.3098, 5e-3)
chk("R3.4", "asymptotic sqrt(2 log 29) exceeds the two-sided MC",
    as.numeric(sqrt(2 * log(29)) > m$ez_factor), 1, 0)
chk("R3.5", "MDE extreme == MDE single * EZ", m$mde_extreme,
    m$mde_single * m$ez_factor, 1e-15)

cat("\n========== 4. T* and window cap (P2, P3) ==========\n")
t1 <- vb_tstar(0.0473, 0.0288); t2 <- vb_tstar(0.0473, 0.00443)
chk("R4.1", "T* at delta=0.0288", t1$t_star, 4, 0)
chk("R4.2", "T* at delta=0.00443", t2$t_star, 137, 0)
chk("R4.3", "T* raw scales as 1/delta^2", as.numeric(abs(t2$t_star_raw /
      t1$t_star_raw - (0.0288 / 0.00443)^2) < 1e-9), 1, 0)
d1 <- vb_delta_max(0.0862, 0.00443, unit = 1440)
chk("R4.4", "Delta_max in minutes", d1$delta_max, 0.00443 / 0.0862 * 1440, 1e-9)
chk("R4.5", "Delta_max is linear in delta",
    vb_delta_max(0.0862, 0.00886, 1440)$delta_max, 2 * d1$delta_max, 1e-9)

cat("\n========== 5. rho_H identification (Theorem 13) ==========\n")
set.seed(7)
n <- 200; TT <- rnorm(n)
yy <- cbind(TT + rnorm(n, 0, .8), TT + rnorm(n, 0, .8), TT + rnorm(n, 0, .8))
rr <- vb_rho_h(yy, TT)
chk("R5.1", "three judges -> three pairs", rr$n_pairs, 3, 0)
chk("R5.2", "two judges refused",
    as.numeric(inherits(tryCatch(vb_rho_h(cbind(1:10, 1:10), 1:10),
                                 error = function(e) e), "error")), 1, 0)
for (rh in c(0.3, 0.5, 0.7)) {
  s <- vb_selfcheck(rh)
  chk(sprintf("R5.3.%s", rh), sprintf("selfcheck ratio at rho_H=%s", rh),
      s$ratio, 1 / sqrt(2), 1e-12)
}

cat("\n========== 6. Threshold curve (C41 / Theorem 10) ==========\n")
c40 <- fromJSON("results/e63_c40_threshold_operability.json")
dec <- c40$decomposition[["rho0.620"]]
need(dec, "decomposition rho0.620")
rmse <- vapply(dec, function(z) z$rmse_sd, numeric(1))
need(rmse, "rmse_sd vector")
cat(sprintf("  n=%d  min=%.4f  median=%.4f  max=%.4f\n",
            length(rmse), min(rmse), median(rmse), max(rmse)))
chk("R6.1", "n instruments", length(rmse), 12, 0)
chk("R6.2", "min RMSE/SD_H", min(rmse), 0.9315, 1e-9)
chk("R6.3", "median RMSE/SD_H", median(rmse), 1.0415, 5e-5)
thr <- function(r) sqrt(2 * (1 - r))
chk("R6.4", "loosest threshold at r=0.7710", thr(0.7710), 0.6768, 1e-4)
chk("R6.5", "strictest threshold at r=0.6200", thr(0.6200), 0.8718, 1e-4)
chk("R6.6", "tier B passes at loosest r", sum(rmse <= thr(0.7710)), 0, 0)
chk("R6.7", "tier B passes at strictest r", sum(rmse <= thr(0.6200)), 0, 0)

cat("\n========== 7. Gauge invariance of rho_H (Theorem 14) ==========\n")
c51 <- fromJSON("results/e75_c51_gauge_sigma_c.json")
g <- need(c51$gauge, "gauge")
chk("R7.1", "rho_H identical under level shift c",
    need(g$rho_h_shift_c, "rho_h_shift_c"), need(g$rho_h_base, "rho_h_base"), 1e-12)
chk("R7.2", "rho_H identical under unit rescale s",
    need(g$rho_h_scale_s, "rho_h_scale_s"), g$rho_h_base, 1e-12)
# The Delta the manuscript quotes (0.1228) is computed from FULL precision:
# rho_of(th0) = 0.6482451997, rho_of(th0 + 0.3*(t+1)) = 0.7710875799, so
# Delta = 0.1228423802 -> 0.1228 at four decimals. Subtracting the two
# ARCHIVE values (0.7711 - 0.6482) gives 0.1229, which is a statistic of
# rounded inputs and is NOT the quantity. Assert the recomputation.
th0 <- vapply(1:8, function(t) sin(1.7 * t + 0.3) * 1.2 + 0.05 * t, numeric(1))
rho_of <- function(th, su2 = 0.5) { v <- stats::var(th); v / (v + su2) }
# Tolerance must be LOOSER than the 4-sig archive rounding, or the test
# fails for the wrong reason: 0.6482452 rounds to 0.6482, so |diff| ~ 4.5e-5.
chk("R7.3a", "archive base rho_H reproduces from th0 (4 sig)",
    rho_of(th0), g$rho_h_base, 1e-4)
chk("R7.3b", "archive trend rho_H reproduces from th0 + 0.3(t+1)",
    rho_of(th0 + 0.3 * (1:8)), g$rho_h_trend_d, 1e-4)
chk("R7.3c", "Delta from full precision == 0.122842, i.e. 0.1228",
    rho_of(th0 + 0.3 * (1:8)) - rho_of(th0), 0.1228, 5e-5)
chk("R7.3d", "the ROUNDED difference 0.1229 is not the quantity",
    as.numeric(abs((g$rho_h_trend_d - g$rho_h_base) - 0.1228) > 5e-5), 1, 0)
chk("R7.4", "params == 3J", need(g$params, "params"), 3 * need(g$J, "J"), 0)
chk("R7.5", "invariants == 3J - 3", need(g$invariants, "invariants"),
    g$params - 3, 0)
chk("R7.6", "orbit displacement at numerical zero",
    as.numeric(need(g$orbit_max_abs_delta, "orbit") < 1e-12), 1, 0)

cat("\n========== 8. sigma_c recovery (Theorem 15) ==========\n")
sc <- need(c51$sigma_c, "sigma_c")
ec <- need(sc$error_correlation, "error_correlation")
scv <- if (is.data.frame(ec)) ec[["sc_hat"]] else
  vapply(ec, function(z) z[["sc_hat"]], numeric(1))
scv <- need(scv, "sc_hat column")
chk("R8.1", "sigma_c truth", need(sc$truth$sigma_c, "sigma_c truth"), 0.6325, 1e-9)
chk("R8.2", "sigma_c_hat at rho_e=0", scv[1], 0.6215, 1e-9)
chk("R8.3", "sigma_c_hat at rho_e=0.7", scv[4], 0.9166, 1e-9)
chk("R8.4", "bias monotone increasing in rho_e",
    as.numeric(all(diff(scv) > 0)), 1, 0)
chk("R8.5", "bias conservative (hat > truth at rho_e=0.7)",
    as.numeric(scv[4] > sc$truth$sigma_c), 1, 0)
chk("R8.6", "gap identity r12 - rho_H",
    need(sc$truth$r12, "r12") - need(sc$truth$rho_h, "rho_h"),
    need(sc$truth$gap, "gap"), 1e-12)
chk("R8.7", "sigma_c^2 == gap * Var(H)",
    need(sc$truth$sigma_c, "sc")^2, sc$truth$gap * need(sc$truth$var_h, "var_h"),
    5e-4)   # tolerance looser than the 4-sig archive rounding, per the
            # package's own rule; 0.4 vs 0.4000562 is a rounding artefact

cat("\n========== 9. Statistics the package itself does not compute ==========\n")
cat("  The following are panel summaries. vertibound deliberately ships no\n")
cat("  estimator for them (it is not a G-theory package), so they are checked\n")
cat("  here only to confirm the manuscript's numbers against the archive.\n")
chk("R9.1", "archive median of the 12 RMSE/SD_H", c40$tiers[["rho0.620"]]$med_rmse_sd,
    1.041, 1e-9)
chk("R9.2", "archive min of the 12 RMSE/SD_H", c40$tiers[["rho0.620"]]$min_rmse_sd,
    0.9315, 1e-9)
cat("  DISCREPANCY LOGGED: archive med_rmse_sd = 1.041 (median of the\n")
cat("  FULL-precision values), manuscript = 1.0415 (median of the values\n")
cat("  AFTER 4-sig rounding). Both are internally consistent; the manuscript\n")
cat("  number is a statistic of rounded inputs. See report to user.\n")

cat("\n======================================================================\n")
cat(sprintf("REPRODUCTION: %d PASS / %d FAIL / %d NULL-INPUT ABORTS\n",
            OK, FAIL, BAD))
if (FAIL > 0 || BAD > 0) quit(status = 1L)
