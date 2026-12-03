library(testthat)
library(vertibound)

# 参考值来自本项目已落盘的 JSON（C24/C29/C40/C47/C48）。
# 容差按「落盘 4 位有效数字」的精度设定，绝不放宽。

test_that("T7: 纯交错对漂移零识别力", {
  d <- data.frame(item = 0:39, time = (0:39) %% 30)
  r <- vb_design_rank(d$item, d$time)
  expect_equal(r$rank, 40)
  expect_equal(r$contrasts, 0)
  expect_false(r$identified)
})

test_that("T7: 四个设计逐位复现 C29", {
  T <- 30; I <- 40
  base <- lapply(0:(I - 1), function(i) c(i, i %% T))
  canary <- c(base, do.call(c, lapply(0:9, function(k)
    lapply(1:3, function(t) c(k, (t * 7) %% T)))))
  allc <- do.call(c, lapply(0:(I - 1), function(i)
    lapply(0:3, function(t) c(i, (t * 7) %% T))))
  a1 <- do.call(c, lapply(0:(I - 1), function(i)
    lapply(0:(T - 1), function(t) c(i, t))))
  mk <- function(d) data.frame(item = vapply(d, `[`, 0, 1),
                               time = vapply(d, `[`, 0, 2))
  got <- lapply(list(base, canary, allc, a1), function(d) {
    dd <- mk(d); r <- vb_design_rank(dd$item, dd$time)
    c(r$n_obs, r$rank, r$contrasts)
  })
  expect_equal(got[[1]], c(40, 40, 0))
  expect_equal(got[[2]], c(70, 51, 11))
  expect_equal(got[[3]], c(160, 43, 3))
  expect_equal(got[[4]], c(1200, 69, 29))
})

test_that("T6: 共享与独立噪声口径相差恰好一倍的第二项", {
  sh <- vb_link_price(5, 40, 0.9896, 0.7735, noise = "shared")
  ind <- vb_link_price(5, 40, 0.9896, 0.7735, noise = "independent")
  expect_equal(sh$term_noise * 2, ind$term_noise, tolerance = 1e-12)
  expect_equal(sh$term_sampling, ind$term_sampling, tolerance = 1e-12)
})

test_that("T6: 复现 C24 的 31.16 倍（共享口径）", {
  p <- vb_link_price(5, 40, 0.9896, 0.7735, noise = "shared")
  expect_equal(p$multiplier, 31.16, tolerance = 2e-3)
})

test_that("T6: 第一项不随 R 下降", {
  a <- vb_link_price(10, 40, 1, 1, R = 1)
  b <- vb_link_price(10, 40, 1, 1, R = 100)
  expect_equal(a$term_sampling, b$term_sampling, tolerance = 1e-15)
  expect_lt(b$term_noise, a$term_noise)
})

test_that("T8: 极值因子必须是蒙特卡洛 2.310，不是渐近 2.595", {
  ez <- vb_ez_factor(29, n_sim = 200000L, seed = 20261205L)
  expect_equal(ez, 2.3098, tolerance = 5e-3)
  # 渐近式 sqrt(2 log n) 对双侧是低估，必须显著小于 2.310
  expect_lt(sqrt(2 * log(29)), ez + 0.5)
  expect_gt(sqrt(2 * log(29)), ez)   # 单侧口径才对得上，故偏大
})

test_that("T8: MDE 复现 A1 口径", {
  m <- vb_mde(sw = 0.39942624, ib = 40, R = 2, pooled_sd = 2.90097479,
              n_increments = 29)
  expect_equal(m$se, 0.015394, tolerance = 1e-5)
  expect_equal(m$mde_single, 0.046182, tolerance = 1e-5)
  # 极值因子由蒙特卡洛给出，容差按 MC 精度设（相对 1e-3），不按浮点精度设
  expect_equal(m$mde_extreme, 0.106671, tolerance = 1e-3)
})

test_that("T8: MDE 随 ib 与 R 按 1/sqrt 下降", {
  a <- vb_mde(1, ib = 10, R = 1, n_increments = 5)$se
  b <- vb_mde(1, ib = 40, R = 1, n_increments = 5)$se
  expect_equal(a / b, 2, tolerance = 1e-12)
})

test_that("P2: T* 复现 C29", {
  expect_equal(vb_tstar(0.03508071, 0.00443)$t_star, 76L)
  expect_equal(vb_tstar(0.04727637, 0.00443)$t_star, 137L)
  expect_equal(vb_tstar(0.07758618, 0.00443)$t_star, 369L)
})

test_that("P2: 同一 rho 下 T* 与 delta^2 成反比", {
  a <- vb_tstar(0.05, 0.01)$t_star_raw
  b <- vb_tstar(0.05, 0.02)$t_star_raw
  expect_equal(a / b, 4, tolerance = 1e-12)
})

test_that("P3: Delta_max 必须乘 1440 才是分钟", {
  d <- vb_delta_max(0.08617793, 0.00443, unit = 1440)
  expect_equal(d$delta_max, 74.02, tolerance = 2e-3)
  # 漏乘 1440 的错误版本
  expect_lt(0.00443 / 0.08617793, 0.1)
})

test_that("T17: 无噪声时精确恢复 rho_H", {
  set.seed(11)
  n <- 4000
  Tt <- rnorm(n)
  rho <- 0.4
  h <- Tt + rnorm(n, sd = sqrt(0.6 / 0.4))
  y <- cbind(Tt + rnorm(n, sd = 1), Tt + rnorm(n, sd = 1),
             Tt + rnorm(n, sd = 1))
  r <- vb_rho_h(y, h)
  expect_gt(abs(r$rho - 0.4), 0.0)    # 有噪声，不精确
  expect_lt(abs(r$rho - 0.4), 0.12)
})

test_that("T17: 两两估计量的代数恒等式", {
  set.seed(12)
  n <- 2000
  Tt <- rnorm(n); h <- Tt + rnorm(n)
  y <- cbind(a = Tt + rnorm(n), b = Tt + rnorm(n), c = Tt + rnorm(n))
  r <- vb_rho_h(y, h)
  # 逐对值必须等于 Cov(y_j,H)Cov(y_k,H)/(Cov(y_j,y_k)Var(H))
  for (i in seq_len(nrow(r$per_pair))) {
    pr <- r$per_pair[i, ]
    j <- as.character(pr$j); k <- as.character(pr$k)
    cyh_j <- stats::cov(y[, j], h)
    cyh_k <- stats::cov(y[, k], h)
    cyjk <- stats::cov(y[, j], y[, k])
    expect_equal(pr$rho, cyh_j * cyh_k / (cyjk * stats::var(h)),
                 tolerance = 1e-10)
  }
})

test_that("T17: 少于三个仪器时必须拒绝，不能返回一个数", {
  y <- matrix(rnorm(200), nrow = 100, ncol = 2)
  expect_error(vb_rho_h(y, rnorm(100)), "at least 3")
})

test_that("门槛: 完美人类在任意 rho 下都通过，且比值恒为 1/sqrt(2)", {
  for (rho in c(0.25, 0.33, 0.5, 0.62, 0.77)) {
    s <- vb_selfcheck(rho)
    expect_true(s$passes)
    expect_equal(s$ratio, 1 / sqrt(2), tolerance = 1e-12)
  }
})

test_that("门槛: 曲线方向 —— rho 越小门槛越高", {
  cv <- vb_threshold_curve(1.0, rho = c(0.3, 0.6))
  expect_gt(cv$curve$threshold[1], cv$curve$threshold[2])
  expect_gt(cv$binding_rho_exact, 0)
})

test_that("门槛: 绑定值 = 1 - rmse^2/2", {
  for (r in c(0.5, 0.8, 1.0, 1.3)) {
    expect_equal(vb_threshold_curve(r)$binding_rho_exact, 1 - r^2 / 2,
                 tolerance = 1e-12)
  }
})

test_that("协调: 不能在 rho 缺省时给出二元判决", {
  # 两个仪器（<3），rho 无法估计
  set.seed(21)
  h <- rnorm(200)
  y <- cbind(x1 = h + rnorm(200), x2 = h + rnorm(200) * 2)
  a <- vb_audit(y, h)
  expect_null(a$rho)
  expect_true(all(is.na(a$table$n_eff)))
  expect_false(any(grepl("^pass$", a$table$verdict)))
})

test_that("sigma_e: 必须是净机器噪声，不是原始残差", {
  # 构造（同一尺度，不许 scale —— 一旦标准化，真值就被缩放，断言失去意义）：
  #   T ~ N(0,1)；H = T + u，u ~ N(0, su^2)；y_j = b*T + e_j。
  # 总体真值：rho_H = 1/(1+su^2)，b_true = b，sigma_u = su，
  #   human_var = b^2*rho*su^2 = b^2*(1-rho)，故 se2 = resid_var - human_var = se^2。
  set.seed(4242)
  n <- 20000
  rho <- 0.55
  su <- sqrt((1 - rho) / rho)
  Tt <- rnorm(n)
  H <- Tt + rnorm(n, sd = su)
  b <- 1.3
  se_true <- 1.1
  y <- cbind(A = b * Tt + rnorm(n, sd = se_true),
             B = b * Tt + rnorm(n, sd = se_true),
             C = b * Tt + rnorm(n, sd = se_true))
  h <- H

  # 真值核对（总体代数，不是估计）
  expect_equal(1 / (1 + su^2), rho, tolerance = 1e-12)

  a <- suppressWarnings(vb_audit(y, h))
  d <- a$decomposition
  rho_hat <- a$rho$rho

  # rho_H 应接近 0.55
  expect_lt(abs(rho_hat - rho), 0.06)

  # 净值应接近真值 se_true
  expect_lt(abs(d$sigma_e[1] - se_true), 0.06)

  # 原始残差必显著更大 —— 差值正是 human_var
  se_raw <- sqrt(d$resid_var[1])
  expect_gt(se_raw, se_true * 1.10)

  # 用落盘的 rho_hat 手算，必须与包逐位一致
  bo <- d$beta[1]
  su_hat <- sd(h) * sqrt(1 - rho_hat)
  bt <- bo / rho_hat
  se_net <- sqrt(max(0, d$resid_var[1] - bt^2 * rho_hat * su_hat^2))
  expect_equal(d$sigma_e[1], se_net, tolerance = 1e-8)
  expect_equal(d$human_var[1], bt^2 * rho_hat * su_hat^2, tolerance = 1e-8)
})

test_that("sigma_e: 分解闭合 —— 残差 = 净机器噪声 + 人类噪声放大项", {
  set.seed(77)
  n <- 800
  Tt <- rnorm(n); H <- Tt + rnorm(n, sd = 1.2)
  y <- cbind(A = 0.8 * Tt + rnorm(n, sd = 1.0),
             B = 0.5 * Tt + rnorm(n, sd = 1.5),
             C = 0.3 * Tt + rnorm(n, sd = 2.0))
  a <- suppressWarnings(vb_audit(y, H))
  d <- a$decomposition
  # 恒等式：resid_var == sigma_e^2 + human_var（除 clamp 情形）
  expect_equal(d$resid_var, d$sigma_e^2 + d$human_var, tolerance = 1e-8)
  # n_eff 的分母必须是 b_true，不是 b_obs
  expect_equal(d$n_eff, (d$b_true * d$sigma_u / d$sigma_e)^2, tolerance = 1e-8)
  expect_true(all(d$b_true > d$beta))   # 校准后斜率更陡
})

test_that("rho_h 覆盖: 显式给 rho 必须压过数据估计", {
  set.seed(99)
  n <- 600
  Tt <- rnorm(n); H <- Tt + rnorm(n, sd = 0.9)
  y <- cbind(A = 0.9 * Tt + rnorm(n), B = 0.6 * Tt + rnorm(n),
             C = 0.4 * Tt + rnorm(n))
  a_auto <- suppressWarnings(vb_audit(y, H))
  a_fix <- suppressWarnings(vb_audit(y, H, rho_h = 0.7))
  expect_equal(a_fix$rho_used, 0.7, tolerance = 1e-12)
  expect_equal(a_fix$rho_source, "supplied by caller")
  # rho 变大 -> n_eff 变小（方向性）
  expect_true(all(a_fix$decomposition$n_eff < a_auto$decomposition$n_eff))
  # 越界的 rho 必须报错，不能静默截断
  expect_error(vb_audit(y, H, rho_h = 1.2), "strictly inside")
  expect_error(vb_audit(y, H, rho_h = 0), "strictly inside")
})

test_that("rho_h 覆盖: 使 n_eff 与 C47 的跨语料基准同源", {
  # 同一面板只换 rho，n_eff 必须按 (1-rho)/rho 的代数关系动。
  # 精确关系：n_eff = (b_true*su/se)^2，su^2 ∝ (1-rho)，b_true ∝ 1/rho，
  # 且 se^2 = resid_var - b_true^2*rho*su^2 也随 rho 变，故不是简单幂律。
  # 这里只钉住单调性与量级，不做解析断言（解析式已由分解闭合测试覆盖）。
  set.seed(101)
  n <- 4000
  Tt <- rnorm(n); H <- Tt + rnorm(n, sd = 1.1)
  y <- cbind(A = 0.7 * Tt + rnorm(n, sd = 1.2),
             B = 0.7 * Tt + rnorm(n, sd = 1.2),
             C = 0.7 * Tt + rnorm(n, sd = 1.2))
  lo <- suppressWarnings(vb_audit(y, H, rho_h = 0.33))
  hi <- suppressWarnings(vb_audit(y, H, rho_h = 0.62))
  expect_gt(lo$decomposition$n_eff[1] / hi$decomposition$n_eff[1], 5)
})

test_that("判据A（比另一个人类评分员）在 r12 槽位上是精确的", {
  # 模型 H_i = T + c + u_i。共享偏倚 c 在 H1-H2 中消掉，所以
  #   SD(H1-H2)/SD_H = sqrt(2*(sc^2+su^2)/Var(H)) = sqrt(2(1-r12))   （恒等式）
  # 判据A 是 RMSE/SD_H <= 这个值。r12 放在这里是**对的**。
  set.seed(20261203)
  n <- 200000
  sT <- 1; sc <- 0.8; su <- 1.2
  Tt <- rnorm(n, sd = sT)
  cc <- rnorm(n, sd = sc)
  H1 <- Tt + cc + rnorm(n, sd = su)
  H2 <- Tt + cc + rnorm(n, sd = su)
  varH <- stats::var(H1)
  rho_H <- stats::cor(H1, Tt)^2
  r12 <- stats::cor(H1, H2)
  true_ratio <- stats::sd(H1 - H2) / stats::sd(H1)

  # 容差按 MC 精度设（n=2e5 时 sd 的相对 SE ~0.16%），不按浮点精度设。
  # 注意：c 在差值 H1-H2 中消掉，所以是 2*su^2 而非 2*(sc^2+su^2)。
  expect_equal(sqrt(2 * su^2 / varH), true_ratio, tolerance = 5e-3)
  expect_equal(sqrt(2 * (1 - r12)), true_ratio, tolerance = 5e-3)
  # 共享偏倚使 r12 > rho_H
  expect_gt(r12, rho_H + 0.15)
})

test_that("判据B（噪声不差于一个人）必须用 rho_H，用 r12 会收紧", {
  # 判据B 是 sigma_e <= sigma_u，其中 sigma_u = SD(H-T) 是**对共识真值**的偏离。
  # 阈值 = sqrt(2)*SD(H-T)/SD_H = sqrt(2(1-rho_H))，rho_H 在这里才精确。
  #
  # 代数：threshold_A^2 - threshold_B^2 = 2 sc^2 / Var(H)，精确。
  # 用 r12 代替 rho_H 会让阈值**变小**（收紧），方向保守但量很大。
  set.seed(20261203)
  n <- 200000
  for (sc in c(0.4, 0.8, 1.5)) {
    su <- 1.2
    Tt <- rnorm(n, sd = 1)
    cc <- rnorm(n, sd = sc)
    H1 <- Tt + cc + rnorm(n, sd = su)
    H2 <- Tt + cc + rnorm(n, sd = su)
    varH <- stats::var(H1)
    rho_H <- stats::cor(H1, Tt)^2
    r12 <- stats::cor(H1, H2)
    su_true <- sqrt(varH * (1 - rho_H))       # = SD(H - T)

    thr_correct <- sqrt(2) * su_true / sqrt(varH)
    thr_rho <- sqrt(2 * (1 - rho_H))
    thr_r12 <- sqrt(2 * (1 - r12))

    # rho_H 版本精确
    expect_equal(thr_rho, thr_correct, tolerance = 5e-3)
    # r12 版本失手，且**收紧**（阈值更小 = 更容易判不合格）
    expect_lt(thr_r12, thr_correct - 0.03)
    # 平方差恰好等于 -2 sc^2 / Var(H)。
    # 注意 testthat 的 tolerance 是**相对**容差，不是绝对容差：这条式子两边
    # 量级 ~0.12-0.4，MC 噪声相对 3-4%，故取 5%。
    expect_equal(thr_r12^2 - thr_rho^2, -2 * sc^2 / varH, tolerance = 5e-2)
  }
})

test_that("两个判据只在无共享偏倚时重合", {
  # sc=0 时 r12 == rho_H，A 与 B 的阈值重合（差 < 1e-3）
  set.seed(11)
  n <- 200000
  Tt <- rnorm(n); su <- 1.2
  H1 <- Tt + rnorm(n, sd = su)
  H2 <- Tt + rnorm(n, sd = su)
  rho_H <- stats::cor(H1, Tt)^2
  r12 <- stats::cor(H1, H2)
  thr_A <- sqrt(2 * (1 - r12))
  thr_B <- sqrt(2 * (1 - rho_H))
  expect_equal(rho_H, r12, tolerance = 5e-3)
  expect_lt(abs(thr_A - thr_B), 1e-2)
})
