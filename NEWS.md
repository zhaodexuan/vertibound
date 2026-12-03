# vertibound 0.1.0

First release. Development version.

## What it does

Three questions about a longitudinal design, answered before data collection,
plus one about the human anchor:

* `vb_design_rank()` — does the panel layout identify the drift series at all?
  Interleaved-only designs return a rank contrast of `0`, which is a proof of
  non-identification, not a failed test.
* `vb_link_price()` — the variance cost of bridging two instrument versions on
  `ib` items. The sampling term does not shrink with repeat runs; only `ib`
  moves it. The `noise` argument has to be stated, because the two conventions
  differ by exactly a factor of two.
* `vb_mde()`, `vb_ez_factor()`, `vb_tstar()`, `vb_delta_max()` — detectable
  drift, the panel-extreme multiplier (Monte Carlo; the asymptotic form
  understates it), the number of time points a tolerance needs, and the
  sampling gap a switch point allows.
* `vb_rho_h()` — single-rating reliability of the human anchor, estimated from
  three or more judges rather than borrowed from another corpus.
* `vb_threshold_curve()`, `vb_audit()`, `vb_selfcheck()` — the threshold as a
  curve over plausible anchor reliabilities, the panel audit, and the
  perfect-human consistency check.

## What it deliberately does not do

* No pass/fail verdict. On the twelve-instrument panel this was developed
  against, `RMSE/SD_H` ranges over 0.9315 to 1.3627 and the strictest
  defensible threshold is 0.6768 — 0/12 pass. A single cutoff would rank
  nothing.
* No cross-sectional generalisability coefficients. Use `Gtheory4LLM`.

## Reporting conventions the code enforces

* `sigma_e` is *net* machine noise, `resid_var - b_true^2 * rho_H * sigma_u^2`.
  Using the raw residual instead inflates it by a factor of 1.63 on the
  reference panel and flips the tier-A verdict.
* `n_eff` is an **upper bound** whenever `rho_H` is a lower bound, and it is
  loose: moving `rho_H` from 0.33 to 0.62 changes it by 10x to 78x, depending
  on the instrument. It is never printed without the `rho_H` it was computed
  at.
* Two threshold tiers use **different** `rho`s. Tier A (`RMSE <= RMSE_hh`,
  "as good as another human rater") takes the two-rater agreement; tier B
  (`sigma_e <= sigma_u`, "as good as the consensus truth") takes the
  single-rating reliability. They coincide only when the two raters share no
  bias, and the gap is exactly `2 * sd_c^2 / Var(H)`.

## Licensing

`License: MIT + file LICENSE`, with `LICENSE` carrying only the two DCF fields
R requires and the grant itself in `LICENSE.md`. GitHub reports the licence as
`NOASSERTION` for the DCF stub; `LICENSE.md` is the authoritative text.

## Verification

79 assertions in 25 blocks, 0 failures. `R CMD check` on the built tarball:
Status OK.
