# vertibound

**Bounds and prices for longitudinal comparison of AI judges.**

This package answers three questions *before* you collect data, and refuses to
answer a fourth:

1. Does your panel design identify the drift series at all? (`vb_design_rank`)
2. What does it cost, in variance, to bridge two instrument versions on a few
   items? (`vb_link_price`)
3. What drift can your monitoring detect, and over how many time points?
   (`vb_mde`, `vb_tstar`, `vb_delta_max`)
4. *"Is this instrument good enough?"* — no. See below.

It also estimates the single-rating reliability of the human anchor from three
or more AI judges (`vb_rho_h`), instead of borrowing a two-rater agreement
figure from a different corpus.

---

## What this package refuses to do

**It does not issue pass/fail verdicts.** The reason is empirical, not
diplomatic. On the twelve-instrument panel this package was developed against,
the joint distortion `RMSE/SD_H` ranges over `0.9315` to `1.3627`. The
strictest defensible threshold is `0.6768`, the loosest is `0.8718`. That is
`0/12` pass. A single cutoff would be a piece of paper that fails everything,
which tells you nothing about which instrument to pick.

So the core output is a **threshold curve**: for each plausible anchor
reliability `rho_H`, does the instrument pass? `vb_threshold_curve()` returns
the curve, and `fails_below_rho` — the anchor value above which the instrument
would pass. An instrument whose binding value exceeds every defensible anchor
fails robustly; one whose binding value sits inside the plausible range fails
only conditionally. That distinction is the deliverable. A boolean is not.

**It does not compute cross-sectional generalisability coefficients.** Use
[`Gtheory4LLM`](https://cran.r-project.org/package=Gtheory4LLM) for that. It is
more complete than anything here: cost-aware D-studies, full facet designs,
variance components. This package has no facet machinery at all, because it
addresses the one thing a cross-sectional decomposition cannot see — *time*.

The division of labour, stated plainly:

| Question | Package |
|---|---|
| How much of the score variance is item / rater / interaction? | `Gtheory4LLM` |
| Does a design across time identify drift? | `vertibound` |
| How many raters for a target reliability? | `Gtheory4LLM` |
| How many bridge items to link two versions, at what variance cost? | `vertibound` |
| What drift can monitoring detect? | `vertibound` |

---

## Install

```r
# install.packages("remotes")
remotes::install_github("zhaodexuan/vertibound")
```

Or from the released tarball:

```r
install.packages("vertibound_0.1.0.tar.gz", repos = NULL, type = "source")
```

**Environment constraint.** The library path must be ASCII. On a system whose
home directory contains non-ASCII characters, R fails to open files under it
with a mangled path, and the failure surfaces as `cannot open file` with
corrupted bytes rather than as an encoding error. Install to an explicit ASCII
library:

```r
install.packages("vertibound_0.1.0.tar.gz", repos = NULL, type = "source",
                 lib = "C:/Rlib")
```

The package itself has no non-ASCII content in code or documentation, so this
is a path problem, not a package problem.

---

## The three questions, with numbers

### 1. Design rank — is drift identified?

A purely interleaved panel (every item scored at exactly one time point) has
`rank == J` and therefore **zero** estimable time contrasts. This is exact
linear algebra, not a test: no distributional assumption is involved, so the
verdict is a proof.

```r
vb_design_rank(item = 1:40, time = (0:39) %% 30)
#> time contrasts estimable: 0
#> VERDICT: NOT IDENTIFIED

vb_design_rank(item = rep(1:40, 30), time = rep(0:29, each = 40))
#> time contrasts estimable: 29
```

Interleaving more items does not help. Repeats per item are the necessary
condition, and no amount of item count substitutes for them.

### 2. Linking price — what does bridging two versions cost?

```
Var = (1/ib - 1/K) * S2  +  tau^2 / (2 * ib * R)
```

The first term does **not** shrink with repeats `R`. Only `ib`, the number of
*distinct* bridge items, reduces it. This is the part that surprises people:
scoring the same five bridge items twenty times does not buy what scoring
twenty bridge items once buys.

There is a **convention trap** with a factor of exactly two:

- `noise = "shared"` (`tau^2 = sw^2`): the published convention. On the
  reference panel this gives a `31.16x` variance cost.
- `noise = "independent"` (`tau^2 = 2 * sw^2`): `19.58x`.

Both are defensible in their own setting. Mixing them across papers is an
order-of-magnitude error, so the package has **no default** — you must write
down which one you mean.

### 3. Detectable drift — what can monitoring see?

```
SE   = sw / sqrt(ib * R) / pooled_sd
MDE  = 3 * SE
panel bound = MDE * E[max|Z|]   over T - 1 increments
```

`E[max|Z|]` is computed by Monte Carlo and cached, **never** by the asymptotic
`sqrt(2 log n)`. At `n = 29` the Monte Carlo value is `2.3098`; the asymptotic
form returns `2.595` for the one-sided expectation. Using the one-sided form
for a two-sided maximum understates the bound by about 11 percent — which is
exactly the direction that makes a monitoring programme look better than it is.

`MDE` is a **design property**, not a measurement. It says "I cannot see drift
smaller than this". It does not say "the drift is this large". Reporting it as
an observed magnitude is the most common misuse of the quantity.

Two more, with shape caveats that are not optional:

- `vb_tstar()` — time points needed to bound random-walk drift to a tolerance.
  `T*` **only holds for a random walk**. A ramp's bound does not depend on `T`;
  a single jump's bound is `1/T`. Reporting `T*` without the shape assumption
  is wrong.
- `vb_delta_max()` — the maximum window between the two version scorings of one
  item. The `unit` argument (default `1440`, days to minutes) exists because
  forgetting it produces an answer 1440 times too small and it *looks*
  plausible.

---

## The human anchor reliability, and why its direction matters

`vb_rho_h()` implements

```
rho_H = Cov(y_j, H) * Cov(y_k, H) / ( Cov(y_j, y_k) * Var(H) )
```

which requires **three or more** judges (two judges leave nothing to identify
the anchor against) and requires the model to be written as *the AI reads the
essay, not the human score*: `y_j = a_j + b_j T + e_j`. If you instead write
`y = b H + e`, the same algebra returns **exactly 1** for every input. The
function refuses to run with two judges for this reason, rather than returning
a number that looks fine.

`rho_H` is a **lower bound**, and this has a direction that must be carried
forward:

```
n_eff = ( b_true * sigma_u / sigma_e )^2,   b_true = beta / rho_H,
sigma_u = SD_H * sqrt(1 - rho_H)
```

`n_eff` is *decreasing* in `rho_H`, steeply. On the reference panel, moving
`rho_H` from `0.33` to `0.62` — changing nothing else — moves `n_eff` by a
factor of **10 to 78**:

| instrument | n_eff @ 0.33 | n_eff @ 0.62 | ratio |
|---|---:|---:|---:|
| nova-lite | 2.80 | 0.27 | 10.3 |
| llama4-mav | 10.16 | 0.49 | 20.9 |
| opus-4.5 | 25.05 | 0.59 | 42.3 |
| opus-4.6 | 49.76 | 0.64 | 77.8 |

The reading flips from "worth fifty human raters" to "worth less than one"
with no change to the data. Since `vb_rho_h()` returns a lower bound, the
default `n_eff` is an **upper bound**, and a loose one. Pass `rho_h =` when you
know the anchor reliability from a better design; the package will not guess
for you, and it never prints `n_eff` without the `rho_H` it was computed at.

Do not compare `n_eff` across runs that used different `rho_H`.

---

## `sigma_e` is net machine noise

The single most expensive mistake available here. `sigma_e` is *not* the
regression residual:

```
sigma_e^2 = max( 0, RSS/(n-2) - b_true^2 * rho_H * sigma_u^2 )
```

The regression residual contains the human's noise as well as the machine's,
and the human's contribution is scaled by `b_true^2 * rho_H`, not by 1. On the
reference panel the two definitions differ by a factor of `1.63` on one
instrument (`110.3` vs `125.9`) — enough to flip its tier-A verdict.

A returned `sigma_e` of exactly zero means the subtraction exhausted the
residual: `rho_H` is too small to be consistent with that instrument's fit.
`n_eff` is then `Inf`, which should be read as "not identified", never as
"perfect". The package warns when this happens rather than silently returning
a number.

The identity `resid_var == sigma_e^2 + human_var` holds exactly (absent
clamping) and is asserted in the test suite.

---

## The self-check

`vb_selfcheck(rho_H)` constructs a perfect human — an instrument whose scores
*are* the human's — and verifies it passes the threshold.

```
RMSE/SD_H = sqrt(1 - rho_H)
threshold  = sqrt(2 (1 - rho_H))
ratio      = 1 / sqrt(2)   for every rho_H
```

The ratio is independent of `rho_H`. That is not a curiosity; it is the
necessary condition for the criterion to be self-consistent. If this check
fails, the criterion is mis-specified somewhere and every conclusion drawn
from it is void. `vb_audit()` runs it automatically and prints the result.

---

## Two criteria, two different `rho`s, and the same symbol in both

This is the subtlest thing in the package, and the easiest to get backwards.

**Criterion A — "as good as another human rater."** `RMSE/SD_H <= sqrt(2(1 - r_{1,2}))`.
Here `r_{1,2}` is exactly right, because `SD(H1 - H2)/SD_H = sqrt(2(1 - r_{1,2}))`
is an identity: shared bias cancels in the difference. Monte Carlo confirms it
to four decimals (`0.96636` vs a true `0.96595`).

**Criterion B — "noise no worse than one human rater."** `sigma_e <= sigma_u`,
where `sigma_u = SD(H - T)` is the human's deviation from the *consensus* true
score. The threshold is `sqrt(2(1 - rho_H))`, and `rho_H` is exactly right
here.

**These are not the same criterion, and `rho_H != r_{1,2}` whenever the raters
share bias.** Under `H_i = T + c + u_i`:

```
threshold_A^2 = 2(sigma_c^2 + sigma_u^2) / Var(H)     (r_{1,2} slot)
threshold_B^2 = 2 sigma_u^2 / Var(H)                  (rho_H slot)
threshold_A^2 - threshold_B^2 = 2 sigma_c^2 / Var(H)   exactly
```

At `sd(T) = 1, sd(c) = 0.8, sd(u) = 1.2`:

| | value |
|---|---:|
| `rho_H` | 0.3237 |
| `r_{1,2}` | 0.5324 |
| criterion A threshold, `sqrt(2(1-r_{1,2}))` | 0.96707 — **correct for A** |
| criterion B threshold, `sqrt(2(1-rho_H))` | 1.16299 — **correct for B** |
| `2 sd(c)^2 / Var(H)` | 0.415, matching the squared gap |

Criterion B is the **stricter** one whenever there is shared bias, by `0.196`
at `sd(c) = 0.8` and `0.470` at `sd(c) = 1.5`. They coincide only at
`sd(c) = 0`.

So there are **two** ways to get this wrong, and they err in **opposite
directions**:

- Put `rho_H` into criterion A → you loosen it. You pass instruments that are
  worse than a second human rater.
- Put `r_{1,2}` into criterion B → you tighten it by `0.196` to `0.470`. You
  fail instruments that are no noisier than one human. This direction is
  conservative, but it is not small, and it is *not* a safety margin — it is a
  different question being answered.

It follows that the equivalence sometimes assumed between the two tiers —
`{RMSE <= RMSE_hh} <=> {sigma_e <= sigma_u}` — **holds only when the raters
share no bias**. In general the two disagree, and the disagreement is exactly
the `2 sigma_c^2` above. Do not use one tier as evidence about the other.

The two thresholds also move in **opposite directions** with `rho`: as `rho`
falls, criterion A's threshold loosens while criterion B's tightens. Any
statement of the form "a lower `rho` is more conservative" is wrong for at
least one of them.

Note on provenance, which is a *separate* problem: the panel this package was
developed on has one human score per essay, so no `r_{1,2}` can be computed
there at all. The `0.620` and `0.771` figures used elsewhere in the project are
two-rater agreements **borrowed from a different corpus**. `vb_rho_h()`
estimates `rho_H` from the panel itself; where an outside figure is needed it
is a user-supplied `rho_h` with its source recorded.

---

## Reproducibility discipline

This package inherits a few rules from the project it came out of, and they
are enforced rather than documented:

- **Seeds are integers, never `hash()`.** Monte Carlo results must reproduce
  across R sessions and platforms.
- **No boundary decision from a rounded value.** A number that rounds to
  `1.0000` is not `1.0`.
- **Persisted values are 4 significant digits**, and tests set tolerances
  *looser* than the persisted precision. A tolerance tighter than the rounding
  is a test that fails for the wrong reason.
- **Verification scripts do not `import` the code under test.** The test suite
  recomputes from first principles, so a bug in the implementation does not
  also corrupt its own check.
- **Every threshold carries its scope.** If a quantity depends on `rho_H`,
  the answer is a function, not a verdict.

---

## Test coverage

79 assertions in 25 blocks across the four theorems, the calibration path, and
the `rho` scope distinctions, including:

- `vb_design_rank` reproducing all four reference designs bit-for-bit
  (interleaved `0`, canary `11`, all-canary `3`, full `29`)
- `vb_link_price` differing by **exactly** a factor of two between the two
  noise conventions (asserted at `1e-9`, not approximately)
- `vb_ez_factor` Monte Carlo against the asymptotic form, with the direction of
  the bias asserted
- `vb_tstar` scaling as `1/delta^2`
- `vb_delta_max` with a counter-example that omits the `1440` conversion
- `rho_H` reproducing the algebraic identity, and **refusing** with two judges
- the perfect-human ratio equal to `1/sqrt(2)` for five different `rho_H`
- `sigma_e` as net noise, and the closure identity `resid = se^2 + human_var`
- `rho_h` override taking precedence, and rejecting out-of-range values
- `sqrt(2(1 - r_{1,2}))` matching the Monte Carlo SD of the rating difference
  while `sqrt(2(1 - rho_H))` misses it in the permissive direction under
  shared bias, and both coinciding when there is none

```r
testthat::test_dir("tests/testthat")
```

`R CMD check` on the built tarball, with vignette rebuilding and tests enabled:
**Status: OK**, with one INFO for the uninstalled `Suggests: Gtheory4LLM`.

---

## Reference

The package implements results from a study of longitudinal comparison of AI
scoring instruments. The design-rank, linking-price, and detectable-effect
results are exact algebra; the anchor-reliability estimate is an inequality
with a stated direction; the threshold curve is a presentation choice made
because a boolean would be false precision.

If you use this package, report — for every number it gives you — the `rho_H`
you used and where it came from. Almost every way this package can mislead you
runs through that one unstated value.

## License

MIT. See `LICENSE.md` for the full text. `LICENSE` holds only the two DCF
fields R requires (`License: MIT + file LICENSE`); the grant itself is in
`LICENSE.md`.

