# Manuscript reproduction check

`repro_manuscript.R` verifies that this package reproduces the numbers quoted in
the manuscript *when run on the project's real data and archived results* — as
opposed to the package's own unit tests, which check the algebra against
synthetic inputs.

It does **not** re-fit the models. It takes the archived JSON as the comparison
target and asks whether the package's closed forms land on the same values,
which is the question "would a reader holding this package get the paper's
numbers".

## Running

```r
Sys.setenv(VB_LIB     = "C:/path/to/ascii/library",   # where vertibound is installed
           VB_RESULTS = "C:/path/to/archived/json")   # holds e63_*.json, e75_*.json
source("repro_manuscript.R")
```

Expected output ends with:

```
REPRODUCTION: 52 PASS / 0 FAIL / 0 NULL-INPUT ABORTS
```

## What it covers

| Section | Quantity | Manuscript |
|---|---|---|
| 1 | design rank, interleaved | Theorem 7, rank = J, zero contrasts |
| 2 | linking price, both noise conventions | Theorem 6, exact factor of two |
| 3 | minimum detectable effect | Theorem 8, E[max\|Z\|] = 2.310 not 2.595 |
| 4 | `T*` and window cap | Propositions 2–3 |
| 5 | `rho_H` from three judges | Theorem 13 |
| 6 | threshold curve and tier-B pass counts | Theorem 10, 0/12 |
| 7 | gauge invariance of `rho_H` | Theorem 14 |
| 8 | `sigma_c` recovery and its bias direction | Theorem 15 |

Section 9 checks panel summaries that this package deliberately does **not**
implement, only to confirm the manuscript against the archive.

## Two failures that are worth knowing about

Both were caught by this script and are documented rather than hidden:

1. **`0.1228` vs `0.1229`.** Subtracting the two *archived* `rho_H` values
   (`0.7711 - 0.6482`) gives `0.1229`. Recomputing from full precision gives
   `0.122842`. The manuscript's `0.1228` is right; a test written against the
   rounded difference fails. Assertions must compare against recomputed
   quantities, never against differences of rounded ones.

2. **`1.041` vs `1.0415`.** The archive stores the median computed on
   full-precision values (`1.041`). Taking the median of the already-rounded
   values gives `1.0415`. The manuscript quoted the latter, i.e. a statistic of
   rounded inputs. It now quotes `1.041`.

Neither is a package bug; both are rounding-discipline failures in the
surrounding analysis. They are recorded here because a reproduction script that
silently repaired them would have hidden the problem.
