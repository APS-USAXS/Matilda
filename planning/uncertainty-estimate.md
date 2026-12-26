# Evaluate: σ estimated from the data (pyIrena 1.5.0 estimator) in Matilda

*Written 26-12-2026 from the pyIrena session that added the estimator. Status:
not started in Matilda. Nothing in Matilda was changed.*

## What exists

pyIrena 1.5.0 (branch `fix/todo-items`) estimates intensity uncertainties for
data that arrive without them:

- **Code:** `pyirena/core/uncertainty_estimate.py`, numpy/scipy only, about 450 lines.
- **Design and test numbers:** `pyirena/planning/sigma-estimate/README.md`.
- **User guide:** `pyirena/docs/guides/uncertainty-estimate.md`.

```python
from pyirena.core.uncertainty_estimate import estimate_uncertainty
est = estimate_uncertainty(q, I)       # any spacing, negative I fine
est.sigma, est.method, est.coefficients, est.lag1, est.correlated, est.note()
```

How it works:

1. **Pseudo-residuals** (Gasser, Sroka & Jennen-Steinmetz 1986): compare each
   point with the line through its two neighbours. This uses asinh(I/c)
   against ln Q, so power laws do not count as noise.
2. **Noise model:** fit σ² = c0 + c1·I + c2·I² (floor + counting + relative).
   Where that model misses in a way curvature cannot explain (noise steps, for
   example at amplifier gain changes), it falls back to a 21-point local
   estimate.
3. **Neighbour correlation:** the lag-1 correlation of the pseudo-residuals.
   Independent noise gives ≈ −0.67. `correlated=True` means neighbours share
   noise, so σ is probably too small.

Matilda does not import pyIrena as a library. To use the estimator, vendor a
copy, as with `raised_buttons.py`. It has no pyIrena imports.

## What the pyIrena session found on Matilda USAXS data

The test files were `pyirena/testData/test1.h5` (U9), `test2.h5` (U11),
`BoehNaNO2_10m_34_84min_0923.h5` and `ProperNxcanSASNexus.h5` (DRGTMAS6). The
stored Idev was stripped, σ estimated, and the two compared:

| Data | est / Idev (median) | lag-1 | Method chosen |
|---|---|---|---|
| SMR (4 samples) | 0.05 – 0.24 | −0.13 … +0.03 | local (gain steps) |
| DSM (4 samples) | 0.13 – 0.79 | −0.27 … −0.37 | local |

On every file the point-to-point scatter is 1.3–20× smaller than Idev, and
every file is flagged correlated. Likely causes, worst first:

1. **The scaler-chain rebin stores the RMS of the inputs, not the error of
   the mean.** See `supportFunctions.rebin_log_data`, around line 1786:
   "RMS of the inputs = error of ONE point … historical, conservative RMS".
   Going from about 8000 to about 500 points averages about 15 points per bin
   (more at high Q on a log grid), so Idev is about √n ≈ 4× larger than the
   bin mean's random error. The FX4 path already divides by √(n / window).
2. **The photodiode σ includes a +1 % term:** `SigmaUSAXSPD =
   sqrt(UPD*(1+0.0001*UPD))` (`convertUSAXS.py:342`, `supportFunctions.py:904`).
   That is a systematic term, which point-to-point scatter cannot see.
3. **Fly-scan correlation:** amplifier time constants make neighbouring raw
   points share noise. This shows as lag-1 well above −0.67 even in SMR data.
   Data-only estimates are low by roughly 2–3× when this is present.
4. **Desmearing** correlates the noise further. The DSM σ comes from MC draws
   (`desmearing_methods.py:560`).

The estimate is therefore a floor for random noise, and the stored Idev is
deliberately conservative. Neither is "truth". Jan recalls that Igor
desmearing had a similar estimate at one point; worth finding for comparison.

## Suggested evaluation (next Matilda session)

1. **Raw level.** Before rebinning, on the ~8000-point QRS data: estimate σ
   and compare it with `SigmaUSAXSPD`-propagated σ, per amplifier range.
   Check lag-1 per range. This separates the amplifier-correlation effect
   (item 3) from the rebin convention (item 1).
2. **After rebin.** Compare the estimate with Idev and with Idev/√n (n points
   per bin). If the estimate ≈ Idev/√n × (correlation factor), item 1 is
   confirmed.
3. **After desmearing.** Compare the estimate with the MC σ
   (`desmearing_methods`).
4. **Downstream.** Run pyIrena Size Distribution with (a) Idev,
   (b) "Estimated from data" (Sizes *Uncertainty* selector,
   `uncertainty_mode="estimate"`), (c) Idev/√n. Compare the distributions and
   χ². This shows what the convention costs in practice.

Questions to decide:

- Should the scaler-chain rebin divide by √n, as the FX4 path does? That
  changes every reduced file's Idev and every χ² downstream. It is a
  saved-data change, so decide deliberately.
- Should Matilda record a point-to-point check in the file? For example an
  attribute on Idev: `noise_lag1_correlation`, and the ratio Idev/estimate.
  pyIrena already uses `uncertainty_*` / `noise_*` attribute names on Idev
  (listed in its guide). Reusing them would keep the two tools consistent.
- For fly-scan data, is there a known amplifier time constant that could
  correct the correlation directly, rather than only flagging it?

## Quick-start script (run in the pyirena env)

```python
import numpy as np, h5py
from pyirena.core.uncertainty_estimate import estimate_uncertainty

def compare(path, group):
    with h5py.File(path, "r") as f:
        q, I, dI = (np.asarray(f[group][k], float) for k in ("Q", "I", "Idev"))
    est = estimate_uncertainty(q, I)
    r = est.sigma / dI
    print(f"{group}: est/Idev median {np.nanmedian(r):.2f} "
          f"[10-90%: {np.nanpercentile(r, 10):.2f}-{np.nanpercentile(r, 90):.2f}] "
          f"lag1 {est.lag1:+.2f} method {est.method} correlated {est.correlated}")
    return q, I, dI, est

compare("test1.h5", "entry/U9_SMR/sasdata")
compare("test1.h5", "entry/U9/sasdata")
```

`pyirena/planning/sigma-estimate/probe_real.py` runs this over all the test
files.
