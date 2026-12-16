"""
fx4support.py
=============
Counting-chain detection and FX4-specific helpers.

The 12-ID-E counting chain changed on 2026-09-26 from
"Femto amplifier + V/F converter + Struck scaler" to **FX4 electrometers**.
All four USAXS data formats (fly scan, step scan, SAXS frame, WAXS frame)
changed with it.  The single consequence that matters for reduction:

    Detector values are gain-independent PICOAMPS, not counts.
    There is no amplifier gain to divide by, no per-range gain table,
    and for the fly scan no dwell-time term either:

        I(q) = upd_current / I0_current

Some field names survived the change with different units and meaning
(``UPD`` and ``I0`` in the step-scan file are the worst offenders), so the
chain can NOT be inferred from field names.  Every format declares
``counting_chain``; that is the only thing to branch on.

Reference: ``bits_usaxs/docs/FX4_data_formats.md``.

Public API
----------
detect_counting_chain(h5obj)  -> 'FX4' or 'scaler'
is_fx4(h5obj)                 -> bool
warn_ring_overflows(...)      -> log a warning when FX4 dropped samples
as_scalar(value)              -> unwrap 1-element arrays / decode bytes
current_sigma(...)            -> fly-scan interval uncertainty (noise model)
add_relative_floor(I, E)      -> final relative error floor
lookup(group, name, default)  -> tolerant scalar read from an h5py group
"""

import logging

import numpy as np

# --- chain names ------------------------------------------------------------
CHAIN_FX4 = "FX4"
CHAIN_SCALER = "scaler"

# Where ``counting_chain`` lives, per format.  Checked in this order; the
# first hit wins.  Entries are (path, attribute-name-or-None).
#
# NOTE on the fly scan: FX4_data_formats.md documents the marker as a dataset
# at /entry/flyScan/counting_chain, but saveFlyData.xml actually writes it as
# an ATTRIBUTE of /entry/program_name (together with config_version).  Both
# are checked so either spelling is recognised.
_CHAIN_LOCATIONS = (
    ("/entry/flyScan/counting_chain", None),            # fly scan (as documented)
    ("/entry/program_name", "counting_chain"),          # fly scan (as written)
    ("/entry/counting_chain", None),                    # SAXS / WAXS frame
    ("/entry/instrument/bluesky/metadata/counting_chain", None),  # step scan
)

# Relative uncertainty assigned to an FX4 current reading when the electrometer
# did not record a per-point sigma (step scans, and fly scans written without
# upd_sigma/I0_sigma).  The FX4 reports a mean over many samples, so the true
# uncertainty is sigma_sample/sqrt(N) — which is not in the file for those
# formats.  This is a placeholder to be replaced once the FX4's own noise has
# been characterised; it sets the error bars, never the intensities.
FX4_RELATIVE_CURRENT_ERROR = 0.01


# --- FX4 fly-scan noise model ------------------------------------------------
# Measured, not assumed: docs/fx4-flyscan-uncertainties.md has the data behind
# every number here (12, 21, 24 and 28 keV; 1 pA to 4e5 pA; glassy carbon, air
# and NMR-tube blanks, and a very strong ceramic).  Everything below depends on
# the SIGNAL LEVEL only -- never on Q and never on photon energy -- so it holds
# for samples 10x weaker or 1000x stronger than glassy carbon.
#
# The per-PSO-interval variance of a current I (pA) measured for t seconds is
#
#     sigma^2 = upd_sigma^2 / (N * values_per_read)     electronic floor
#             + FX4_SHOT_CHARGE_PC * max(I - dark, 0) / t   shot-like term
#
# with N = total/mean the number of reads in the interval.
#
# * The floor: the electrometer's per-interval spread `upd_sigma` behaves as the
#   spread of N*values_per_read independent raw samples, not N.  Dividing by
#   sqrt(N) alone overstated the weak-signal error by ~sqrt(10).
# * The shot-like term is invisible to `upd_sigma` and dominates from ~1 pA net
#   upward.  Its effective charge per photon came out the same at 12, 21, 24 and
#   28 keV (5-9e-4 pC, central 6.5e-4) even though E/3.65 eV would change by 2.3x
#   over that range, so one energy-independent constant is used.  Diode
#   absorption efficiency does not enter: the term is in measured current.
FX4_SHOT_CHARGE_PC = 6.5e-4

# Smoothing averages w raw points, so it divides the error by sqrt(w); a rebin
# bin of n such points is then only worth max(n/w, 1) independent points.  Both
# are applied in supportFunctions (smooth_r_data / rebin_log_data) for FX4.

# A remainder of ~0.1% of I survives all averaging on very strong signal
# (beam/analyser stability).  Added once, to the final SMR error, after rebin.
FX4_RELATIVE_ERROR_FLOOR = 1e-3

# Signal-derived smoothing range. The FX4 fly scan has no per-point amplifier range (the reading is
#     gain-independent and `upd_lurange` is written once, after the scan), so
#     every point would get the slowest smoothing time.  Derive a pseudo-range
#     from the signal level instead: on the scaler chain the amplifier range
#     WAS a proxy for signal level, and `rwave_smooth_times` was tuned against
#     it, so a signal-derived index reuses those constants self-consistently.
#     Thresholds are on the raw `upd_current`, descending; a point below the
#     last threshold gets FX4_SMOOTHING_RANGE_DEFAULT (the slowest range).
FX4_SIGNAL_DERIVED_SMOOTHING_RANGE = True
FX4_SMOOTHING_RANGE_THRESHOLDS = ((1e6, 0), (12000.0, 1), (800.0, 2), (30.0, 3))
FX4_SMOOTHING_RANGE_DEFAULT = 4


def signal_derived_range_index(upd_current,
                               thresholds=FX4_SMOOTHING_RANGE_THRESHOLDS,
                               default=FX4_SMOOTHING_RANGE_DEFAULT):
    """Pseudo amplifier-range index (0-4) from the FX4 signal level.

    See FX4_SIGNAL_DERIVED_SMOOTHING_RANGE.  Returns float so the array can
    carry NaN the way the scaler chain's masked points do.
    """
    upd = np.asarray(upd_current, dtype=float)
    index = np.full(upd.shape, float(default))
    for level, range_index in sorted(thresholds, key=lambda t: t[0]):
        index[upd > level] = float(range_index)
    return index


def current_sigma(sigma, total, mean, values_per_read, net_current, channel_time):
    """Uncertainty of one FX4 interval mean, in pA (see FX4_SHOT_CHARGE_PC).

    Args:
        sigma: per-interval spread recorded by the electrometer, pA.
        total, mean: recorded total and mean, so N = total/mean reads.
        values_per_read: raw samples behind each read (``values_per_read``).
        net_current: dark-subtracted current, pA; negative values give no
            shot-like contribution.
        channel_time: length of each interval, s.

    Returns:
        Array of uncertainties, pA.  Non-finite entries are left for the caller
        to replace, so it can log how many there were.
    """
    samples = mean_of_samples(total, mean)
    if samples is None:
        samples = np.ones_like(np.asarray(mean, dtype=float))
    vpr = max(float(values_per_read), 1.0)
    floor_sq = np.asarray(sigma, dtype=float) ** 2 / (samples * vpr)
    t = np.asarray(channel_time, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        shot_sq = FX4_SHOT_CHARGE_PC * np.clip(net_current, 0.0, None) / t
    shot_sq = np.where(np.isfinite(shot_sq), shot_sq, 0.0)
    return np.sqrt(floor_sq + shot_sq)


def add_relative_floor(intensity, error, floor=FX4_RELATIVE_ERROR_FLOOR):
    """Return ``sqrt(error^2 + (floor*intensity)^2)`` (FX4_RELATIVE_ERROR_FLOOR)."""
    intensity = np.asarray(intensity, dtype=float)
    error = np.asarray(error, dtype=float)
    return np.sqrt(error ** 2 + (floor * intensity) ** 2)


def as_scalar(value):
    """Unwrap an HDF5 value into a plain Python scalar or str.

    h5py hands back 0-d arrays, 1-element arrays and bytes depending on how
    the writer created the dataset; callers just want the value.
    """
    if isinstance(value, np.ndarray):
        if value.size == 0:
            return None
        value = value.ravel()[0]
    if isinstance(value, (bytes, np.bytes_)):
        return value.decode("utf-8", errors="replace")
    return value


def detect_counting_chain(h5obj):
    """Return ``'FX4'`` or ``'scaler'`` for an open h5py File.

    ``counting_chain`` absent means the old scaler chain — that is the whole
    test, per FX4_data_formats.md §1.  Never branch on ``config_version``:
    the step-scan file's ``program_name@config_version`` is the NeXus
    writer's schema version and did not move with this conversion.
    """
    for path, attr in _CHAIN_LOCATIONS:
        if path not in h5obj:
            continue
        node = h5obj[path]
        if attr is None:
            try:
                raw = node[()]
            except (TypeError, ValueError):
                continue
        else:
            if attr not in node.attrs:
                continue
            raw = node.attrs[attr]
        text = as_scalar(raw)
        if text is None:
            continue
        return CHAIN_FX4 if str(text).strip() == CHAIN_FX4 else CHAIN_SCALER
    return CHAIN_SCALER


def is_fx4(h5obj):
    """True when this file came from the FX4 chain (values in picoamps)."""
    return detect_counting_chain(h5obj) == CHAIN_FX4


def lookup(group, name, default=None):
    """Read a scalar ``name`` from an h5py group, or *default* when absent."""
    if group is None or name not in group:
        return default
    value = as_scalar(group[name][()])
    return default if value is None else value


def lookup_many(groups, name, default=None):
    """Read a scalar ``name`` from the first group that has it.

    The FX4 fly-scan configuration moved several fields out of
    ``/entry/metadata`` and into ``/entry/flyScan``, so the readers try both.
    """
    for group in groups:
        if group is not None and name in group:
            value = as_scalar(group[name][()])
            if value is not None:
                return value
    return default


def warn_ring_overflows(values, filename, what="FX4"):
    """Warn when the FX4 driver's ring buffer overflowed.

    A non-zero count means the oldest samples in an averaging interval were
    discarded, so every mean in the file is biased toward the end of its
    interval.  The data are still readable; the means are not trustworthy.
    """
    for label, value in values.items():
        if value is None:
            continue
        try:
            count = float(as_scalar(value))
        except (TypeError, ValueError):
            continue
        if count:
            logging.warning(
                f"{filename}: {what} {label} = {count:g} (expected 0). "
                "Samples were dropped and the recorded means are biased "
                "toward the end of each interval."
            )


def range_indexed_array(range_index, table, n_points, default=0.0):
    """Expand a per-range lookup *table* to a per-point array.

    Parameters
    ----------
    range_index : array-like or scalar or None
        FX4 range (0-4) at each point.  A scalar is broadcast to every point;
        None yields *default* everywhere.
    table : dict
        Maps int range -> value (for example dark current per range).
    n_points : int
        Length of the output array.
    default : float
        Value used where the range is unknown or missing from *table*.
    """
    out = np.full(n_points, float(default), dtype=float)
    if range_index is None:
        return out
    idx = np.asarray(range_index, dtype=float)
    if idx.ndim == 0:
        idx = np.full(n_points, float(idx))
    elif idx.size < n_points:
        idx = np.pad(idx, (0, n_points - idx.size), constant_values=np.nan)
    else:
        idx = idx[:n_points]
    for i in range(n_points):
        if np.isnan(idx[i]):
            continue
        value = table.get(int(idx[i]))
        if value is not None:
            out[i] = float(value)
    return out


def mean_of_samples(total, mean, fallback=1.0):
    """Number of samples averaged into each FX4 mean: ``N = total / mean``.

    Used for the error of the mean (``sigma/sqrt(N)``) and, in the fly scan,
    for the derived ``channel_time``.  Returns *fallback* where the division
    is undefined, so the result is always safe to take sqrt of.
    """
    if total is None or mean is None:
        return None
    total = np.asarray(total, dtype=float)
    mean = np.asarray(mean, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        samples = np.abs(total / mean)
    samples = np.where(np.isfinite(samples) & (samples >= 1.0), samples, fallback)
    return samples


def ratio_error(numerator, num_error, denominator, den_error):
    """Propagate uncertainty through ``numerator / denominator``.

    Both inputs are currents in pA; the result is the absolute uncertainty of
    the ratio.  Zero or non-finite inputs give a zero contribution rather than
    an inf/NaN that would poison everything downstream.
    """
    numerator = np.asarray(numerator, dtype=float)
    denominator = np.asarray(denominator, dtype=float)
    num_error = np.broadcast_to(np.asarray(num_error, dtype=float), numerator.shape)
    den_error = np.broadcast_to(np.asarray(den_error, dtype=float), denominator.shape)

    with np.errstate(divide="ignore", invalid="ignore"):
        rel_num = np.where(numerator != 0, num_error / numerator, 0.0)
        rel_den = np.where(denominator != 0, den_error / denominator, 0.0)
        ratio = np.where(denominator != 0, numerator / denominator, 0.0)
        error = np.abs(ratio) * np.sqrt(rel_num**2 + rel_den**2)
    return np.where(np.isfinite(error), error, 0.0)


# --- spurious "sliver" points in Ext. trig. fly scans -----------------------
#
# Firmware 26.10.151957 / quadEM R9-8, seen in every fly scan on 2026-12-06:
# a box occasionally closes a point twice at one PSO edge.  The extra point is
# 1-2 samples long (0.2-0.4 ms at ValuesPerRead 20) against real intervals of
# >= ~30 samples, and the interval before it is short by exactly that much.
# The D1 edge counter still reads exactly 2 x NumPulses, so no pulse is extra;
# the boxes do it independently, 0-18 times per 8000 pulses.  Left in, each
# sliver shifts every later point one AR position along (Q too high by a few
# tenths of a percent) and puts UPD and I0 out of step.  Merging the sliver
# back into the point before it restores the interval: the two boxes then
# agree on each interval length to within one sample.
#
# A point is a sliver when it holds fewer than FX4_SLIVER_FRACTION of the
# median sample count of its FX4_SLIVER_WINDOW neighbours.  Relative, so it
# does not need retuning when ValuesPerRead changes.
FX4_SLIVER_FRACTION = 0.25
FX4_SLIVER_WINDOW = 9


def point_sample_counts(total, mean):
    """Exact sample count behind each FX4 point, ``round(|total/mean|)``.

    Unlike :func:`mean_of_samples` there is no fallback: an undefined count
    (mean of exactly zero, NaN) is NaN, so it can never pass for a sliver.
    """
    total = np.asarray(total, dtype=float)
    mean = np.asarray(mean, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        samples = np.rint(np.abs(total / mean))
    return np.where(np.isfinite(samples) & (samples >= 1.0), samples, np.nan)


def find_fx4_slivers(samples, fraction=FX4_SLIVER_FRACTION, window=FX4_SLIVER_WINDOW):
    """Indices of sliver points (see FX4_SLIVER_FRACTION).  NaN never matches."""
    n = np.asarray(samples, dtype=float)
    if n.size < 3:
        return np.array([], dtype=int)
    # Reflect, not edge: edge padding would copy a sliver at either end of the
    # series into its own window and make it the local median.
    half = min(window // 2, n.size - 1)
    padded = np.pad(n, half, mode="reflect")
    windows = np.lib.stride_tricks.sliding_window_view(padded, 2 * half + 1)
    with np.errstate(invalid="ignore"):
        local = np.nanmedian(windows, axis=1)
        is_sliver = np.isfinite(n) & np.isfinite(local) & (n < fraction * local)
    return np.flatnonzero(is_sliver)


def merge_fx4_slivers(mean, total, sigma=None, extra=None, slivers=None):
    """Fold each sliver point into its neighbour; return the repaired arrays.

    The sliver goes into the point before it (index 0 into the point after).
    Totals and sample counts add; the mean is total / count; *sigma*, the
    per-sample spread, is pooled (population variance of the union).  Arrays
    in *extra* (e.g. ``channel_time``) are additive and are summed.

    Args:
        mean, total: one box's ``*_current`` and ``*_total``.
        sigma: that box's ``*_sigma``, or None.
        extra: dict of further additive arrays, or None.  Only those as long
            as *mean* are merged; the rest come back unchanged.
        slivers: indices to merge; found with :func:`find_fx4_slivers` if None.

    Returns:
        (mean, total, sigma, extra, n_merged), arrays shortened by n_merged.
    """
    mean = np.asarray(mean, dtype=float).copy()
    total = np.asarray(total, dtype=float).copy()
    n = point_sample_counts(total, mean)
    if slivers is None:
        slivers = find_fx4_slivers(n)
    extra = {k: np.asarray(v, dtype=float).copy() for k, v in (extra or {}).items()}
    if len(slivers) == 0 or len(mean) < 2:
        sig = None if sigma is None else np.asarray(sigma, dtype=float)
        return mean, total, sig, extra, 0

    sig = None if sigma is None else np.asarray(sigma, dtype=float).copy()
    n = np.where(np.isfinite(n), n, 1.0)
    # Arrays not aligned with the means are returned untouched; the caller
    # re-derives them (e.g. channel_time from the merged totals).
    aligned = {k: v for k, v in extra.items() if len(v) == len(mean)}
    keep = np.ones(len(mean), dtype=bool)
    # Descending, so a run of slivers collapses step by step into its anchor.
    for i in sorted((int(s) for s in slivers), reverse=True):
        j = i - 1 if i > 0 else 1
        while j < len(mean) - 1 and not keep[j]:   # only reachable for i == 0
            j += 1
        n_i, n_j = n[i], n[j]
        n_new = n_i + n_j
        total_new = total[i] + total[j]
        mean_new = total_new / n_new
        if sig is not None:
            second = (n_i * (sig[i] ** 2 + mean[i] ** 2)
                      + n_j * (sig[j] ** 2 + mean[j] ** 2)) / n_new
            sig[j] = np.sqrt(max(second - mean_new ** 2, 0.0))
        mean[j], total[j], n[j] = mean_new, total_new, n_new
        for arr in aligned.values():
            arr[j] += arr[i]
        keep[i] = False

    extra.update({k: arr[keep] for k, arr in aligned.items()})
    return (mean[keep], total[keep], None if sig is None else sig[keep],
            extra, int((~keep).sum()))
