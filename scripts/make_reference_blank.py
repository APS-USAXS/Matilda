"""Make a reference blank for the USAXS scattering simulator from a raw blank scan.

    python scripts/make_reference_blank.py /data/.../HeaterBlank_0060.h5 \\
        --id usaxs_21keV_Si220 --notes "USAXS fly scan, 21 keV, Si 220, 2026-12 setup"

writes ``matilda/simulate/reference_blanks/<id>.json`` (or ``--out``). The JSON
holds the blank curve, the calibration constant K, slit length, energy, the
dose inputs (flux, beam size, exposure) and where and when the blank was
measured; the simulator shows that date so a stale blank is easy to spot.
Replace the reference blanks whenever instrument performance changes
(plans/scattering_simulator.md D4).

Large curves are decimated, not averaged: every point of a USAXS blank's
rocking-curve region (|Q| below 5× the FWHM in Q) is kept, the rest are picked
evenly in log Q up to ``--max-points``. Each kept point keeps its own
uncertainty, so the simulator's error estimate is unchanged. K, the peak
height and FWHM come from the full blank.

Reads the scan read-only; needs pyFAI for SAXS/WAXS blanks.
"""

from __future__ import annotations

import argparse
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

from matilda.simulate.instrument_blank import (  # noqa: E402
    PACKAGED_REFERENCE_DIR,
    InstrumentBlank,
    blank_from_scan_file,
)


def decimate(blank: InstrumentBlank, max_points: int) -> InstrumentBlank:
    """Keep the rocking-curve region whole, pick the rest evenly in log Q."""
    Q = blank.Q
    if Q.size <= max_points:
        return blank
    keep = np.zeros(Q.size, dtype=bool)
    if blank.is_usaxs and blank.fwhm_deg:
        q_fwhm = 4 * np.pi * np.sin(np.radians(blank.fwhm_deg) / 2) / blank.wavelength
        keep |= np.abs(Q) <= 5 * q_fwhm
    rest = np.flatnonzero(~keep & (Q > 0))
    n_rest = max(max_points - int(keep.sum()), 10)
    if rest.size > n_rest:
        targets = np.geomspace(Q[rest[0]], Q[rest[-1]], n_rest)
        rest = rest[np.unique(np.clip(np.searchsorted(Q[rest], targets), 0, rest.size - 1))]
    keep[rest] = True
    blank.Q, blank.intensity, blank.error = Q[keep], blank.intensity[keep], blank.error[keep]
    return blank


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("scan", help="raw blank scan file (USAXS fly/step, SAXS or WAXS)")
    ap.add_argument("--id", required=True,
                    help="reference id = file name, e.g. usaxs_21keV_Si220")
    ap.add_argument("--notes", default="", help="what setup this blank represents")
    ap.add_argument("--out", help=f"output folder (default {PACKAGED_REFERENCE_DIR})")
    ap.add_argument("--max-points", type=int, default=600)
    args = ap.parse_args(argv)

    blank = decimate(blank_from_scan_file(args.scan), args.max_points)
    blank.notes = args.notes
    blank.source = os.path.basename(args.scan)     # no local paths in a shipped file
    blank.source_kind = "reference"
    out_dir = args.out or str(PACKAGED_REFERENCE_DIR)
    os.makedirs(out_dir, exist_ok=True)
    path = os.path.join(out_dir, f"{args.id}.json")
    blank.to_json(path)
    d = blank.describe()
    print(f"{path}: {d['technique']} {d['energy_keV']} keV, dQl {d['slit_length']}, "
          f"{blank.Q.size} points, measured {d['date']}, {os.path.getsize(path) / 1024:.0f} kB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
