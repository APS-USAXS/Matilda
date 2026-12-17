"""Record small Tiled responses as test fixtures for the scan viewer core.

Dev helper, not part of the installed package.  It reads from a live Tiled
server (read-only) and writes JSON files into ``TestData/tiled/``, so the
tests of ``matilda.tiled_client`` / ``matilda.scan_data`` /
``matilda.scan_analysis`` run without a server (CLAUDE.md: tests must not
need Tiled).  See PLAN-scan-viewer.md, Phase 0.

Every response is stored exactly as the server sent it, apart from
``server_info.json``, where the long ``formats`` / ``aliases`` tables are
dropped.  Data requests are field-selected, so the whole set stays small.

Usage::

    python scripts/record_tiled_fixtures.py
    python scripts/record_tiled_fixtures.py --url http://host:8000 --catalog usaxs_MongoDB

Re-recording replaces the files; the tests then need updating only if the
server's response format changed, which is exactly what they should catch.
"""

import argparse
import datetime
import json
import sys
from pathlib import Path

import requests

DEFAULT_URL = "http://usaxscontrol.xray.aps.anl.gov:8000"
DEFAULT_CATALOG = "usaxs_MongoDB"
DEFAULT_OUT = Path(__file__).resolve().parent.parent / "TestData" / "tiled"

# plan -> (x field, y field, baseline fields recorded with it).
# The baseline holds the X-ray energy and, where the tune stores one, the
# position the tune moved to (written after the run, so it shows up in the
# baseline of the NEXT run of the same plan).  tune_a2rp stores none.
ENERGY = "monochromator_dcm_energy"
PLANS = {
    "tune_ar": ("a_stage_r", "UPD", [ENERGY, "terms_USAXS_center_AR"]),
    "tune_mr": ("m_stage_r", "I0", [ENERGY, "terms_USAXS_center_MR"]),
    "tune_a2rp": ("a_stage_r2p", "UPD", [ENERGY]),
    "tune_dx": ("d_stage_x", "UPD", [ENERGY, "terms_USAXS_DX0"]),
    "tune_dy": ("d_stage_y", "UPD", [ENERGY, "terms_SAXS_dy_in"]),
    "find_ar": ("a_stage_r", "UPD", [ENERGY, "terms_USAXS_center_AR"]),
    "find_mr": ("m_stage_r", "I0", [ENERGY, "terms_USAXS_center_MR"]),
    "find_a2rp": ("a_stage_r2p", "UPD", [ENERGY]),
}
# Consecutive runs (same plan) for the centroid-vs-stored-center validation.
CONSECUTIVE = {"tune_ar": 3, "tune_mr": 3}

SELECT_MD = (
    "{plan_name:start.plan_name,time:start.time,scan_id:start.scan_id,"
    "uid:start.uid,motors:start.motors,detectors:start.detectors,"
    "hints:start.hints,num_points:start.num_points,"
    "exit_status:stop.exit_status}"
)


class Recorder:
    """Small wrapper around one requests.Session and the output folder."""

    def __init__(self, url, catalog, out):
        self.api = url.rstrip("/") + "/api/v1"
        self.catalog = catalog
        self.out = Path(out)
        self.session = requests.Session()
        self.manifest = {
            "recorded": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
            "catalog": catalog,
            "select_metadata": SELECT_MD,
            "plans": {p: {"x": x, "y": y, "baseline": b} for p, (x, y, b) in PLANS.items()},
            "files": {},
            "runs": [],
        }

    def get(self, path, params):
        r = self.session.get(f"{self.api}/{path}", params=params, timeout=60)
        return r

    def save(self, name, payload, note):
        path = self.out / name
        path.write_text(json.dumps(payload, indent=1, sort_keys=False) + "\n")
        self.manifest["files"][name] = note
        print(f"  wrote {name:45s} {path.stat().st_size:7d} B  {note}")

    def search(self, plans, limit, offset=0):
        params = {
            "page[limit]": limit,
            "page[offset]": offset,
            "sort": "-time",
            "fields": "metadata",
            "omit_links": "true",
            "select_metadata": SELECT_MD,
            "filter[in][condition][key]": "plan_name",
            "filter[in][condition][value]": json.dumps(list(plans)),
        }
        r = self.get(f"search/{self.catalog}", params)
        r.raise_for_status()
        return r.json()

    def stream(self, uid, stream, fields):
        params = [("format", "json")] + [("field", f) for f in fields]
        return self.get(f"node/full/{self.catalog}/{uid}/{stream}/data", params)


def _md(entry):
    """The selected metadata of one search entry (plain or 'selected'-wrapped)."""
    md = entry["attributes"]["metadata"]
    return md.get("selected", md)


def record(rec):
    rec.out.mkdir(parents=True, exist_ok=True)

    print("server info")
    info = rec.get("", {}).json()
    info = {k: v for k, v in info.items() if k not in ("formats", "aliases")}
    rec.save("server_info.json", info, "GET /api/v1/ without formats/aliases")
    rec.manifest["library_version"] = info.get("library_version")

    print("search: all tune and find plans, newest 20")
    rec.save("search_tunes.json", rec.search(PLANS, 20),
             "filter[in] plan_name over all tune/find plans, limit 20, select_metadata")

    print("choosing runs")
    chosen = []          # (role, entry)
    for plan in PLANS:
        n = CONSECUTIVE.get(plan, 1)
        entries = [e for e in rec.search([plan], 10)["data"]
                   if _md(e).get("exit_status") == "success"][:n]
        if len(entries) < n:
            print(f"  WARNING: only {len(entries)} successful {plan} runs found")
        role = "consecutive" if n > 1 else "single"
        chosen += [(role, e) for e in entries]

    # Newest failed or aborted run.  The server ignores filters on stop-document
    # fields (exit_status), so look client-side through recent pages.
    failed = None
    for offset in range(0, 5000, 250):
        page = rec.search(PLANS, 250, offset)["data"]
        failed = next((e for e in page if _md(e).get("exit_status") != "success"), None)
        if failed is not None or len(page) < 250:
            break
    if failed is None:
        print("  WARNING: no failed run found in the last 5000 tune/find runs")
    else:
        chosen.append(("failed", failed))

    print("primary and baseline data")
    for role, entry in chosen:
        md = _md(entry)
        uid, plan, scan_id = entry["id"], md["plan_name"], md.get("scan_id")
        x, y, base_fields = PLANS[plan]
        stem = f"{plan}_{scan_id}"
        run = {"uid": uid, "plan_name": plan, "scan_id": scan_id, "time": md.get("time"),
               "exit_status": md.get("exit_status"), "role": role, "metadata": md}
        r = rec.stream(uid, "primary", [x, y])
        if r.ok:
            rec.save(f"primary_{stem}.json", r.json(), f"primary, fields {x}, {y}")
            run["primary"] = f"primary_{stem}.json"
        else:
            rec.save(f"primary_{stem}_error.json", {"status": r.status_code, "body": r.text},
                     f"primary request failed (HTTP {r.status_code})")
            run["primary_error"] = f"primary_{stem}_error.json"
        r = rec.stream(uid, "baseline", base_fields)
        if r.ok:
            rec.save(f"baseline_{stem}.json", r.json(), f"baseline, fields {', '.join(base_fields)}")
            run["baseline"] = f"baseline_{stem}.json"
        else:
            print(f"  WARNING: baseline of {stem} failed: HTTP {r.status_code} {r.text[:100]}")
        rec.manifest["runs"].append(run)

    # Fallback inputs for fetch_scan: what a missing field returns, and the
    # cheap column listing used to recover from it.
    print("error and column-listing responses")
    first = next(run for run in rec.manifest["runs"] if "primary" in run)
    x, y, _ = PLANS[first["plan_name"]]
    r = rec.stream(first["uid"], "primary", [y, "no_such_field"])
    rec.save("error_no_such_field.json",
             {"request_fields": [y, "no_such_field"], "status": r.status_code, "body": r.json()},
             "primary request with one missing field (expect HTTP 400)")
    r = rec.get(f"search/{rec.catalog}/{first['uid']}/primary/data",
                {"fields": "", "omit_links": "true", "page[limit]": 300})
    r.raise_for_status()
    rec.save(f"primary_keys_{first['plan_name']}_{first['scan_id']}.json", r.json(),
             "column listing: search on the primary/data node, fields= omit_links=true")

    (rec.out / "manifest.json").write_text(json.dumps(rec.manifest, indent=1) + "\n")
    total = sum(p.stat().st_size for p in rec.out.glob("*.json"))
    print(f"manifest.json written; {len(list(rec.out.glob('*.json')))} files, {total} B total")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--url", default=DEFAULT_URL, help="Tiled server base URL")
    parser.add_argument("--catalog", default=DEFAULT_CATALOG, help="Tiled catalog")
    parser.add_argument("--out", default=str(DEFAULT_OUT), help="output folder")
    args = parser.parse_args(argv)
    try:
        record(Recorder(args.url, args.catalog, args.out))
    except requests.RequestException as exc:
        print(f"Tiled request failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
