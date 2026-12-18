"""``matilda-instrument``: instrument checks from the command line.

Subcommands::

    matilda-instrument check   [--group beam|energy|flux|all | --components a,b] [--json]
    matilda-instrument fitness [--json]          # Markdown report on stdout
    matilda-instrument tunes   [--plans p1,p2] [--hours H] [--limit N] [--json]
    matilda-instrument doctor  [--json]

``--definition FILE`` (check, fitness, doctor) uses that override file instead
of ``MATILDA_INSTRUMENT`` / ``~/.matilda/instrument.json``.

Exit status, as aievaluator's: 0 ok, 1 problem found, 2 could not check
(PVs or Tiled unreachable, bad arguments, unusable definition). ``doctor``
exits 0 when everything it tests works, else 1.

Also runnable without installing the script: ``python -m matilda.instrument``.
"""

from __future__ import annotations

import argparse
import json
import logging
import os
import sys

from .definition import DefinitionError, load_definition
from .findings import INFO, OK, OVERALL_OK, OVERALL_PROBLEM, PROBLEM, UNREADABLE
from .report import render_markdown
from .status import BY_NAME, GROUPS, check

EXIT_OK, EXIT_PROBLEM, EXIT_UNCHECKED = 0, 1, 2

_SYMBOL = {OK: "✓", PROBLEM: "✗", INFO: "·", UNREADABLE: "?"}


def _exit_for(status: str) -> int:
    return {OVERALL_OK: EXIT_OK, OVERALL_PROBLEM: EXIT_PROBLEM}.get(status, EXIT_UNCHECKED)


def _print_json(data) -> None:
    print(json.dumps(data, indent=2, default=str))


def _cmd_check(args, group: str | None = None) -> int:
    definition = load_definition(args.definition)
    components = args.components.split(",") if getattr(args, "components", None) else None
    result = check(group or args.group, components=components, definition=definition)
    if args.json:
        _print_json(result.to_dict())
    elif group == "all":
        sys.stdout.write(render_markdown(result))
    else:
        print(f"USAXS instrument status ({result.group}): {result.status.upper()}")
        for f in result.findings:
            print(f"  {_SYMBOL[f.status]} {f.component:<12} {f.item:<17} {f.message}")
    return _exit_for(result.status)


def _cmd_tunes(args) -> int:
    from ..tiled_client import TiledError
    from .tunes import tune_verdicts
    plans = args.plans.split(",") if args.plans else None
    try:
        rows = tune_verdicts(plans, hours=args.hours, limit=args.limit)
    except TiledError as exc:
        print(f"Tiled not usable: {exc}", file=sys.stderr)
        return EXIT_UNCHECKED
    if args.json:
        _print_json(rows)
    else:
        print(f"{len(rows)} tune/find scans in the last {args.hours:g} h (newest first)")
        for row in rows:
            center = "" if row.get("center") is None else f"center {row['center']:.6g}"
            fwhm = "" if row.get("fwhm") is None else f"FWHM {row['fwhm']:.3g}"
            reason = f"  ({row['verdict_reason']})" if row.get("verdict_reason") else ""
            print(f"  {row['plan']:<10} #{row['scan_id']!s:<6} {row['time'] or '?':<19} "
                  f"{row['verdict']:<7} {center:<20} {fwhm:<12}{reason}")
    return EXIT_PROBLEM if any(r["verdict"] == "bad" for r in rows) else EXIT_OK


def doctor(definition_path: str | None = None) -> list[dict]:
    """What works and what does not: definition, pyepics, Channel Access, Tiled."""
    items = []
    try:
        definition = load_definition(definition_path)
    except DefinitionError as exc:
        return [{"name": "definition", "ok": False, "detail": str(exc)}]
    detail = "packaged usaxs_12ide.json"
    if definition.override_path:
        changed = ", ".join(definition.overridden) or "nothing"
        detail += f" + override {definition.override_path} (changes: {changed})"
    if definition.warnings:
        detail += "; ignored: " + "; ".join(definition.warnings)
    items.append({"name": "definition", "ok": not definition.warnings, "detail": detail})

    ca_env = {k: os.environ.get(k, "") for k in ("EPICS_CA_ADDR_LIST", "EPICS_CA_AUTO_ADDR_LIST")}
    items.append({"name": "ca_environment", "ok": True,
                  "detail": ", ".join(f"{k}={v!r}" for k, v in ca_env.items())})
    try:
        import epics  # noqa: F401
        pyepics_ok = True
        items.append({"name": "pyepics", "ok": True, "detail": "importable"})
    except ImportError:
        pyepics_ok = False
        items.append({"name": "pyepics", "ok": False,
                      "detail": "not installed: pip install 'matilda[epics]'"})
    if pyepics_ok:
        from .epics_io import EpicsIO
        io = EpicsIO(timeout=definition.ca_timeout_s)
        reading = io.read(definition.pv("ring_current"))
        io.close()
        items.append({"name": "channel_access", "ok": reading["connected"],
                      "detail": (f"{reading['pv']} = {reading['value']}" if reading["connected"]
                                 else f"{reading['pv']}: {reading['error']}")})
    try:
        from ..tiled_client import TiledClient, TiledError
        client = TiledClient.from_config()
        try:
            client.server_info()
            items.append({"name": "tiled", "ok": True, "detail": f"{client!r} reachable"})
        except TiledError as exc:
            items.append({"name": "tiled", "ok": False, "detail": f"{client!r}: {exc}"})
    except Exception as exc:  # noqa: BLE001 - doctor reports, never crashes
        items.append({"name": "tiled", "ok": False, "detail": str(exc)})
    return items


def _cmd_doctor(args) -> int:
    items = doctor(args.definition)
    if args.json:
        _print_json(items)
    else:
        for item in items:
            print(f"  {'✓' if item['ok'] else '✗'} {item['name']:<15} {item['detail']}")
    return EXIT_OK if all(i["ok"] for i in items) else EXIT_PROBLEM


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="matilda-instrument",
        description="USAXS (12-ID-E) instrument checks: beam, energy, flux, fitness report, "
                    "tune verdicts.")
    sub = parser.add_subparsers(dest="command", required=True)

    def common(p, definition=True):
        p.add_argument("--json", action="store_true", help="machine-readable output")
        if definition:
            p.add_argument("--definition", metavar="FILE", default=None,
                           help="instrument override file (default: MATILDA_INSTRUMENT or "
                                "~/.matilda/instrument.json)")

    p = sub.add_parser("check", help="check a group of components (default: all)")
    p.add_argument("--group", choices=list(GROUPS), default="all")
    p.add_argument("--components", metavar="A,B",
                   help=f"explicit components instead of a group: {', '.join(BY_NAME)}")
    common(p)
    p.set_defaults(func=_cmd_check)

    p = sub.add_parser("fitness", help="the full front-to-back report, Markdown on stdout")
    common(p)
    p.set_defaults(func=lambda a: _cmd_check(a, group="all"))

    p = sub.add_parser("tunes", help="good/bad verdicts of recent tune and find scans")
    p.add_argument("--plans", metavar="P1,P2", help="plan names (default: all tune/find plans)")
    p.add_argument("--hours", type=float, default=24.0, help="how far back (default 24)")
    p.add_argument("--limit", type=int, default=20, help="most scans (default 20)")
    common(p, definition=False)
    p.set_defaults(func=_cmd_tunes)

    p = sub.add_parser("doctor", help="what works: definition, pyepics, Channel Access, Tiled")
    common(p)
    p.set_defaults(func=_cmd_doctor)
    return parser


def main(argv: list[str] | None = None) -> int:
    logging.basicConfig(level=logging.WARNING, format="%(levelname)s: %(message)s",
                        stream=sys.stderr)
    args = build_parser().parse_args(argv)
    try:
        return args.func(args)
    except (ValueError, DefinitionError) as exc:
        print(f"matilda-instrument: {exc}", file=sys.stderr)
        return EXIT_UNCHECKED


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
