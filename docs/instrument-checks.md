# Instrument checks (`matilda-instrument`)

Read-only status checks of the 12-ID-E USAXS instrument: beam, energy, flux,
a front-to-back fitness report, and good/bad verdicts of recent tune scans.
They read EPICS PVs (and Tiled for tunes) and never write anything — not to
EPICS and not to files. Ported from aievaluator, which is being retired; the
design and decisions are in [`plans/instrument_checks.md`](../plans/instrument_checks.md).

## Install

```bash
pip install -e ".[epics]"          # pyepics; on conda: conda install -c conda-forge pyepics
matilda-instrument doctor          # what works: definition, pyepics, Channel Access, Tiled
```

The daemon does not need this extra; nothing on the reduction path imports
`matilda.instrument`.

## Channel Access setup

pyepics finds IOCs through the standard Channel Access environment. On the
beamline machines this is already set. On a laptop that reaches the APS
network (on site or over VPN) through a CA gateway, point it at the gateway:

```bash
# ~/.zshrc (macOS) or ~/.bashrc (Linux)
export EPICS_CA_AUTO_ADDR_LIST=NO
export EPICS_CA_ADDR_LIST="10.54.122.102:16661 10.54.122.63:16661"
```

`EPICS_CA_AUTO_ADDR_LIST=NO` stops broadcasts on the local network;
`host:port` entries are searched in addition to each other, first answer
wins, so a second (backup) gateway can be listed. Open a new terminal (or
`source ~/.zshrc`) and run `matilda-instrument doctor`; the
`channel_access` line shows the ring current when it works.

Note: a plain TCP probe of the gateway port (`nc -vz host 16661`) is refused
even when Channel Access works (the search goes over UDP), so use `doctor`
or `python -c "import epics; print(epics.caget('XFD:srCurrent', timeout=5))"`.

Programs not started from a shell (an MCP server started by Claude Desktop
or AIDA, an app from the Dock) do not read `~/.zshrc`; give them the two
variables in their own configuration, e.g. the `env` block of an MCP server
entry.

## Commands

```bash
matilda-instrument check                     # all components, one line per finding
matilda-instrument check --group beam        # beam | energy | flux | all
matilda-instrument check --components ring,flux
matilda-instrument fitness > status.md       # Markdown report on stdout
matilda-instrument tunes --hours 6           # verdicts of recent tune/find scans
matilda-instrument check --json              # any command: machine-readable output
python -m matilda.instrument ...             # same, without the console script
```

Exit status: **0** ok, **1** a problem was found, **2** could not check (PVs
or Tiled unreachable, bad arguments, unusable definition). `doctor` exits 0
when everything works, else 1.

## What is checked

Front to back, in report order. Groups: **beam** = ring, A-shutter,
E-shutter; **energy** = undulator, mirror, monochromator; **flux** = flux;
**all** = everything (the fitness report). Limits are the packaged values;
see [the definition file](#the-instrument-definition) to change them.

| Component | Items | Problem when |
|---|---|---|
| APS storage ring | current | below 1 mA |
| Undulator | setpoint (info), offset from mono, harmonic | offset outside −5 … +100 eV; harmonic not 1 below 11 keV, 3 below 25 keV, 3 or 5 above |
| A-shutter | enable, beam ready | not 1 (enabled but closed mentions a possible EPS problem) |
| White-beam slits | centers, size | center beyond ±0.4 mm; H outside 0.4–0.8 mm, V outside 0.4–0.9 mm |
| Mirror | stripe from table Y | Si (\|Y\| < 3 mm) above 12 keV, or Pt / Rh at or below 12 keV |
| Monochromator | energy | not readable only |
| Slit 3 | opening from the four blades | below 2 × 2 mm |
| E-hutch shutter | beam ready | not 1 |
| Upstream flux | diode counts normalised to 200 nA/V (SR570 gain decoded) | below 5 000 counts/s (below 500: "near zero"); thresholds are placeholders, not energy-calibrated |
| USAXS beam-defining slits | centers (info), size | below 0.2 or above 1.7 mm |
| Guard slits | X position, size | X outside 12–16 mm while not out of beam (< −100 mm) or at alignment (\|X\| < 5 mm), both **info**; size outside 1–2 mm |
| Hutch | temperature, beam in hutch | never (info) |

Each finding has a status: **ok**, **problem** (an instrument finding),
**info** (reported, not judged) or **unreadable** (PV not connected, no
value, undecodable). The overall status is *problem* if any finding is a
problem, else *unreachable* if any is unreadable, else *ok*. A dead IOC or a
missing Channel Access route is therefore never reported as "beam down".

## The instrument definition

PV names and every threshold live in the packaged
`matilda/instrument/usaxs_12ide.json`. To change values, write an **override
file** containing only what differs:

* `~/.matilda/instrument.json`, or
* the file named by `MATILDA_INSTRUMENT`, or
* `--definition FILE` on the command line.

```json
{
  "_about": "12-ID-E local changes; keys starting with _ are comments",
  "rules": {"guard_slits": {"collect_max_mm": 16.5}, "flux": {"low_flux": 8000}}
}
```

The override is merged over the packaged values (lists are replaced whole).
Unknown keys and values of the wrong type are logged and ignored; Matilda
never writes this file. `matilda-instrument doctor` lists what the override
changed and what it ignored.

## Python

```python
from matilda.instrument import check, render_markdown

result = check("energy")             # StatusResult
result.status                        # 'ok' | 'problem' | 'unreachable'
for f in result.findings:            # Finding(component, item, status, message, value, limits, pvs)
    print(f.status, f.message, f.limits)
text = render_markdown(result)       # the report text; saving it is up to you
result.to_dict()                     # plain JSON

from matilda.instrument.tunes import tune_verdicts
tune_verdicts(["tune_ar"], hours=6)  # list of dicts: center, FWHM, SNR, verdict, ...
```

Adding a component: PV entries and rule parameters in `usaxs_12ide.json`,
one rule function in `matilda/instrument/rules.py`, one line in
`COMPONENTS` (`matilda/instrument/status.py`), a test in
`tests/test_instrument.py`.

## Instrument reference

Background moved from aievaluator: [beamline overview](instrument/beamline-overview.md),
[PV reference](instrument/epics-pvs.md), [USAXS parameter PVs](instrument/usaxs-parameters-reference.md),
[status guide](instrument/usaxs-instrument-status.md). The AI-agent digest of
these is [`matilda/skills/usaxs-instrument.md`](../matilda/skills/usaxs-instrument.md).

## Differences from aievaluator

* One implementation: the beam / energy / flux checks are subsets of the
  fitness report (aievaluator had two copies that disagreed).
* Undulator offset window −5 … +100 eV everywhere (aievaluator's
  `check-energy` used 0 … 100).
* Guard slits out of beam or at the alignment position and the hutch items
  are *info*, not failures.
* Unreachable PVs give *unreachable*, not *problem*.
* No Obsidian report writing and no generic `read-pvs` (use `epics-mcp`).
* Verified side by side on the live instrument (2026-12-18): identical
  verdicts on all 12 components.
