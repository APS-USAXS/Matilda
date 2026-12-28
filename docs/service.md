# Matilda — Beamline Service Guide

This document covers installing and operating the Matilda headless daemon
on the beamline control server `usaxscontrol.xray.aps.anl.gov`.

End users who only need the desktop GUI tools should see
[installation.md](installation.md) instead.

---

## What the daemon does

The `matilda` daemon runs as a systemd user service. In each polling cycle (5 s sleep between cycles) it:

1. Queries the Tiled server for new scan data.
2. Reduces any new files to calibrated 1-D I(Q) curves.
3. Optionally runs pynika to recalibrate detector geometry
   (triggered by `AgBehenateLaB6` filenames).
4. Optionally runs pyirena for automatic model fitting and USAXS+SAXS
   data merging (configured per-folder with JSON files).
5. Saves JPEG summary plots to a web-visible directory for live monitoring.

For the pynika and pyirena scripting details see [operations.md](operations.md).

---

## Install (server)

```bash
# Conda paths on the beamline server
# conda:           /APSshare/miniconda/x86_64/bin/conda
# Environment:     /home/beams/USAXS/.conda/envs/matilda

# Build the environment from scratch
cd /home/beams/USAXS/Apps/Matilda
/APSshare/miniconda/x86_64/bin/conda env create -f environment.yml

# Activate and install Matilda (headless — no GUI extras needed)
conda activate matilda
pip install -e .

# Update an existing environment
conda env update -f environment.yml --prune
pip install -e .
```

Since the radiation dose was added (docs/radiation-dose.md), Matilda needs
`xraydb` (pure Python, bundled SQLite; needs `sqlalchemy`). `conda env update`
or `pip install -e .` installs it. Check it before restarting the service
after that update:

```bash
python -c "import xraydb; print(xraydb.__version__)"
```

Without xraydb the daemon still runs and reduces; the dose then falls back to
the tiers that need no X-ray tables, and `dose_warnings` says so.

---

## Install the systemd service (one-time)

```bash
# Copy the unit file to the systemd user config directory
cp /home/beams/USAXS/Apps/Matilda/matilda_server.service \
   ~/.config/systemd/user/matilda_server.service

# Tell systemd to read the new file
systemctl --user daemon-reload

# Enable the service to start automatically at login / after reboot
systemctl --user enable matilda_server
```

### Allow the service to survive logout (one-time, requires admin)

By default a user service stops when the user logs out.
To keep Matilda running continuously:

```bash
# An administrator must run this once for the USAXS user
sudo loginctl enable-linger USAXS

# Verify
loginctl show-user $USER --property=Linger
```

---

## Daily operations

| Action | Command |
|---|---|
| Start | `systemctl --user start matilda_server` |
| Stop | `systemctl --user stop matilda_server` |
| Restart | `systemctl --user restart matilda_server` |
| Status | `systemctl --user status matilda_server` |
| Follow live logs | `journalctl --user -q -f -u matilda_server` |
| Reload unit file after editing | `systemctl --user daemon-reload` |
| Enable auto-start | `systemctl --user enable matilda_server` |
| Disable auto-start | `systemctl --user disable matilda_server` |

---

## Running from the command line (one-off)

All of the following must be run from the repo root with the `matilda`
conda environment active.

```bash
cd /home/beams/USAXS/Apps/Matilda
conda activate matilda

# Option 1 — installed console script (preferred)
matilda

# Option 2 — module invocation (no install beyond pip install -e . needed)
python -m matilda.matilda
```

> **Note:** The old direct-script launch (`python matilda/matilda.py`) no
> longer works because imports are now relative. Use one of the two forms above.

Stop with **Ctrl-C** (KeyboardInterrupt is caught and logged cleanly).

---

## Log files

Matilda writes a rotating log file. The location is controlled by the
`MATILDA_LOG_DIR` environment variable.

| Environment | Log path |
|---|---|
| Beamline service | `/share1/log/matilda/matilda.log` |
| Dev machine (default) | `~/.local/share/matilda/log/matilda.log` |
| Custom | `export MATILDA_LOG_DIR=/your/path` before launching |

The rotating log keeps **4 files × 1 MB = 4 MB maximum** on disk.

```bash
# Tail the live log on the beamline server
tail -f /share1/log/matilda/matilda.log

# Or via journalctl (captures stdout/stderr from the service)
journalctl --user -q -f -u matilda_server
```

---

## Configuration

Site settings are in `~/.matilda/config.json`, which belongs to the account
that runs the service. These settings are the web-plot folder, the conda and
environment paths, the Tiled server and catalog, and the look-back windows.
The daemon writes the file with the built-in defaults on first start; those
defaults are the 12-ID-E values. Edit the file and restart the service for a
change to take effect. Without the file, the defaults apply.

Full key list and behaviour: [configuration.md](configuration.md).
`python -m matilda.config` prints the values in force.

---

## serv_matilda.sh

The service launch script:

1. Sources the conda shell integration.
2. Activates the `matilda` conda environment.
3. Sets `MATILDA_LOG_DIR` and launches the polling loop.

```bash
#!/bin/bash
source /APSshare/miniconda/x86_64/etc/profile.d/conda.sh
conda activate matilda
export MATILDA_LOG_DIR=/share1/log/matilda
cd /home/beams/USAXS/Apps/Matilda
exec python -m matilda.matilda
```

`exec` replaces the shell so systemd tracks the correct PID and
`SIGTERM` reaches Python directly on `systemctl stop`.

---

## matilda_server.service — key settings

```ini
[Unit]
ConditionHost=usaxscontrol.xray.aps.anl.gov   # only starts on this host

[Service]
Restart=on-failure       # auto-restart if the process crashes
RestartSec=120           # wait 2 minutes before restarting
StartLimitBurst=5        # max 5 restarts within StartLimitInterval
StartLimitInterval=600   # … within 10 minutes, then give up
TimeoutStopSec=30        # kill after 30 s if it doesn't stop cleanly
```

The unit file lives at `~/.config/systemd/user/matilda_server.service`.
The source copy in the repo is `matilda_server.service` at the repo root.

---

## Troubleshooting

### Service will not start

```bash
systemctl --user status matilda_server
journalctl --user -xe -u matilda_server
```

Common causes:
- `matilda` conda environment not found — run `pip install -e .` inside the env.
- `MATILDA_LOG_DIR` directory does not exist and cannot be created — check permissions.
- Tiled server unreachable — logged as an error, service keeps running.

### Re-reducing data manually

```bash
conda activate matilda
cd /home/beams/USAXS/Apps/Matilda
python - <<'EOF'
from matilda.matilda import processUSAXSFolder
processUSAXSFolder("/path/to/date/folder")
EOF
```

### Checking the version written into HDF5 files

```bash
python -c "from importlib.metadata import version; print(version('Matilda'))"
```

---

## See also

- [operations.md](operations.md) — pynika auto-calibration, pyirena auto-analysis,
  automatic USAXS+SAXS merging
- [installation.md](installation.md) — end-user GUI install
- [architecture.md](architecture.md) — module map and data dictionary
