"""The settings file, ``config.toml``."""

from __future__ import annotations

import secrets
import tomllib
from pathlib import Path

TEMPLATE = """# transient-hunter settings
[search]
programs = [1049, 1095]   # MAST programme IDs to watch. [] = every programme (much heavier)
filters = []              # e.g. ["F062", "F158"]. [] = all imaging filters
max_catalogs_per_cycle = 120
backfill = true           # also download older exposures, which give the baseline

[detect]
epoch_gap_days = 0.5      # exposures closer than this belong to the same epoch
min_exposures = 2         # detections required inside an epoch
min_snr = 10.0
min_delta_mag = 0.3
min_sigma = 8.0
mag_floor = 0.03          # systematic error floor, mag
edge_arcsec = 2.0

[alert]
min_score = 4.0
ntfy_server = "https://ntfy.sh"
ntfy_topic = "{topic}"    # anyone who knows this name can read alerts, so they never contain coordinates
cutouts_per_cycle = 3     # look at this many candidates in the images, two of about 200 MB each. \
0 = off, which lets far more false finds through

[network]
timeout = 45              # seconds to wait for an answer of SIMBAD or VizieR
retries = 2               # then the service counts as down until the next cycle

[candidates]
db = ""                   # "" = the database that all ACHIRD tools share

[tns]
user_id = 0               # number shown on your TNS account page (not a password)
user_name = ""            # your TNS user name
reporter = "Emil van Dam (independent)"
"""

DEFAULTS = tomllib.loads(TEMPLATE.replace("{topic}", ""))


def load(home: Path) -> dict[str, dict]:
    """The settings by section: those in the file, and the defaults for the others."""
    cfg = {section: dict(values) for section, values in DEFAULTS.items()}
    path = Path(home) / "config.toml"
    if path.exists():
        for section, values in tomllib.loads(path.read_text("utf-8")).items():
            if section not in cfg:
                raise SystemExit(f"config.toml: unknown section [{section}]")
            for key, value in values.items():
                if key not in cfg[section]:
                    raise SystemExit(f"config.toml: unknown setting {section}.{key}")
                cfg[section][key] = value
    return cfg


def init(home: Path) -> Path:
    """Write the settings file, with a secret name for the alerts, unless there is one already."""
    home = Path(home)
    home.mkdir(parents=True, exist_ok=True)
    path = home / "config.toml"
    if not path.exists():
        path.write_text(TEMPLATE.replace("{topic}", "th-" + secrets.token_urlsafe(18)), "utf-8")
    return path
