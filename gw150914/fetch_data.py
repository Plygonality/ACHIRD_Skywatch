"""Download the public GW150914 files from GWOSC into ``data/`` (about 1 MB)."""

from __future__ import annotations

import urllib.request
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent / "data"
_EVENT = "https://gwosc.org/eventapi/json/GWTC-1-confident/GW150914/v3/"
_PAPER = "https://gwosc.org/s/events/GW150914/P150914/"

STRAIN = "H-H1_GWOSC_4KHZ_R1-1126259447-32.hdf5"
LIGO_OBSERVED = "fig1-observed-H.txt"
LIGO_PREDICTION = "fig2-unfiltered-waveform-H.txt"
SOURCES = {STRAIN: _EVENT, LIGO_OBSERVED: _PAPER, LIGO_PREDICTION: _PAPER}
CREDIT = "Data: Gravitational Wave Open Science Center (gwosc.org), LIGO/Virgo/KAGRA, CC BY 4.0"


def data_file(name: str) -> Path:
    """Path of a GWOSC file, downloaded on first use."""
    path = DATA_DIR / name
    if not path.exists():
        DATA_DIR.mkdir(exist_ok=True)
        partial = path.with_name(path.name + ".part")
        request = urllib.request.Request(SOURCES[name] + name, headers={"User-Agent": "python-urllib"})
        with urllib.request.urlopen(request, timeout=60) as response:
            partial.write_bytes(response.read())
        partial.replace(path)
    return path


if __name__ == "__main__":
    for file_name in SOURCES:
        print(data_file(file_name))
    print(CREDIT)
