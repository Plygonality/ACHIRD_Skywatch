# ACHIRD: Archive Candidate Hunting, Inspection, Ranking and Detection

ACHIRD is open-source research software that searches public telescope data for
unusual sources. It finds and measures them, ranks them for review, tests how
reliable the detections are, compares them with catalogues and other telescopes,
and keeps a record of every candidate from first detection to final verdict.

It is one tool, `achird`, with two sub tools for special purposes:

| Part | Command | Purpose |
|---|---|---|
| **ACHIRD** | `achird` | Images, light curves, spectra and cubes from Roman, JWST, Hubble, TESS and other observatories; the list of candidates |
| **[Achird Radio](toolbox/README.md)** | `achird radio` | Radio telescopes such as LOFAR, Apertif/WSRT, VLA and ALMA: downloads from 25 archives, calibration, imaging, and six complete workflows |
| **[Achird Transient Hunter](src/achird/transient_hunter/README.md)** | `achird hunter` | Watches Roman's public source catalogues by itself, for sources that appear, vanish or change |

All three put what they find in the same candidate database, and they share one
version number. `achird --help` shows every command by purpose.

ACHIRD (say *AY-churd*) is named after a double star in Cassiopeia. The
software was called ASTRON until December 2026, and the command `astron` still
works. It has no connection with ASTRON, the Netherlands Institute for Radio
Astronomy.

> **Scientific integrity statement.** ACHIRD produces *candidates for human
> investigation*, not discoveries. An anomaly rank is a review priority, not a
> probability that something is new. A missing catalogue counterpart is not
> proof of novelty. Synthetic and simulated data are labelled on every output
> and can never be promoted to discovery classes. See
> [docs/scientific_methodology.md](docs/scientific_methodology.md).

## Install

You need 64-bit Python 3.11, 3.12 or 3.13. Achird Radio is partly C++ and also
needs a compiler.

```bash
git clone https://github.com/Plygonality/ACHIRD_Skywatch.git
cd ACHIRD_Skywatch
python -m venv .venv
source .venv/bin/activate      # Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e ".[all]" -e "./toolbox[all]"
```

Leave out `-e "./toolbox[all]"` if you don't need radio data. On Windows,
`install_windows.ps1` installs everything in one go, and with a file from the
[release page](https://github.com/Plygonality/ACHIRD_Skywatch/releases) you need
no compiler. [Installation](docs/installation.md) has the details, and the
[click-by-click guide](docs/click_by_click_guide.md) explains every step if you
are new to the command line.

## First run

```bash
achird doctor                  # checks Python, packages and sub tools (no network)
achird demo --out achird_demo
```

The demo makes **synthetic** data, clearly labelled, and runs every module on it
in about 20 seconds. Open `achird_demo/analysis_epoch1/report.html` in a browser.
[Getting started](docs/getting_started.md) lists the results to expect.

## Examples

Find unusual sources in a calibrated image, and look at the list of candidates:

```bash
achird discover image_cal.fits --out runs/img1
achird candidates list
```

Run a radio workflow. Every workflow starts with simulated data, so this needs
no account and no download:

```bash
achird radio workflow run lotss_catalogue -w runs/radio
```

Check the services that Achird Transient Hunter uses, then search Roman's newest
catalogues once. It writes drafts of TNS reports but **never submits them**: you
review and submit yourself.

```bash
achird hunter doctor
achird hunter run
```

[Getting started](docs/getting_started.md#the-main-commands) shows the other
commands, and the [Python API](docs/api.md) does the same from a script.

## Supported observatories

| Status | Observatories |
|---|---|
| Implemented | Roman (WFI), JWST, Hubble (ACS, WFC3), TESS, any 2-D FITS image |
| Partial | Rubin, ESO, ALMA |
| Experimental | Euclid |

**No adapter has yet been tested on archive downloads**, only on files built to
the documented layout and filled with synthetic pixels, and for Roman on the fake
products of `roman_datamodels`. Search and download are implemented for MAST; the archives of
ESO, ALMA, CADC, IRSA, HEASARC and Euclid are experimental.
[Supported observatories](docs/observatories.md) lists the products and the
limitations of each. Achird Radio has its own
[list of archives](toolbox/docs/data_sources.md) and
[measured accuracy](toolbox/docs/validation.md), partly on real data from LOFAR,
Apertif and ALMA.

[Galaxy encounter](examples/galaxy_encounter/README.md) is a separate example: a simulation of
tidal tails between two passing galaxies.

## Main limitations

* Most candidates turn out to be artefacts or known objects.
* Photometry uses segmentation and apertures, not PSF fitting, so crowded fields
  and blended sources are measured less well.
* Signal-to-noise ratios assume uncorrelated noise, which resampled mosaics and
  radio images don't have.
* Anomaly ranks are relative to the other sources in the same image.
* Catalogues are matched by position only, and differences in depth are not modelled.
* No result from ACHIRD has been scientifically validated against real
  observations yet.

These are the main ones. Read [all known limitations](docs/scientific_methodology.md#known-limitations)
before you rely on a result, and those of
[Achird Radio](toolbox/README.md#limits) and
[Achird Transient Hunter](src/achird/transient_hunter/README.md#what-it-does-not-do).

## Documentation

* [All documentation](docs/index.md), and the [changelog](CHANGELOG.md)
* [Candidates](docs/candidate_validation.md): how they are checked, classified and stored
* [Architecture](docs/architecture.md), [data formats](docs/data_formats.md) and [roadmap](docs/roadmap.md)
* [Troubleshooting](docs/troubleshooting.md) and [FAQ](docs/faq.md)
* [Contributing](CONTRIBUTING.md), [code of conduct](CODE_OF_CONDUCT.md), and [security](SECURITY.md): please report security issues privately

## Citation and licence

Cite ACHIRD with [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository"
button). Reports list the catalogues used; cite them (Gaia, SIMBAD, 2MASS, …) and
acknowledge the archives (MAST, ESO, ALMA, …) as their policies require. ACHIRD
builds on Astropy, photutils, astroquery, scikit-learn, NumPy, SciPy, pandas and
matplotlib; please cite them too.

ACHIRD was developed with AI assistance under the direction of Emil van Dam; the
[development report](docs/history/development_report.md) says what was verified.

MIT License, © 2026 Emil van Dam
