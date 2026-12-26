ACHIRD searches public telescope data for unusual sources, measures them and keeps a list of candidates for you to check. This version fixes two bugs. It is one tool with two sub tools:

| Part | Command | What it's for |
|---|---|---|
| ACHIRD | `achird` | Images, light curves and spectra from Roman, JWST, Hubble, TESS and other observatories |
| Achird Radio | `achird radio` | Data from radio telescopes, such as LOFAR, Apertif and ALMA |
| Achird Transient Hunter | `achird hunter` | Watches Roman's public catalogues by itself, for sources that appear, vanish or change |

## New in 0.1.2

- **The dashboard of Achird Transient Hunter works for candidates in more than six filters.** Roman has eight imaging filters. In 0.1.1, a candidate in seven or eight of them made every cycle fail, and the dashboard was not updated any more. If you use `achird hunter`, install this version.
- **Clear errors.** `achird candidates set-status` and `classify` now list the allowed values when you give an unknown status or class. Before, they stopped with a Python traceback.
- **The same results.** The code and the documentation were cleaned up, but measurements, commands, settings and databases are the same as in 0.1.1. If you use ACHIRD from Python: some functions that nothing used are gone, and the [changelog](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.2/CHANGELOG.md) lists them.

Your list of candidates and your settings stay as they are. This version is also newer than ACHIRD 0.2.0, which came out before the version numbers were joined in 0.1.1. If you come from 0.2.0, also read the [notes of 0.1.1](https://github.com/Plygonality/ACHIRD_Skywatch/releases/tag/v0.1.1).

## Install on Windows

You need 64-bit Python 3.11, 3.12 or 3.13 (`winget install Python.Python.3.12`), but no compiler. Download two files from *Assets* below: `achird-0.1.2-py3-none-any.whl`, and the `achird_radio` file for your Python version (`cp312` means Python 3.12). Open PowerShell in the download folder and run:

```powershell
py -3.12 -m venv achird-env
achird-env\Scripts\python.exe -m pip install ".\achird-0.1.2-py3-none-any.whl[all]" ".\achird_radio-0.1.2-cp312-cp312-win_amd64.whl[all]"
achird-env\Scripts\achird.exe doctor
achird-env\Scripts\achird.exe radio workflow run lotss_catalogue -w first
```

This installs ACHIRD with both sub tools. If you have an earlier version, run the second command in the environment that you already have. Give both files, because the two parts need the same version.

Two things need a bit more. Achird Transient Hunter can run every 30 minutes and send alerts to your phone, which its [README](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.2/src/achird/transient_hunter/README.md) explains. LOFAR visibilities, PyBDSF and WSClean need a Linux container; see the [README of Achird Radio](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.2/toolbox/README.md).

## Install on Linux or macOS

You need Python 3.11 or later and a C++ compiler.

```bash
git clone -b v0.1.2 https://github.com/Plygonality/ACHIRD_Skywatch.git
cd ACHIRD_Skywatch
pip install -e ".[all]" -e "./toolbox[all]"
achird doctor
```

## Know before you use it

- ACHIRD finds and measures **candidates**. It doesn't decide that something is a discovery, and most candidates have an ordinary explanation.
- Two tools that find the same object give two candidates. ACHIRD doesn't merge them.
- Only the time-domain workflow of Achird Radio searches for candidates by itself. The other five measure and make catalogues.
- Of the archives, ASTRON VO, the Apertif tables, LOFAR Surveys, ALMA and MAST were tested with real queries. The others were tested with simulated answers.
- Achird Transient Hunter has now run on 1,296 of Roman's real catalogues, and [its README](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.2/src/achird/transient_hunter/README.md#status) has the result. It found the known transient AT 2026anlz, but false finds can still get through. The checks with TNS and SIMBAD have only been tested with simulated answers.
- The burst search has not been run on a real fast radio burst. Calibration was tested on simulated radio data only.

[Validation](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.2/toolbox/docs/validation.md) lists what was compared with what, and the measured differences. ACHIRD was developed with AI assistance under the direction of its author.
