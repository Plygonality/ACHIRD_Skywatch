ACHIRD searches public telescope data for unusual sources, measures them and keeps a list of candidates for you to check. This version fixes the problems that an audit of 0.1.2 found. It is one tool with two sub tools:

| Part | Command | What it's for |
|---|---|---|
| ACHIRD | `achird` | Images, light curves and spectra from Roman, JWST, Hubble, TESS and other observatories |
| Achird Radio | `achird radio` | Data from radio telescopes, such as LOFAR, Apertif and ALMA |
| Achird Transient Hunter | `achird hunter` | Watches Roman's public catalogues by itself, for sources that appear, vanish or change |

## New in 0.1.3

- **Crowded images work.** In a Hubble image of M51, 0.1.2 took the core of the galaxy for stars, measured a PSF of tens of pixels and found 99 sources in 20 minutes. This version measures a PSF of 2.1 pixels and finds 152,000 sources in one minute.
- **Fewer false changes between two dates.** Differences that come from the edge of an image or from the calibration are marked as such, with the reason.
- **"No match" now means no match.** Every query has a time limit and is tried again. "No match", "not checked" and "query failed" are kept apart everywhere, and a candidate is not called uncatalogued while a catalogue has not answered.
- **Spectral lines between 5 and 35 µm** are identified, as tentative matches, with wavelengths in the medium that the spectrum uses.
- **Achird Transient Hunter looks at the most promising candidates first.** On the same Roman data it needs to look at 34 candidates in the images, not 57, and both known transients are still among them. After the update, run `achird hunter compare-again` once to use the new rules on the catalogues that you already have.
- **Achird Radio** adds up the parts of extended sources, finishes the comparison with TGSS, and searches ESO and Chandra again.
- **TESS files can be downloaded again**, and `achird verify` checks whole folders.

Results can differ from those of 0.1.2, also with the same settings: image catalogues have more sources, the built-in radio finder has fewer but complete ones, and epoch comparisons have fewer flags. Don't mix catalogues of both versions in one analysis. Your list of candidates, your settings and all commands stay as they are. The [changelog](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.3/CHANGELOG.md) has every change.

## Install on Windows

You need 64-bit Python 3.11, 3.12 or 3.13 (`winget install Python.Python.3.12`), but no compiler. Download two files from *Assets* below: `achird-0.1.3-py3-none-any.whl`, and the `achird_radio` file for your Python version (`cp312` means Python 3.12). Open PowerShell in the download folder and run:

```powershell
py -3.12 -m venv achird-env
achird-env\Scripts\python.exe -m pip install ".\achird-0.1.3-py3-none-any.whl[all]" ".\achird_radio-0.1.3-cp312-cp312-win_amd64.whl[all]"
achird-env\Scripts\achird.exe doctor
achird-env\Scripts\achird.exe radio workflow run lotss_catalogue -w first
```

This installs ACHIRD with both sub tools. If you have an earlier version, run the second command in the environment that you already have. Give both files, because the two parts need the same version.

Two things need a bit more. Achird Transient Hunter can run every 30 minutes and send alerts to your phone, which its [README](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.3/src/achird/transient_hunter/README.md) explains. LOFAR visibilities, PyBDSF and WSClean need a Linux container; see the [README of Achird Radio](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.3/toolbox/README.md).

## Install on Linux or macOS

You need Python 3.11, 3.12 or 3.13 and a C++ compiler. On Debian and Ubuntu: `sudo apt install git g++ python3-dev python3-venv`.

```bash
git clone -b v0.1.3 https://github.com/Plygonality/ACHIRD_Skywatch.git
cd ACHIRD_Skywatch
python3 -m venv .venv
source .venv/bin/activate
pip install -e ".[all]" -e "./toolbox[all]"
achird doctor
```

## Know before you use it

- ACHIRD finds and measures **candidates**. It doesn't decide that something is a discovery, and most candidates have an ordinary explanation.
- Two tools that find the same object give two candidates. ACHIRD doesn't merge them.
- Only the time-domain workflow of Achird Radio searches for candidates by itself. The other five measure and make catalogues.
- Of the archives, ASTRON VO, the Apertif tables, LOFAR Surveys, ALMA, ESO, Chandra and MAST were tested with real queries. The address of the NRAO archive did not work in December 2026. The others were tested with simulated answers.
- Achird Transient Hunter was tested on 1,296 of Roman's real catalogues, and [its README](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.3/src/achird/transient_hunter/README.md#status) has the result. Most of what it looks at is still false. An audit of 0.1.2 found that it missed 10 of 21 transients that Roman discovered; why is not known yet. The checks with TNS have only been tested with simulated answers.
- The burst search has not been run on a real fast radio burst. Calibration was tested on simulated radio data only.

[Validation](https://github.com/Plygonality/ACHIRD_Skywatch/blob/v0.1.3/toolbox/docs/validation.md) lists what was compared with what, and the measured differences. ACHIRD was developed with AI assistance under the direction of its author.
