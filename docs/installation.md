# Installation

If you have never used Python or a terminal, follow [part B of the click-by-click guide](click_by_click_guide.md#b-setting-up-the-environment) instead. It explains every step.

## Requirements

- 64-bit Python 3.11, 3.12 or 3.13, on Windows, macOS or Linux. CI tests all three versions on Linux, and version 3.12 on Windows and macOS.
- 4 GB RAM is enough for the demo and for images of a single detector. Use 16 GB or more for large mosaics: a float32 image of 10,000 × 10,000 pixels is 400 MB, and the pipeline holds several copies.
- About 1 GB of disk space for the software. Archive data needs far more.
- Internet access only for archive searches, downloads and catalogue queries. Everything else works offline.
- For Achird Radio, a C++ compiler and the header files of Python, except [on Windows with a ready-made file](#windows):

| System | Install first |
|---|---|
| Debian, Ubuntu | `sudo apt install git g++ python3-dev python3-venv` |
| Fedora | `sudo dnf install git gcc-c++ python3-devel` |
| macOS | `xcode-select --install` |
| Windows | Visual Studio Build Tools with "Desktop development with C++" |

`python3-dev` belongs to the system's own Python. For another one, such as `python3.12`, install `python3.12-dev` and `python3.12-venv`.

## Install

```bash
git clone https://github.com/Plygonality/ACHIRD_Skywatch.git
cd ACHIRD_Skywatch
python3 -m venv .venv
```

On Windows, `python3` often does not exist. Use `py -3.12 -m venv .venv` there. Once the environment is active, `python` works everywhere.

Activate the environment. You have to do this again in every new terminal.

| Shell | Command |
|---|---|
| Windows PowerShell, VS Code terminal | `.venv\Scripts\Activate.ps1` |
| Windows Command Prompt | `.venv\Scripts\activate.bat` |
| macOS, Linux | `source .venv/bin/activate` |

Then install ACHIRD with both sub tools, [Achird Radio](../toolbox/README.md) and [Achird Transient Hunter](../src/achird/transient_hunter/README.md):

```bash
python -m pip install --upgrade pip
python -m pip install -e ".[all]" -e "./toolbox[all]"
achird doctor                  # expect "status": "OK", and "ready" for both sub tools
```

Without Achird Radio, leave out `-e "./toolbox[all]"`. You then need no compiler.

With conda, create an environment with Python 3.12 and run the same `pip install -e` inside it. For Achird Radio there are also `toolbox/environment.yml` and `toolbox/conda-linux-64.lock`. For exactly the versions that Achird Radio was tested with: `cd toolbox && uv sync --extra all`.

## Windows

`install_windows.ps1` does all of the above in one go. Install Python (`winget install Python.Python.3.12`), get the repository with Git or as a ZIP file, open PowerShell in its folder, and run:

```powershell
powershell -ExecutionPolicy Bypass -File install_windows.ps1
.venv\Scripts\achird.exe radio workflow run lotss_catalogue -w runs\first
```

The script needs Microsoft's C++ compiler, and tells you how to install it. To do without, download the `achird_radio` file for your Python version from [Releases](https://github.com/Plygonality/ACHIRD_Skywatch/releases) (`cp312` means Python 3.12) and put it in `toolbox\dist` before you run the script. The release page also explains how to install without the repository.

If PowerShell says that running scripts is disabled when you activate `.venv`, use `.venv\Scripts\achird.exe` as above; it needs no activation. You can also allow scripts once with `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`, or use Command Prompt.

## Choose what to install

These packages are always installed: numpy, scipy, pandas, astropy, photutils, scikit-image, scikit-learn, matplotlib and pyyaml. The rest is in extras. For only images, light curves and spectra, for example, `python -m pip install -e ".[archives]"` is enough; use `".[archives,roman]"` if you also have Roman ASDF files.

| Extra | Adds | Needed for |
|---|---|---|
| `archives` | astroquery, requests, pyvo | searching and downloading, matching with catalogues |
| `roman` | roman_datamodels 1.2.x, asdf, gwcs | Roman ASDF files |
| `jwst` | stdatamodels | the official JWST DQ table (a documented snapshot is used otherwise) |
| `align` | reproject | difference images between different pixel grids |
| `transient-hunter` | astroquery, pyarrow, requests | `achird hunter` |
| `transient-hunter-images` | `transient-hunter`, `roman`, lz4, s3fs | `achird hunter`, with its check in the images |
| `all` | all of the above, without `jwst` | everything, including Achird Transient Hunter |
| `dev` | pytest, pytest-cov, ruff | development; see [CONTRIBUTING.md](../CONTRIBUTING.md) |

Achird Transient Hunter also has a [setup script for Windows](../src/achird/transient_hunter/README.md#start-windows) that runs it every 30 minutes.

## Programs that Achird Radio runs in a container

The workflow `lofar_lta_continuum` makes its image with WSClean, which `pip` cannot install:

- Ubuntu 26.04: `sudo apt install wsclean`.
- Ubuntu 24.04: its package installs, but does not start, because the library `libradler.so` is missing. Use the container.
- Other systems: use the container, or [build WSClean from source](https://wsclean.readthedocs.io/en/latest/installation.html).
- Without WSClean: `achird radio workflow run lofar_lta_continuum -s imaging.engine=builtin`. The built-in imager has no self-calibration.

`achird radio doctor` shows whether WSClean starts. LOFAR visibilities, PyBDSF and WSClean need a Linux container on Windows. On macOS, and on Linux with an ARM processor, you need it for Measurement Sets. [Achird Radio's README](../toolbox/README.md#programs-in-a-container) explains how to build it, also for a cluster.

## Uninstall

Delete the `.venv` folder, and `~/.achird/cache` if you want to clear the cached catalogue queries. The folder `~/.achird` also holds `candidates.db`, your list of candidates. Keep that file.
