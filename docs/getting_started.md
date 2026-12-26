# Getting started (10 minutes)

[Install ACHIRD](installation.md) first.

```bash
achird doctor          # checks Python, packages, write access (no network)
achird demo --out achird_demo
```

`achird demo` writes **synthetic** data and runs every module (≈ 20 s). Expected
results (these were the values when this was written; small differences between
library versions are normal):

| Output folder | What to check | Expected |
|---|---|---|
| `analysis_epoch1/report.html` | candidates and cutouts | ≈ 400 sources, a handful of candidates; the planted cosmic ray, hot pixel and saturated star are flagged |
| `validation/` | completeness | ≈ 80 % overall, with a completeness-vs-flux curve |
| `epochs/` | epoch comparison | the planted transient as `NEW_IN_EPOCH2`, the brightened star as `VARIABLE` |
| `multiwavelength/` | band association | the infrared-only source detected in IR, with an optical upper limit |
| `timeseries/` | light curve | BLS period ≈ 3.20 d (planted 3.2 d), depth ≈ 0.0037 (planted 0.004), one flare |
| `spectrum/` | spectrum | Hα emission at ≈ 6563 Å, Na D absorption |
| `cube/` | moment maps | velocity field ≈ −12 … +13 km/s |
| `candidates.db`, `catalogue/`, `dossiers/` | candidate tracking | candidates registered and screened |
| `demo_summary.json` | everything above in one file | |

Next: run on your own file.

```bash
achird validate my_image_cal.fits
achird discover my_image_cal.fits --out runs/first
```

Then follow [click-by-click guide parts D–G](click_by_click_guide.md#d-running-the-first-analysis).

## The main commands

```bash
achird observatories                        # what each adapter reads, and its status
achird validate image_cal.fits              # problems before analysis
achird inspect image_cal.fits --provenance  # metadata ACHIRD reads
achird analyze image_cal.fits --out runs/img1
achird discover image_cal.fits --out runs/img1
achird inject image_cal.fits --out runs/img1_validation
achird compare epoch1.fits epoch2.fits --out runs/compare
achird compare opt.fits ir.fits --mode bands --out runs/bands
achird timeseries tess_lc.fits --out runs/lc
achird spectrum spectrum_x1d.fits --out runs/spec
achird crossmatch runs/img1/candidates.csv --out runs/xm --epoch 2023.5
achird radio workflow list                  # radio telescopes; every workflow can run on simulated data
achird radio workflow run lotss_catalogue -w runs/radio
achird hunter doctor                        # Roman catalogues; checks the services it needs
achird hunter run
achird candidates list                      # what all of them found
```

Every command has `--help`. Add `-v` for more detail or `-q` for less. [Search and download](observatories.md#archives) has the commands that get data from the archives.

## The order of an analysis

1. **Validate** the file (`achird validate`).
2. **Analyse** (`achird analyze` or `achird discover`): DQ mask → background →
   PSF measured from bright isolated stars → PSF-matched detection → photometry
   with uncertainties → anomaly ranking → candidate selection.
3. **Inspect** candidates (artefact evidence codes, cutouts).
4. **Validate** the detection itself (`achird inject`): completeness versus
   flux, 50 % limit, positional and photometric accuracy, false positives.
5. **Cross-match** (`achird crossmatch` or `discover --crossmatch`).
6. **Compare** other epochs and wavelengths (`achird compare`).
7. **Record** evidence and decisions (`achird candidates ...`).
8. **Report** (`achird candidates report`, dossiers).

The [click-by-click guide](click_by_click_guide.md#e-investigating-candidates) shows these steps on an example.
