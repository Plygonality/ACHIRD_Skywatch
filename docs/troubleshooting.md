# Troubleshooting

## Common problems

| Problem | You see | Fix |
|---|---|---|
| Missing dependency | `OptionalDependencyError: ... pip install achird[archives]` | `python -m pip install -e ".[archives]"` (the extra named in the message) |
| Wrong Python version | `requires a different Python: 3.10 not in '>=3.11'` | install 3.12; recreate the venv with `py -3.12 -m venv .venv` |
| No compiler | `Achird Radio needs a C++ compiler`, or `CMAKE_CXX_COMPILER not set` in older versions | [install what your system needs](installation.md#requirements), then install again |
| WSClean missing | `makes its image with WSClean, which is missing or does not start` | [install it or use the built-in imager](installation.md#programs-that-achird-radio-runs-in-a-container) |
| Several Pythons | `achird` works in one terminal but not another | activate the venv ([guide B6](click_by_click_guide.md#b6-activate-it-differs-per-terminal)); `where python` (CMD/PowerShell) should point into `.venv` |
| Command not found | `'achird' is not recognized` | activate the venv, or use `python -m achird.cli ...` |
| Invalid file | `AdapterNotFoundError` / `UnsupportedProductError` | use a calibrated product ([guide C1](click_by_click_guide.md#c1-via-the-mast-portal-jwst-hubble-tess-roman), step 4: `_cal`, `_i2d`, `_flt`, `_drz`, …); or `--adapter generic_fits` |
| Corrupt file | `IntegrityError` / FITS read errors | re-download; `achird verify FILE` |
| Missing metadata | `WCS-MISSING`, `UNIT-MISSING` warnings | expected for some products; sky coordinates/cross-match are then unavailable |
| Archive access | `Access denied (403)` | proprietary data; set `MAST_API_TOKEN` if you are entitled ([guide C3](click_by_click_guide.md#c3-via-the-achird-command-line-records-provenance)), otherwise wait for the public release |
| Network | `ERROR (...) If this is a network problem…`, exit 3 | check internet/proxy; retry; catalogue results are cached in `.achird\cache` |
| Out of memory | `MemoryError` or the computer becomes very slow | analyse a cutout or a single detector (`_cal`/`_flt`) instead of a big mosaic; close other programs; 16 GB+ for large mosaics |
| PowerShell refuses to activate | `running scripts is disabled on this system` | `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`, or use Command Prompt |
| Web page instead of data | `content looks like HTML` | the archive returned an error page; retry later or check the URL |
| Failed download | `Download failed after 3 retries` | rerun the same command (it resumes) |
| Wrong usage | `achird: error: the following arguments are required: --out` | read `achird COMMAND --help`; paths with spaces need quotes: `"C:\My Data\file.fits"` |
| Writes refused | `Refusing to write outputs into the folder that holds the input data` | choose an `--out` folder outside `data\raw` (raw data stays untouched) |
| Refusal to classify | `ScientificGuardError` | this is intentional: the evidence rules are explained in the message |

## Special cases

| Symptom | Cause | Fix |
|---|---|---|
| Exit code 2, `ERROR (InvalidDataError): Image shape ... too small to estimate a background` | image < 16 px on a side | use a larger image |
| `Background2D` fallback noted in `run_record.json` | most of the image is masked or covered by sources | check the DQ policy (`--dq-policy`), or give `background_box` in a config file |
| `ERROR (InvalidDataError): Unknown analysis settings [...]` | typo in a config file | allowed keys are listed in the message; see `examples/config/analysis.yaml` |
| `keys [...] look like secrets` | a config file contains `token`/`password` keys | use environment variables |
| `epochs mode needs exactly two files` | `compare` default mode | give two files, or `--mode bands` |
| `Epochs differ in observatory/instrument/filter` in compare | different bands | use `--mode bands`, or `--allow-mixed` knowingly |
| Many `QUERY_FAILED` | catalogue service down or rate-limited | retry later; results are cached; use `--refresh` to bypass the cache |
| `exceed max_candidates=200` | too many candidates for online cross-matching | select candidates first |
| Roman file: `OptionalDependencyError` | `roman_datamodels` missing | `pip install -e ".[roman]"` (Python ≥ 3.11) |
| JWST coordinates differ slightly from the MAST viewer | ACHIRD uses the FITS-WCS approximation, not GWCS | sub-pixel near the centre; larger near edges; see observatories.md |
| Rubin FITS warnings about HIERARCH keywords | long Rubin header keywords | harmless (shown only with `-v`) |
| PDF missing characters | font lacks a glyph | use the HTML report |

Collect for a bug report: the command, output with `-v --log-file achird.log`, `achird doctor`.
