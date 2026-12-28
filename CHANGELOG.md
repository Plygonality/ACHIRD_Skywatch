# Changelog

All notable changes are listed here. Versions follow [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Documentation
- The click-by-click guide has pictures, a real Hubble image from download to result, and
  a part about Achird Transient Hunter. Its example output is from 0.1.3.

## [0.1.3] — 2026-12-28

### Added
- `--tile-size` (and `tile_size` in the settings) computes the smoothed image and
  the local background in overlapping tiles. Every stage reports its progress.
- Injections: the signal-to-noise ratio at the place itself, completeness per
  local signal-to-noise ratio and per crowding class, what happened to every
  injection, and images before, after and of the difference.
- `candidate_category`, `extended_region` and the flags `BROADER_THAN_PSF` and
  `EXTENDED_REGION`. Extended regions, such as the rest of a spiral arm, are not
  ranked and come after the sources in the candidate list.
- Lines in the mid-infrared are identified: 40 atomic and molecular lines between 5
  and 35 µm, with their sources in `spectroscopy/lines.py`, next to more lines in the
  near-infrared. An identification has the status `TENTATIVE_MATCH`.
- `achird cutout` saves a part of a FITS image that still opens with the same
  adapter. It and the maps of a cube get a record with the checksum of the file they
  are made from. What is made from a verified download counts as an observation, with
  a note that it is derived; `achird verify` says `VERIFIED_DERIVED`.
- `achird verify` accepts folders and checks everything in them that was downloaded.
- `crossmatch` has `--timeout` and `--retries`, and says how many checks could not
  be finished. `[network]` in the `config.toml` of Achird Transient Hunter has the
  same two settings, and `ACHIRD_QUERY_TIMEOUT` and `ACHIRD_QUERY_RETRIES` set them
  everywhere.
- `achird hunter compare-again` compares the catalogues that are already there with the
  rules of this version, without downloading them again.
- The dashboard of Achird Transient Hunter shows known objects apart from candidates
  to review, and counts per service how many candidates had a match, no match, no
  check or a failed one.

### Changed
- The built-in finder of Achird Radio joins the Gaussians of one source, as PyBDSF
  does. Before, each was a source of its own with a part of the flux: above 20 mJy the
  median ratio to LoTSS DR3 was 0.47 to 0.71 in three fields, and is now 0.96 to 1.00.
  `gaussfit.find_sources` in Python still gives the single Gaussians. For extended
  sources `achird radio find` recommends PyBDSF.
- `achird radio search` says which archives did not answer, which refused the query,
  and that the list is then not complete. It exits with 1 when no archive answered.
- `lofar_lta_continuum` stops before the first step when WSClean is missing, and names
  the setting `-s imaging.engine=builtin`. The build of Achird Radio says which
  packages to install when there is no compiler.
- Achird Transient Hunter looks at the most promising candidates first. The order
  follows from 57 candidates in the COSMOS field whose images were checked. New
  cautions name sources wider than a star, inside a neighbour, near the edge of a
  detector, or with magnitudes that differ within minutes.
- Every query to VizieR, SIMBAD, MAST and the TAP archives has a time limit and is
  tried again a few times. When VizieR or SIMBAD does not answer, the mirror at the
  Center for Astrophysics is asked. A service that is down is not asked again in the
  same run; the checks that it leaves open are `NOT_QUERIED`, those that went wrong
  `QUERY_FAILED`. The same command again repeats only these.
- Achird Transient Hunter tells "no match", "not checked" and "query failed" apart,
  and repeats the last two in the next cycle, also for candidates that already had
  an alert. It names a TNS object that lies just outside the search radius.
- The width of the PSF comes from fits to bright, isolated, round, unsaturated
  stars, and not from detection segments. It has to agree with the value of the
  instrument; if not, or without enough stars, that value or the fallback kernel is
  used. Log, run record and report give the measured value, the one used and why.
- Very large segments are searched again above the local background and noise.
  Stars in a spiral arm are now found one by one, and deblending no longer takes
  most of the time. Catalogues of crowded images have more sources than before.
- Injected sources may lie near existing ones. Before, only the emptiest gaps of
  the image were tested. A source that was already there is no recovery any more.

### Fixed
- The comparison with TGSS in `lotss_catalogue` ended with a `TypeError`. TGSS and
  LoTSS have almost the same frequency, so there is no spectral index; the report now
  says so and gives the flux ratio.
- For surveys below 144 MHz, such as LoLSS, `lotss_catalogue` took lower limits on the
  spectral index for upper limits. It also used the completeness limit of NVSS for
  every survey.
- With `programs = []`, Achird Transient Hunter missed whole programmes, because MAST
  cuts every answer off at 5,000 rows. It now goes on where the answer ended.
- `achird candidates list --status` with an unknown status says which ones exist.
- Rest wavelengths follow the medium of the spectrum: vacuum for JWST, and for ESO what
  the file says. Before, all were taken as air, which shifts lines by about 80 km/s in
  vacuum. The values for Brγ, Mg II 2798 and [O II] 3727 were partly vacuum values.
- A line whose fit ran away is `UNRELIABLE` and no longer matches dozens of lines.
- `compare --mode epochs` no longer reports changes that come from the edge of the
  footprint or from the calibration. Sources near unusable pixels of either epoch are
  `EDGE_AFFECTED`, and the significance has a systematic error, estimated from the
  scatter of the stable sources. Nothing is left out of the table: `reason`,
  `photometric_class`, `delta_err_stat`, `delta_err_sys` and `delta_sigma_stat` show
  what the fluxes alone would say.
- Public TESS files can be downloaded: MAST redirects to a storage bucket of the
  STScI at Amazon that was not on the list of allowed hosts.
- A candidate cannot become `UNCATALOGUED_CANDIDATE` while a catalogue was not
  asked. Before, only a failed query prevented that.
- One TNS object without a valid position no longer stops the update of the local
  TNS catalogue.
- `SHARPER_THAN_PSF` is no longer set for a source that is wider than the PSF.
- Achird Transient Hunter also sends the alert "Transient Hunter is down" when
  three cycles in a row fail because the dashboard cannot be written. Before,
  only failures in the search counted.
- When more than eight exposures of about the same date overlap, Achird Transient
  Hunter compares the eight closest ones. Far from the equator and near right
  ascension 0 it did not take the closest. Candidates there can differ from
  those of earlier versions.

## [0.1.2] — 2026-12-26

### Fixed
- Achird Transient Hunter had colours for six filters, but Roman has eight
  imaging filters. A candidate in seven or eight of them made every cycle fail,
  and the dashboard was not updated any more.
- `achird candidates set-status` and `classify` explain an unknown status or
  class, or an evidence number that is not a number, and exit with code 2.
  Before, they stopped with a Python traceback.

### Internal
A clean-up of the code and the documentation. Commands, results, databases and
output files stay the same.

- `achird.cli` is a package with one module per group of commands. The functions
  `cmd_*` are in those modules, and no longer in `achird.cli` itself.
- The longest functions of the image pipeline, the candidate checks, the
  downloader and Achird Radio are split into steps.
- Achird Transient Hunter has the same style as the rest: type hints, docstrings
  and full names. Some parameters have new names, such as `settings` for `P` in
  `detect.field`.
- `ruff format`, a line length of 110 and a maximum complexity of 15 hold for all
  code, and CI checks them.
- The README is shorter, and every topic has one page in `docs/`. The audit and
  the development report are in `docs/history/`.
- The project links in both packages and in `CITATION.cff` have the new address.
- Removed, because nothing used them:
  - the empty package `achird.visualization`;
  - `acquisition.archives.resolve_datalink`, `adapters.generic_fits.sourced`,
    `adapters.tess.TESS_PIXEL_ARCSEC`;
  - `candidates.store.data_kind_of`, `CandidateStore.find_nearby`;
  - `core.dq.REVIEW_CATEGORIES`, `core.dq.tess_default_bitmask`,
    `core.provenance.file_record`;
  - `Beam.area_sr`, `BandInfo.from_observation`,
    `multiwavelength.compare.region_summary` and `_robust_rms`;
  - `reporting.analysis_outputs.jsonable_report`, `reporting.reports.to_jsonable`,
    `spectroscopy.analysis.to_angstrom`;
  - `cli.logger` and `transient_hunter.images.log`.
- `cli._print` is now `cli.common.print_json`, and `cli._config` is
  `cli.common.analysis_settings`.

## [0.1.1] — 2026-12-26

ACHIRD and its sub tools now have one version number. Before, ACHIRD was 0.2.0
and Achird Radio 0.1.0, so this version is newer than 0.2.0 although its number
is lower. Later versions count up from here.

### Added
- Sub tools: Achird Radio runs as `achird radio` and Achird Transient Hunter as
  `achird hunter`. `achird --help` shows all commands by purpose, and
  `achird doctor` shows which sub tools are ready. The commands `achird-radio`,
  `apdt`, `hunter` and `astron` still work.
- One candidate database for all tools, by default `.achird/candidates.db` in
  the home folder. The setting `ACHIRD_DB` chooses another file.
- Achird Radio adds the transients, variables and pulses of the workflow
  `transient_timedomain`. `achird radio candidates` adds those of a finished run.
- Achird Transient Hunter adds the candidates that it reports, and what it
  learns about them later.
- `achird candidates add` puts selected rows of any catalogue in the database.
- `CandidateStore.add()`, `Find` and `from_table()` do the same from Python.
- Achird Transient Hunter measures its best candidates in the images of both
  dates. Those that did not change, and pieces of diffraction spikes, get the
  status `artefact`, without an alert.
- `achird candidates list` shows why each candidate was selected.

### Changed
- `achird discover` and `achird candidates` use the shared database when `--db`
  is not given. A database that an earlier version made in the current folder is
  still used.
- Candidates in simulated data go in a database in the output folder, unless
  `--db` is given.
- The extra `all` includes Achird Transient Hunter.
- Achird Transient Hunter no longer lowers the score of sources that Roman's
  catalogues call extended, which two thirds of them are. A source that is
  measured on both dates scores as high as one that appears or vanishes.
- `install_windows.ps1` is in the main folder and installs ACHIRD with both sub
  tools.
- The repository is now `Plygonality/ACHIRD_Skywatch`. Releases have tags such
  as `v0.1.1`.

### Fixed
- After the rename, the name `astron` counted as a person who may classify a
  candidate. No name of the software does.
- Achird Transient Hunter took a gap in a catalogue as proof that a source was
  gone. It now needs the source in every catalogue of the dates on which it is
  bright, and leaves out new sources that are too wide for a point source.
- A source that stays in place for weeks is no longer flagged as a possible
  Solar System object.
- A known star stays marked as a star in later cycles.
- The before and after images compare the two dates that the candidate is about.

## [0.2.0, second edition] — 2026-12-25

Released together with Achird Radio 0.1.0, whose changes are in
[its own changelog](toolbox/CHANGELOG.md).

### Changed
- ASTRON is now called ACHIRD: Archive Candidate Hunting, Inspection, Ranking
  and Detection. The package, the import name and the command are `achird`.
  Remove the package `astron-research` before you install `achird`.
- The command `astron` still works. `import astron` does not.
- Download records (`.astron.json`), candidate databases, the default file
  `astron_candidates.db` and the setting `ASTRON_CACHE_DIR` are still read. New
  files get the new name. Candidates that are in a database keep their
  designation (`ASTRON-CAND J...`); new ones start with `ACHIRD-CAND`.
- Catalogue queries are kept in `~/.achird/cache`, so they are made once more.

### Added
- `toolbox/`: Achird Radio, for radio interferometry and multi-wavelength
  archive data. It has its own README and lockfiles.
- `download()` accepts `bearer_token` for archives that issue a credential per
  request. It is sent only to the host of the URL and is not recorded.
- An `allow_host` entry that starts with a dot allows every host below that
  domain.
- TAR files are recognised. They are refused unless `allowed_formats` lists them.

### Fixed
- Relative redirects are followed; before, they were refused as non-HTTPS.
- `macaroon` query parameters are removed from recorded URLs.

## [0.2.0] — 2026-12-23

### Added
- Transient Hunter (`achird.transient_hunter`), imported from the standalone
  transient-hunter 0.1.0 package with its MIT licence, README and Windows
  `setup.ps1`. Optional: extras `transient-hunter` and `transient-hunter-images`,
  command `hunter`. It writes TNS report drafts and never submits them.
- Its tests, plus tests that it contains no TNS submission call, explains a
  missing extra, and is not loaded by the `achird` command.

### Changed for the import
- The module `hunter` is now `achird.transient_hunter`. The command name,
  settings folder and database are unchanged.
- `hunter doctor`, `run` and `test-push` name the extra to install when a
  package is missing (exit code 2).
- `setup.ps1` installs from the ACHIRD checkout and removes the standalone
  package from its own virtual environment first.
- Cutouts use ACHIRD's `roman_datamodels` 1.2.x pin.

## [0.1.0] — 2026-12-12

First release of the ACHIRD monorepo. Built with AI-assisted development
under the direction of Emil van Dam; see `docs/history/development_report.md`.

### Added
- Shared data model (`Observation`, `LightCurve`, `Spectrum1D`, `SpectralCube`)
  with read-only pixels, SHA-256 provenance and explicit data kinds
  (`OBSERVATION`, `UNVERIFIED`, `SIMULATION`, `SYNTHETIC`).
- Observatory adapters: Roman (L2/L3), JWST, Hubble (ACS/WFC3), Euclid
  (experimental), Rubin, TESS, ESO Phase 3, ALMA, generic FITS, synthetic.
- Instrument-specific DQ dictionaries with categories and masking policies.
- Image pipeline: background, PSF-matched detection with measured PSF,
  segmentation and aperture photometry with uncertainties, anomaly ranking
  (Isolation Forest + LOF + robust Mahalanobis) with explicit `rank_status`.
- Validation: one-to-one matching (KD-tree + Hungarian per component),
  Wilson/Clopper-Pearson intervals, injection-recovery, artefact inspection.
- Catalogue cross-matching (Gaia DR3, SIMBAD, Pan-STARRS1, 2MASS, AllWISE,
  unWISE, SDSS DR16, NVSS, FIRST, ROSAT 2RXS, custom VizieR, local tables)
  with uncertainty-scaled radii, proper motion, coverage and query-failure states.
- Multi-wavelength association with upper limits; two-epoch comparison.
- Time-domain (Lomb-Scargle, BLS, events) and spectroscopy (lines, cube moments).
- Persistent candidate catalogue (SQLite) with audited workflow and
  classification guards; nothing is ever deleted.
- Reports in Markdown, HTML, PDF, CSV, ECSV, FITS, JSON and PNG; dossiers.
- Archive search (MAST; ObsCore TAP experimental) and safe verified downloads.
- CLI (`achird ...`), offline demo, 99+ tests, CI on Linux/Windows/macOS.

### Fixed before release
- `-q`/`-v`/`--log-file` given before the command were ignored (shared argparse defaults).
- `achird validate` listed generic issues twice and reported INFO-only results as warnings.
- Candidate `selection_reason` was never stored (column name mismatch).
- Network failures printed a traceback; now a clean message and exit code 3.
- Clean-install bugs on Python 3.11 (missing scikit-image dependency; photutils 3.0 centroid errors).

### Legacy repositories
NGRST-Discovery-Toolkit, RomanRecover and RomanArtifactLens are unchanged;
their relevant code was ported. See `docs/history/REPOSITORY_AUDIT.md`.
