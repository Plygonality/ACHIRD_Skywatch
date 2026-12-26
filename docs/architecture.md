# Architecture

```mermaid
flowchart LR
    A[Archives<br/>MAST, ESO, ALMA ...] -->|achird download<br/>checksum + sidecar| B[(Raw data<br/>read-only)]
    B --> C{Adapter<br/>per observatory}
    C --> D[Observation / LightCurve /<br/>Spectrum1D / SpectralCube<br/>+ provenance, DQ, WCS, units]
    D --> E[Image pipeline<br/>background → detection →<br/>photometry → anomaly rank]
    D --> F[Time-domain]
    D --> G[Spectroscopy]
    E --> H[Validation<br/>inspection, injection-recovery]
    E --> I[Cross-match<br/>catalogues]
    E --> J[Multi-wavelength /<br/>multi-epoch]
    H & I & J --> K[(Candidate database<br/>SQLite, audited)]
    R[achird radio<br/>LOFAR, Apertif, ALMA ...] --> K
    T[achird hunter<br/>Roman catalogues] --> K
    K --> L[Reports & dossiers<br/>MD HTML PDF CSV ECSV FITS JSON]
```

## The parts

| Package | What it does |
|---|---|
| `achird.core` | errors, provenance and hashing, DQ dictionaries and masking, vocabularies, configuration |
| `achird.models` | one data model for all observatories: `Observation`, `LightCurve`, `Spectrum1D`, `SpectralCube`, with units, uncertainties, DQ flags, WCS and provenance |
| `achird.acquisition` | searches MAST (and, experimentally, ObsCore archives); downloads with checksum, resume, read-only storage and a provenance record |
| `achird.adapters` | reads Roman, JWST, Hubble, Euclid, Rubin, TESS, ESO, ALMA or generic FITS: one adapter per observatory, a registry and auto-detection |
| `achird.processing`, `achird.detection`, `achird.photometry` | background, PSF measurement, PSF-matched detection, segmentation and aperture photometry with uncertainties, morphology |
| `achird.anomaly` | ensemble anomaly ranking (Isolation Forest, LOF, robust Mahalanobis) and physical rule flags |
| `achird.pipeline` | `analyze`: the image pipeline that joins the previous two rows |
| `achird.validation` | injection-recovery completeness, positional and photometric accuracy, false positives; artefact inspection with evidence codes; matching and binomial statistics |
| `achird.crossmatch` | Gaia, SIMBAD, Pan-STARRS, 2MASS, AllWISE, unWISE, SDSS, NVSS, FIRST, ROSAT, any VizieR table or local catalogue, with uncertainty-scaled radii, proper motion, coverage, failure states and a cache |
| `achird.multiwavelength` | association of bands with upper limits, forced photometry, change between two epochs, difference images |
| `achird.time_domain` | Lomb-Scargle, box least squares, flares and dips, variability metrics |
| `achird.spectroscopy` | continuum, line detection, fitting and identification, moment maps of cubes |
| `achird.candidates` | SQLite catalogue of candidates with stable IDs, an enforced workflow, evidence and classification guards; nothing is deleted |
| `achird.reporting` | figures, reports and dossiers per candidate in Markdown, HTML and PDF |
| `achird.cli` | the command line: one module per group of commands in `achird --help` |
| `achird.workflows` | end-to-end workflows and the demo |
| `achird.tools` | the sub tools: which there are, and how `achird` starts them |
| `achird.transient_hunter` | [Achird Transient Hunter](../src/achird/transient_hunter/README.md) (`achird hunter`): unattended search of new Roman catalogues, with checks against known objects, a dashboard and phone alerts |
| `achird_radio`, in `toolbox/` | [Achird Radio](../toolbox/README.md) (`achird radio`): calibration, imaging, line cubes, polarisation, variables, transients and bursts in radio data, matched with other wavelengths. A package of its own, because part of it is C++ |

## 1. How data enters

```mermaid
flowchart TD
    U[User] -->|achird search / products| Q[Archive query<br/>MAST astroquery · ObsCore TAP pyvo]
    Q -->|product list with URLs| D[Safe downloader]
    D -->|HTTPS allowlist · Range resume · size + checksum ·<br/>magic-byte sniff · chmod read-only| F[(data/raw/file)]
    D --> S[file.achird.json sidecar<br/>+ manifest.jsonl]
    M[Manual download] --> F
    F --> R[open_dataset]
    S -.->|matching sha256 ⇒ OBSERVATION| R
    R -->|no sidecar ⇒ UNVERIFIED<br/>synthetic header ⇒ SYNTHETIC| K[DataKind]
```

* Only HTTPS hosts on `ARCHIVE_HOSTS` are contacted; redirects are re-checked and
  the token is dropped if the host changes. Tokens come only from environment variables
  and are redacted from logs and manifests.
* Executable file types are refused; files are never executed.
* The original file is never modified: arrays are made read-only, and the SHA-256
  is checked before and after reading (`IntegrityError` if it changed).

## 2. Adapters

`achird.adapters.base.ObservatoryAdapter` defines `identify(path) → score in [0, 1]`,
`open(path) → Dataset` and `describe()`; `register()` adds an adapter to the registry. The registry picks the highest-scoring adapter
(`open_dataset(path, adapter=None)`). Each adapter:

1. recognises its products (filename suffix + header keywords) and refuses unsupported ones with a reason;
2. reads science, uncertainty (converting variance/inverse variance → standard deviation), DQ;
3. attaches the instrument's DQ dictionary, WCS, unit, pixel scale, PSF/beam reference values — each as a `SourcedValue` (value + where it came from);
4. records a `ProvenanceRecord` (path, sha256, size, adapter version, reader, archive id).

## 3. Data model

```mermaid
classDiagram
    class Observation {
      science: ndarray (read-only)
      uncertainty, uncertainty_type
      dq, dq_dictionary
      wcs, wcs_kind
      unit, pixel_scale_arcsec: SourcedValue
      psf_fwhm_arcsec, beam, wavelength_um
      data_kind: OBSERVATION|UNVERIFIED|SIMULATION|SYNTHETIC
      provenance: ProvenanceRecord
      issues: ValidationIssue[]
    }
    class LightCurve { time, flux, flux_err, quality, time_scale }
    class Spectrum1D { spectral_axis, flux, uncertainty, mask }
    class SpectralCube { data, wcs, beam, spectral_unit }
```

## 4. Pipelines

```mermaid
flowchart LR
    O[Observation] --> M[DQ mask<br/>policy] --> B[Background2D<br/>+ refinement] --> P[PSF from bright<br/>isolated stars] --> Det[PSF-matched<br/>detection + deblend]
    Det --> Ph[Segment + aperture<br/>photometry, morphology] --> A[Anomaly ensemble<br/>+ rule flags] --> C[Candidate selection]
    C --> I[Inspection] --> W[write: catalogue, figures, reports]
```

`achird.pipeline.analyze()` returns an `AnalysisResult` (observation, catalog,
candidates, image, mask, background, segmentation, run_record). Every setting,
software version and the input checksum go into `run_record`.

Other pipelines take the same model objects: `time_domain.analyze_lightcurve`,
`spectroscopy.analyze_spectrum` / `cube_moments`, `multiwavelength.associate` /
`compare_epochs`, `validation.injection.run_injection_recovery`.

## 5. How candidates are generated

A catalogue row becomes a candidate when (a) its ensemble anomaly rank is in the
top `top_n` *and* ≥ `rank_threshold`, or (b) a science rule fires
(`HIGHLY_ELONGATED`, `EXTENDED_LOW_SURFACE_BRIGHTNESS`). Artefact rules
(`SHARPER_THAN_PSF`, `DQ_AFFECTED`, `EDGE`) are attached as warnings, never as
selection reasons. Sources below `min_snr` or with undefined features are not ranked (`rank_status`).

## 6. Validation

* `validation.inspection` — per-position evidence codes with values and thresholds → `artefact_evidence`.
* `validation.injection` — completeness, accuracy and false-positive estimates for the image.
* `crossmatch` — uncertainty-scaled radius `n·√(σ_src² + σ_cat² + σ_sys,obs² + σ_sys,cat² [+ σ_pm²])`, nearest counterpart with an ambiguity check per candidate, chance-coincidence probability from the local catalogue density.

## 7. Storage

SQLite (`candidates.store`): `candidates`, `detections`, `transitions`,
`evidence`, `classifications`, `notes`, `meta`. Triggers forbid `DELETE`.
`TRANSITION_RULES` encode who/what may move a candidate and which evidence kind is required;
`classification.check_classification` guards scientific classes by data kind,
status and evidence.

```mermaid
stateDiagram-v2
    [*] --> DETECTED
    DETECTED --> SCREENED: inspection
    SCREENED --> VALIDATED: clean inspection (software)\nor manual_review (person)
    VALIDATED --> CROSS_MATCHED: crossmatch evidence
    CROSS_MATCHED --> INVESTIGATED: person
    INVESTIGATED --> INDEPENDENTLY_REVIEWED: different person
    INDEPENDENTLY_REVIEWED --> PUBLICATION_READY: person
    DETECTED --> REJECTED
    SCREENED --> REJECTED
    VALIDATED --> INCONCLUSIVE
    REJECTED --> DETECTED: reopen (person)
```
(Every state can go to `REJECTED` or `INCONCLUSIVE`; only a few arrows are drawn.)

## 8. Reports

`reporting.document.Document` is a tiny document model (headings, paragraphs,
warnings, key-value lists, tables, images) rendered to Markdown, self-contained
HTML (images base64) and PDF (matplotlib `PdfPages`, no LaTeX). Every document
starts with the data kind and the scientific disclaimer and ends with the AI-assistance and ownership note.

## 9. Adding an observatory

See [adding_an_observatory.md](adding_an_observatory.md). In short: subclass
`ObservatoryAdapter`, implement `identify`/`open`, add a DQ dictionary if the
mission has one, register in `adapters/__init__.py`, add a layout fixture and tests.

## 10. Sub tools and the shared candidate database

`achird radio` and `achird hunter` are sub tools: larger tools with commands of
their own. `achird.tools` lists them and starts them. `achird` imports a sub tool
only when someone runs it, so its packages can be missing.

```mermaid
flowchart LR
    U[achird COMMAND] --> C[own commands<br/>analyze, discover, timeseries ...]
    U --> T{achird.tools}
    T -->|radio| R[Achird Radio<br/>achird_radio, in toolbox/]
    T -->|hunter| H[Achird Transient Hunter<br/>achird.transient_hunter]
    C -->|add_from_analysis| D[(candidates.db)]
    R -->|add| D
    H -->|add| D
```

* **One version.** ACHIRD and its sub tools have the same version number. A sub
  tool of another version is refused, because it could write to the database in
  another way. `tests/test_version.py` checks every place where the number is written.
* **One database.** `candidates.default_db()` gives the shared file. Finds in
  simulated data go in a database in the folder of the run (`candidates.run_db()`),
  because nothing can be deleted from the shared one.
* **One way in.** `CandidateStore.add()` takes `Find` objects. Every find has the
  checksum of its source, a data kind and the reason why it was selected, and
  starts as `DETECTED`. The checks of a radio workflow and of Achird Transient Hunter are stored
  as evidence, but not as an `inspection`: they concern the run or the position,
  so they validate no candidate by themselves.
* **What stays separate.** Achird Transient Hunter keeps its settings, dashboard, drafts
  and working database in `~/transient-hunter-data`. It keeps no checksums, so its
  finds are `UNVERIFIED`. Achird Radio keeps each run in its own folder.

To add a sub tool: write `main(argv, prog)`, put it in `achird.tools.TOOLS`, and
use `CandidateStore.add()` for what it selects.

### Inside Achird Transient Hunter

`cycle.run` does one cycle, and the other modules of `achird.transient_hunter` each do one part of it:

| Module | Part |
|---|---|
| `cli` | the commands `init`, `run`, `doctor`, `open` and `test-push` |
| `config`, `store` | `config.toml`; its working database |
| `archive`, `catalog` | finds and downloads catalogues on MAST; reads them and keeps a small copy |
| `detect` | ties the catalogues of a field to the newest one, and picks the sources that changed |
| `known`, `images` | checks with TNS, SIMBAD and Gaia; measures the best candidates in the images of both dates |
| `report` | the dashboard and the drafts of TNS reports |
| `cycle` | the order of these steps, alerts, and copying candidates to the shared database |

## 11. Extending

* New command: write `cmd_<name>(args)` in the module of `achird.cli` for its purpose, add it in `register()` there, and
  put its name in `GROUPS` in `achird/cli/__init__.py`. Import heavy packages inside the function, so that `achird --help` stays fast.
* New catalogue: add a `CatalogSpec` to `crossmatch/catalogs.py` (or `custom_vizier()` at runtime).
* New archive: add an entry to `acquisition/archives.ARCHIVES`, its host to `downloader.ARCHIVE_HOSTS`.
* New anomaly detector: extend `anomaly/ensemble.py` (`detectors` tuple) — keep fixed seeds.
* New report: build a `Document` and call `write(out, stem)`.
