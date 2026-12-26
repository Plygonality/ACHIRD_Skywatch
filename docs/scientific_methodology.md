# Scientific methodology and integrity

## What ACHIRD looks for

ACHIRD helps you *find and vet* things worth a closer look:

* **Transients and variables**: sources that appear, vanish or change between
  epochs; flares, eclipses and periodic signals in light curves.
* **Unusual morphologies**: arcs (possible gravitational lensing), very
  elongated or low-surface-brightness objects, sources sharper or broader than
  the PSF.
* **Uncatalogued sources**: detections without a counterpart in the queried
  catalogues *within their coverage and depth* (a reason to look, not a claim).
* **Multi-wavelength oddities**: objects seen in one band but not another,
  with proper upper limits.
* **Spectral features**: emission or absorption lines, kinematics in cubes.
* **Radio sources**: variable and transient sources, single pulses, unusual
  radio spectra, polarised sources, and radio sources without a counterpart.

Most candidates turn out to be artefacts or known objects. ACHIRD's job is to
make that elimination fast, documented and reproducible.

## Principles

1. **Original data are immutable.** Read-only arrays; checksums before and after reading; outputs never go into the input folder.
2. **Every number has a source.** Pixel scale, PSF, units and uncertainties carry where they came from (`SourcedValue`); missing stays missing.
3. **Data kind is conservative.** `OBSERVATION` only with a matching acquisition record; otherwise `UNVERIFIED`; `SYNTHETIC`/`SIMULATION` always shown.
4. **Rankings are not probabilities.** `anomaly_rank` is a within-image percentile.
5. **Absence of evidence is reported as such.** `NO_MATCH`, `UPPER_LIMIT`, `NOT_COVERED`, `QUERY_FAILED` and `NOT_EVALUATED` are separate states.
6. **Reproducibility.** Fixed random seeds, settings and versions in `run_record.json`, input SHA-256, cached catalogue queries with their query metadata.
7. **People decide.** Software may screen, validate clean detections and record cross-matches; investigation, review and classification beyond the software ceiling need named people, and independent review needs a different person.

## Methods (summary)

| Stage | Method | Key reference |
|---|---|---|
| Background | `photutils.Background2D`, sigma-clipped median, source-masked refinement | Bertin & Arnouts 1996 (SExtractor approach) |
| PSF | FWHM from bright, isolated, unflagged sources (median), Gaussian model | — |
| Detection | Convolution with the PSF-matched Gaussian kernel, threshold n·σ, ≥ n_pixels, deblending | photutils |
| Photometry | Segment sums and circular apertures (r = FWHM) with propagated uncertainties | photutils |
| Anomalies | Isolation Forest, Local Outlier Factor, robust Mahalanobis (MinCovDet) → mean percentile rank | Liu+ 2008; Breunig+ 2000; Rousseeuw 1984 |
| Cross-match | uncertainty-scaled radius, proper-motion propagation, chance probability `1 − exp(−πr²ρ)` | — |
| Completeness intervals | Wilson; Clopper-Pearson | Wilson 1927; Clopper & Pearson 1934 |
| Periods | Lomb-Scargle with Baluev FAP; box least squares | VanderPlas 2018; Kovács+ 2002 |
| Spectra | running-median continuum, Gaussian line fits, equivalent widths | — |

## Known limitations

* Detection, photometry and morphology are classical (segmentation + apertures),
  not PSF-fitting; crowded fields and blended sources are measured less well.
* The PSF is approximated by a Gaussian of the measured FWHM; real PSFs have
  wings and spikes. `achird inject --psf` accepts a model PSF image.
* SNR assumes uncorrelated noise; drizzled/resampled mosaics and radio images
  have correlated noise, flagged in `snr_caveat`.
* Anomaly ranks are relative to the sources in the same image.
* Catalogue matching is positional only; coverage footprints are approximate
  (declination limits) and depth differences are not modelled.
* Two-epoch comparisons do not PSF-match; moving objects and artefacts appear as changes.
* The Lomb-Scargle false-alarm probability assumes white noise.
* Adapters were validated against documented layouts, not yet against
  archive downloads in CI ([observatories](observatories.md)).
* Euclid flag bits are treated as opaque until a verified dictionary is added.
* Two tools that find the same object give two candidates. `achird candidates list`
  shows both positions; ACHIRD does not merge them by itself.

The limits of [Achird Radio](../toolbox/README.md#limits) and
[Achird Transient Hunter](../src/achird/transient_hunter/README.md#what-it-does-not-do)
are in their own READMEs.

## Validation status of this software

* Unit and integration tests on synthetic scenes with known truth (`pytest`).
* Adapters tested on documented file layouts; **not yet on archive downloads**.
* No result from ACHIRD has been scientifically validated against real observations yet; treat outputs accordingly.
