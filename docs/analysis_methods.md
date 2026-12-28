# Analysis methods

| Module | Input | Method | Main outputs |
|---|---|---|---|
| `processing.background` | image, mask | `Background2D` (sigma-clipped median, box ≈ 1/8 of the shorter side, 8–64 px), refined with sources masked; documented fallbacks | background, RMS map, `method` string |
| `processing.psf` | background-subtracted image | Gaussian fits to the cores of bright, isolated, round, unsaturated stars; the densest group of widths. Used if it is within 0.6 to 1.7 × the instrument reference value (without one: if at least 8 stars agree within 12%); otherwise the reference value or a 2.8 px kernel, with a warning | measured value, value used, reason |
| `detection.sources` | background-subtracted image | Gaussian kernel at the PSF FWHM, threshold n·σ (default 3), min. pixels ½ PSF core area, deblending; segments above 125 × FWHM² are searched again above the local background and noise (boxes of 6 × FWHM); optional tiles | segmentation map |
| `photometry.catalog` | segmentation | `SourceCatalog`: centroids, segment flux, aperture flux (r = FWHM), shape, Gini, concentration, SNR, errors; RA/Dec via WCS | `catalog` |
| `anomaly.ensemble` | catalogue features (log flux, log area, axis ratio, eccentricity, Gini, concentration, peak fraction, log FWHM/PSF) | Isolation Forest, LOF, MinCovDet Mahalanobis on standardised features; mean percentile rank; physical rule flags | `anomaly_rank`, `rank_status`, `rule_flags`, `selection_reasons` |
| `validation.inspection` | position | DQ, edge, uncertainty, background, sharpness, axis-aligned elongation, flat-top, PSF residual | evidence codes |
| `validation.injection` | image | inject PSF sources, re-run pipeline, Hungarian matching; a source that was there before does not count | completeness per flux, local SNR and crowding, outcome per injection, accuracy, false positives |
| `crossmatch` | candidates | cone queries, uncertainty-scaled radius, proper motion, coverage, chance probability | statuses per catalogue |
| `multiwavelength.compare` | several results | sky association within the largest FWHM, forced aperture photometry and n-σ upper limits; epoch comparison at n-σ significance, with a systematic error from the scatter of the stable sources and an edge margin of 3 × FWHM plus half the source size | association / change tables |
| `time_domain.analysis` | light curve | quality mask, running-median detrend, Lomb-Scargle (Baluev FAP), BLS (odd/even depth check, harmonics), event finding and merging, ephemeris tagging | periods, transits, flares/dips, metrics |
| `spectroscopy.analysis` | spectrum / cube | running-median continuum, peak finding at n-σ, Gaussian fits, EW, tentative identification against a line list from 0.12 to 35 µm, in air or vacuum like the spectrum (± redshift); cube moments 0/1/2 with an n-σ mask | lines, moment maps |

Details and caveats are in each module's docstring.
