# Roadmap

| Status | Item |
|---|---|
| Done (0.1.0) | shared data model; 10 adapters; image pipeline; injection-recovery; inspection; cross-matching; multi-wavelength and epoch comparison; light curves; spectra and cubes; candidate catalogue; reports; MAST acquisition; CLI; CI |
| Done (0.1.1) | one tool with two sub tools, Achird Radio and Achird Transient Hunter, that share one candidate database and one version number |
| Done (0.1.2) | two fixes: candidates in more than six filters, and errors for a wrong status or class; the code and the documentation in one style |
| Done (0.1.3) | crowded images: PSF from stars, speed, injection recovery; fewer false changes between epochs; time limits and honest answers for every catalogue; mid-infrared lines; fluxes of extended radio sources; a benchmark for the transient hunter |
| Next | live tests against public MAST/ESO/ALMA products; full JWST GWCS via `stdatamodels`; Roman L3 context joins; PSF-fitting photometry option |
| From experimental to stable | ObsCore archives (ESO, ALMA, CADC, IRSA, HEASARC, Euclid); verified Euclid flag dictionary |
| Planned | Rubin RSP/Butler access and alert streams; PSF-matched image differencing; SED fitting; optional local web GUI (evaluated, not started: the CLI and HTML reports cover current needs) |
