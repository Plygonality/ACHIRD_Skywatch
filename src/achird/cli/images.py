"""Images: analyze, discover, inject, inspect-candidate, crossmatch, compare."""

from __future__ import annotations

import sys
from pathlib import Path

from achird.cli.common import analysis_options, analysis_settings, print_json


def cmd_analyze(args):
    from achird.pipeline import analyze

    result = analyze(args.file, analysis_settings(args), adapter=args.adapter)
    paths = result.write(args.out, cutouts=args.cutouts)
    print_json(
        {
            "sources": len(result.catalog),
            "candidates": len(result.candidates),
            "data_kind": result.observation.data_kind.value,
            "report": str(paths.get("report_html")),
        }
    )
    return 0


def cmd_discover(args):
    from achird.workflows import discover

    catalogs = args.catalogs.split(",") if args.crossmatch else None
    print_json(
        discover(
            args.file,
            args.out,
            db=args.db,
            config=analysis_settings(args),
            crossmatch_catalogs=catalogs,
            inject=args.inject,
        )
    )
    return 0


def cmd_inject(args):
    from achird.adapters.base import open_dataset
    from achird.pipeline import analyze
    from achird.reporting.reports import write_injection_report
    from achird.validation.injection import InjectionConfig, run_injection_recovery

    obs = open_dataset(args.file, adapter=args.adapter)
    cfg = analysis_settings(args)
    base = analyze(obs, cfg)
    icfg = InjectionConfig(
        n_per_trial=args.n,
        n_trials=args.trials,
        seed=args.seed,
        snr_min=args.snr_min,
        snr_max=args.snr_max,
        add_poisson=args.poisson,
    )
    if args.psf:
        from astropy.io import fits

        icfg.psf_image = fits.getdata(args.psf)
    rep = run_injection_recovery(obs, icfg, cfg, baseline=base)
    paths = write_injection_report(rep, args.out)
    print_json(
        {
            "overall": rep["overall"],
            "flux_at_50pct_completeness": rep["flux_at_50pct_completeness"],
            "report": str(paths["report_html"]),
        }
    )
    return 0


def cmd_inspect_candidate(args):
    from achird.pipeline import analyze
    from achird.validation.inspection import inspect_position

    r = analyze(args.file, analysis_settings(args), adapter=args.adapter)
    row = None
    if len(r.catalog):
        d = (r.catalog["x_centroid"] - args.x) ** 2 + (r.catalog["y_centroid"] - args.y) ** 2
        if d.min() <= 9:
            row = r.catalog.loc[d.idxmin()].to_dict()
    ins = inspect_position(
        r.observation,
        args.x,
        args.y,
        image=r.image,
        psf_fwhm_px=r.run_record.get("psf_fwhm_px_used"),
        rms=r.background.median_rms,
        row=row,
    )
    print_json(ins.to_dict())
    return 0


def cmd_crossmatch(args):
    import pandas as pd

    from achird.core.services import Services
    from achird.crossmatch import MatchSettings, crossmatch, local_catalog
    from achird.reporting.reports import write_crossmatch_report

    cands = pd.read_csv(args.candidates)
    catalogs: list = [c for c in args.catalogs.split(",") if c]
    local = {}
    for item in args.local or []:
        key, _, path = item.partition("=")
        spec = local_catalog(key)
        catalogs.append(spec)
        local[key] = (
            pd.read_csv(path) if path.endswith(".csv") else __import__("astropy.table").table.Table.read(path)
        )
    xm = crossmatch(
        cands,
        catalogs,
        obs_epoch=args.epoch,
        local_tables=local,
        settings=MatchSettings(n_sigma=args.n_sigma, max_radius_arcsec=args.max_radius),
        field_radius_arcsec=args.field_radius,
        refresh=args.refresh,
        services=Services(args.timeout, args.retries),
    )
    unfinished = int(xm["summary"]["status"].isin(["QUERY_FAILED", "NOT_QUERIED"]).sum())
    if unfinished:
        print(
            f"{unfinished} checks could not be finished. Run the same command again to repeat only those.",
            file=sys.stderr,
        )
    paths = write_crossmatch_report(xm, args.out)
    print_json(
        {
            "status_counts": xm["summary"].groupby(["catalog", "status"]).size().to_dict()
            if len(xm["summary"])
            else {},
            "unfinished_checks": unfinished,
            "report": str(paths["report_html"]),
            "interpretation": xm["interpretation"],
        }
    )
    return 0


def cmd_compare(args):
    from achird.multiwavelength.compare import associate, compare_epochs
    from achird.pipeline import analyze

    cfg = analysis_settings(args)
    results = [analyze(f, cfg) for f in args.files]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.mode == "epochs":
        if len(results) != 2:
            print("epochs mode needs exactly two files", file=sys.stderr)
            return 2
        df = compare_epochs(results[0], results[1], n_sigma=args.n_sigma, allow_mixed=args.allow_mixed)
        df.to_csv(out / "epoch_comparison.csv", index=False)
        print_json(
            {
                "counts": df["change_class"].value_counts().to_dict(),
                "systematics": df.attrs.get("systematics"),
                "note": df.attrs.get("note"),
                "table": str(out / "epoch_comparison.csv"),
            }
        )
    else:
        df = associate(results)
        df.to_csv(out / "association.csv", index=False)
        print_json(
            {
                "sources": len(df),
                "detected_in": df["detected_in"].value_counts().to_dict(),
                "bands": df.attrs.get("bands"),
                "table": str(out / "association.csv"),
            }
        )
    return 0


def register(add) -> None:
    s = add("analyze", cmd_analyze, "detect sources, rank anomalies, write reports")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--cutouts", type=int, default=25)
    analysis_options(s)
    s = add(
        "discover",
        cmd_discover,
        "analyse + inspect + register candidates (+ optional cross-match / injection)",
    )
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument(
        "--db",
        default="default",
        help="candidate database; by default the one that all ACHIRD tools share, "
        "and for simulated data one in the output folder",
    )
    s.add_argument("--crossmatch", action="store_true", help="query catalogues (network)")
    s.add_argument("--catalogs", default="gaia_dr3,simbad")
    s.add_argument("--inject", action="store_true", help="also run injection-recovery")
    analysis_options(s)
    s = add("inject", cmd_inject, "injection-recovery completeness test")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--n", type=int, default=40, help="sources per trial")
    s.add_argument("--trials", type=int, default=3)
    s.add_argument("--seed", type=int, default=1234)
    s.add_argument("--snr-min", type=float, default=2.0)
    s.add_argument("--snr-max", type=float, default=50.0)
    s.add_argument("--psf", help="PSF image FITS (e.g. from STPSF); default Gaussian at measured FWHM")
    s.add_argument("--poisson", action="store_true", help="add shot noise (count units only)")
    analysis_options(s)
    s = add("inspect-candidate", cmd_inspect_candidate, "artefact checks at one pixel position")
    s.add_argument("file")
    s.add_argument("--x", type=float, required=True)
    s.add_argument("--y", type=float, required=True)
    analysis_options(s)
    s = add("crossmatch", cmd_crossmatch, "match a candidates CSV (ra, dec, pos_err_arcsec) to catalogues")
    s.add_argument("candidates")
    s.add_argument("--out", required=True)
    s.add_argument("--catalogs", default="gaia_dr3,simbad,ps1,2mass,allwise")
    s.add_argument("--timeout", type=float, help="seconds to wait for one query (default 45)")
    s.add_argument("--retries", type=int, help="how often to try again when a service fails (default 2)")
    s.add_argument(
        "--local", action="append", metavar="KEY=PATH", help="offline catalogue table (csv/ecsv/fits)"
    )
    s.add_argument("--epoch", type=float, help="observation epoch (decimal year) for proper motion")
    s.add_argument("--n-sigma", type=float, default=3.0)
    s.add_argument("--max-radius", type=float, default=10.0)
    s.add_argument("--field-radius", type=float, default=60.0)
    s.add_argument("--refresh", action="store_true", help="ignore the query cache")
    s = add("compare", cmd_compare, "compare epochs or associate bands")
    s.add_argument("files", nargs="+")
    s.add_argument("--out", required=True)
    s.add_argument("--mode", choices=["epochs", "bands"], default="epochs")
    s.add_argument("--n-sigma", type=float, default=5.0)
    s.add_argument("--allow-mixed", action="store_true")
    analysis_options(s)
