"""Light curves and spectra: timeseries, spectrum."""

from __future__ import annotations

import sys

from achird.cli.common import print_json


def cmd_timeseries(args):
    from achird.adapters.base import open_dataset
    from achird.reporting.reports import write_timeseries_report
    from achird.time_domain.analysis import TimeSeriesConfig, analyze_lightcurve, read_csv_lightcurve

    lc = (
        read_csv_lightcurve(args.file, args.time_col, args.flux_col, args.err_col)
        if args.file.lower().endswith(".csv")
        else open_dataset(args.file, adapter=args.adapter)
    )
    ts = analyze_lightcurve(
        lc,
        TimeSeriesConfig(
            detrend_window_d=args.window,
            min_period_d=args.min_period,
            max_period_d=args.max_period,
            event_sigma=args.event_sigma,
        ),
    )
    paths = write_timeseries_report(ts, args.out)
    print_json(
        {
            "lomb_scargle": {
                k: ts["lomb_scargle"][k] for k in ("best_period_d", "power", "false_alarm_probability")
            },
            "bls": {k: ts["bls"].get(k) for k in ("period_d", "depth", "depth_snr", "duration_h")},
            "events": len(ts["events"]),
            "report": str(paths["report_html"]),
        }
    )
    return 0


def cmd_spectrum(args):
    from achird.adapters.base import open_dataset
    from achird.models.spectrum import SpectralCube, Spectrum1D
    from achird.reporting.reports import write_cube_report, write_spectrum_report
    from achird.spectroscopy.analysis import SpectrumConfig, analyze_spectrum, cube_moments

    ds = open_dataset(args.file, adapter=args.adapter)
    if isinstance(ds, SpectralCube):
        mom = cube_moments(ds, n_sigma=args.n_sigma)
        paths = write_cube_report(mom, args.out)
        print_json(
            {
                "type": "cube",
                "velocity_range_kms": mom["velocity_range_kms"],
                "report": str(paths["report_html"]),
            }
        )
    elif isinstance(ds, Spectrum1D):
        sp = analyze_spectrum(ds, SpectrumConfig(n_sigma=args.n_sigma, redshift=args.redshift))
        paths = write_spectrum_report(sp, args.out)
        print_json(
            {
                "type": "spectrum",
                "lines": [
                    {k: ln.get(k) for k in ("type", "centre", "fwhm", "peak_snr")}
                    | {"identifications": [i["line"] for i in ln["identifications"]]}
                    for ln in sp["lines"]
                ],
                "identification_note": sp["identification_note"],
                "report": str(paths["report_html"]),
            }
        )
    else:
        print(f"{type(ds).__name__} is not a spectrum or cube.", file=sys.stderr)
        return 2
    return 0


def register(add) -> None:
    s = add("timeseries", cmd_timeseries, "light-curve analysis (FITS light curve or CSV)")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--adapter")
    s.add_argument("--time-col", default="time")
    s.add_argument("--flux-col", default="flux")
    s.add_argument("--err-col", default="flux_err")
    s.add_argument("--window", type=float, default=1.0, help="detrending window [d]")
    s.add_argument("--min-period", type=float)
    s.add_argument("--max-period", type=float)
    s.add_argument("--event-sigma", type=float, default=4.0)
    s = add("spectrum", cmd_spectrum, "1-D spectrum lines or cube moments")
    s.add_argument("file")
    s.add_argument("--out", required=True)
    s.add_argument("--adapter")
    s.add_argument("--n-sigma", type=float, default=5.0)
    s.add_argument("--redshift", type=float, default=0.0)
