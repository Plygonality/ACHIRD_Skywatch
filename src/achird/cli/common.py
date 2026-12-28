"""What the command modules share."""

from __future__ import annotations

import json


def print_json(obj) -> None:
    from achird.core.jsonutil import json_safe

    print(json.dumps(json_safe(obj), indent=2, ensure_ascii=False))


def analysis_options(s) -> None:
    """The options that :func:`analysis_settings` reads."""
    s.add_argument("--config", help="JSON/YAML analysis settings")
    s.add_argument(
        "--threshold", dest="threshold_sigma", type=float, help="detection threshold in sigma (default 3)"
    )
    s.add_argument("--dq-policy", dest="dq_policy", choices=["DEFAULT", "EXCLUDE_NONZERO", "INCLUDE_ALL"])
    s.add_argument(
        "--kernel-fwhm", dest="kernel_fwhm_px", type=float, help="force the detection kernel FWHM [px]"
    )
    s.add_argument(
        "--tile-size", dest="tile_size", type=int, help="work in overlapping tiles of this many pixels"
    )
    s.add_argument("--adapter", help="force an adapter (see 'achird observatories')")


def analysis_settings(args):
    """The analysis configuration from ``--config``, with the options given on the command line on top."""
    from achird.core.config import analysis_config, load_config_file

    data = load_config_file(args.config) if getattr(args, "config", None) else {}
    for key in ("threshold_sigma", "dq_policy", "kernel_fwhm_px", "n_pixels", "tile_size"):
        val = getattr(args, key, None)
        if val is not None:
            data[key] = val
    return analysis_config(data)
