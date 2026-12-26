"""Try it and check it: demo, generate-demo, doctor."""

from __future__ import annotations

import sys
from pathlib import Path

from achird.cli.common import print_json


def cmd_doctor(args):
    from achird.workflows import doctor

    rep = doctor()
    print_json(rep)
    return 0 if rep["status"] == "OK" else 1


def cmd_generate_demo(args):
    from achird.synthetic import make_demo_dataset

    paths = make_demo_dataset(args.out)
    print_json({k: str(v) for k, v in paths.items()})
    print("\nThese files are SYNTHETIC. They are for learning and testing, not science.", file=sys.stderr)
    return 0


def cmd_demo(args):
    from achird.workflows import run_demo

    steps = run_demo(args.out)
    print_json(steps)
    print(
        f"\nOpen {Path(args.out) / 'analysis_epoch1' / 'report.html'} in a browser to see the report.",
        file=sys.stderr,
    )
    return 0


def register_doctor(add) -> None:
    add("doctor", cmd_doctor, "check the installation (no network access)")


def register_demo(add) -> None:
    s = add("generate-demo", cmd_generate_demo, "write the synthetic demonstration data set")
    s.add_argument("out", nargs="?", default="achird_demo_data")
    s = add("demo", cmd_demo, "run every module on synthetic data (offline)")
    s.add_argument("--out", default="achird_demo")
