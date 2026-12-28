"""ACHIRD command-line interface.

Run ``achird --help`` or ``achird <command> --help``. Every command writes
only into the output folder you give it; input files are never modified. The commands
are in one module per purpose; each module registers its own arguments.
"""

from __future__ import annotations

import argparse
import sys

from achird.cli import candidates, data, files, images, signals, trial
from achird.version import __version__

# What `achird --help` shows, by purpose. Every command has to be in here once.
GROUPS = (
    ("Find and download data", ("search", "products", "download", "verify", "cutout")),
    ("Look at a file", ("inspect", "metadata", "validate", "observatories")),
    ("Images", ("analyze", "discover", "inject", "inspect-candidate", "crossmatch", "compare")),
    ("Light curves and spectra", ("timeseries", "spectrum")),
    ("Candidates from every tool", ("candidates",)),
    ("Try it and check it", ("demo", "generate-demo", "doctor")),
)


def _overview(about: dict[str, str]) -> str:
    """The commands by purpose, for the end of the help text."""
    from achird.tools import TOOLS

    groups = [(title, {n: about[n] for n in names}) for title, names in GROUPS]
    groups.insert(
        -2, ("Sub tools, with commands of their own", {n: f"{t.name}: {t.about}" for n, t in TOOLS.items()})
    )
    lines = [
        line
        for title, rows in groups
        for line in (f"{title}:", *(f"  {n:<19}{text}" for n, text in rows.items()), "")
    ]
    return "\n".join([*lines, "achird COMMAND --help explains one command."])


def build_parser() -> argparse.ArgumentParser:
    # Global options are accepted before or after the command name.
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument(
        "-v", "--verbose", action="count", default=argparse.SUPPRESS, help="more log output (-v, -vv)"
    )
    common.add_argument(
        "-q", "--quiet", action="store_true", default=argparse.SUPPRESS, help="only warnings and errors"
    )
    common.add_argument("--log-file", default=argparse.SUPPRESS, help="also write the log to this file")
    p = argparse.ArgumentParser(
        prog="achird",
        parents=[common],
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description="ACHIRD - Archive Candidate Hunting, Inspection, Ranking and Detection",
    )
    # No p.set_defaults() for these: the action objects are shared with every
    # subparser, so a default here would overwrite a flag given before the command.
    p.add_argument("--version", action="version", version=f"achird {__version__}")
    sp = p.add_subparsers(dest="command", metavar="COMMAND", help="one of the commands below")
    about = {}

    def add(name, func, help_):
        about[name] = help_
        s = sp.add_parser(name, description=help_, parents=[common])
        s.set_defaults(func=func)
        return s

    # argparse lists the commands in this order when someone types one that does not exist
    trial.register_doctor(add)
    files.register_observatories(add)
    trial.register_demo(add)
    files.register(add)
    images.register(add)
    signals.register(add)
    data.register(add)
    candidates.register(add, common)
    p.epilog = _overview(about)
    return p


def main(argv: list[str] | None = None) -> int:
    from achird.core.config import setup_logging
    from achird.core.errors import AchirdError
    from achird.tools import TOOLS
    from achird.tools import run as run_tool

    argv = sys.argv[1:] if argv is None else list(argv)
    if argv and argv[0] in TOOLS:
        return run_tool(argv[0], argv[1:])
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "func", None):
        parser.print_help()
        return 0
    for name, default in (("verbose", 0), ("quiet", False), ("log_file", None)):
        if not hasattr(args, name):
            setattr(args, name, default)
    setup_logging(-1 if args.quiet else args.verbose, args.log_file)
    import warnings

    if not args.verbose:
        warnings.filterwarnings("ignore", category=UserWarning, module="astropy")
        from astropy.utils.exceptions import AstropyWarning

        warnings.filterwarnings("ignore", category=AstropyWarning)
    try:
        return int(args.func(args) or 0)
    except AchirdError as exc:
        print(f"ERROR ({type(exc).__name__}): {exc}", file=sys.stderr)
        return 2
    except FileNotFoundError as exc:
        print(f"ERROR: file not found: {exc.filename or exc}", file=sys.stderr)
        return 2
    except BrokenPipeError:  # output piped into e.g. 'head'
        import os

        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return 0
    except KeyboardInterrupt:
        print("Interrupted.", file=sys.stderr)
        return 130
    except OSError as exc:  # includes requests/urllib3 connection errors
        if args.verbose:
            raise
        name = type(exc).__name__
        print(
            f"ERROR ({name}): {str(exc)[:400]}\n"
            "If this is a network problem: check your internet connection, proxy or firewall, and the "
            "archive's status page; then retry. Run with -v for the full traceback.",
            file=sys.stderr,
        )
        return 3
