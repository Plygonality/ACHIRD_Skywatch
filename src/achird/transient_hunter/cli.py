"""The commands of Achird Transient Hunter: ``achird hunter`` and ``hunter``."""

from __future__ import annotations

import argparse
import importlib.util
import logging
import logging.handlers
import os
import sys
import time
import webbrowser
from pathlib import Path

from . import config
from .store import Store

log = logging.getLogger("hunter")


def missing_dependency() -> str | None:
    """Message naming the extra to install, or None. The command exists even without the extra."""
    from achird.core.errors import OptionalDependencyError

    for package in ("astroquery", "pyarrow", "requests"):
        if importlib.util.find_spec(package) is None:
            return str(OptionalDependencyError(package, "transient-hunter", "Transient Hunter"))
    return None


def lock(home: Path) -> Path | None:
    """Create the lock file, or return None when another cycle holds it."""
    path = home / "hunter.lock"
    if path.exists() and time.time() - path.stat().st_mtime > 6 * 3600:
        path.unlink()  # left behind by a crash or power cut
    try:
        os.close(os.open(path, os.O_CREAT | os.O_EXCL))
        return path
    except FileExistsError:
        return None


def _set_up_log(home: Path) -> None:
    handlers: list[logging.Handler] = [
        logging.handlers.RotatingFileHandler(
            home / "hunter.log", maxBytes=2_000_000, backupCount=2, encoding="utf-8"
        )
    ]
    if sys.stderr:  # pythonw has none
        handlers.append(logging.StreamHandler())
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s", handlers=handlers)


def main(argv: list[str] | None = None, prog: str = "hunter") -> int:
    p = argparse.ArgumentParser(
        prog=prog,
        description=(
            "Achird Transient Hunter: watch Roman's public source catalogues for anything that appears, "
            "vanishes or changes."
        ),
    )
    p.add_argument(
        "--home", default=os.environ.get("HUNTER_HOME", str(Path.home() / "transient-hunter-data"))
    )
    p.add_argument("cmd", choices=["init", "doctor", "run", "open", "test-push", "compare-again"])
    args = p.parse_args(argv)
    if args.cmd in ("doctor", "run", "test-push"):
        problem = missing_dependency()
        if problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 2
    home = Path(args.home)
    settings = config.init(home)
    cfg = config.load(home)
    _set_up_log(home)
    if args.cmd == "init":
        print(
            f"Settings: {settings}\nPhone alerts: subscribe to this topic in the ntfy app: "
            f"{cfg['alert']['ntfy_topic']}"
        )
    elif args.cmd == "open":
        webbrowser.open((home / "dashboard.html").as_uri())
    elif args.cmd == "test-push":
        from .cycle import push

        sent = push(cfg, "Transient Hunter", "Test alert. Notifications work.")
        print("sent" if sent else "failed, see hunter.log")
    elif args.cmd == "compare-again":
        from .cycle import compare_again

        print(f"The next cycle compares {compare_again(Store(home))} catalogues again, without downloads.")
    elif args.cmd == "doctor":
        return doctor(home, cfg)
    else:
        return run(home, cfg)
    return 0


def run(home: Path, cfg: dict) -> int:
    """One cycle, unless another one is still running."""
    held = lock(home)
    if not held:
        log.info("another cycle is still running")
        return 0
    try:
        from . import archive, cycle

        cycle.run(Store(home), cfg, archive.Mast())
    except Exception:
        log.exception("cycle failed")
        return 1
    finally:
        held.unlink(missing_ok=True)
    return 0


def doctor(home: Path, cfg: dict) -> int:
    """Check each live service once, with real requests."""
    from . import archive, catalog, known

    exposures = []

    def search():
        exposures.extend(archive.Mast().exposures((cfg["search"]["programs"] or [1049])[:1]))
        if not exposures:
            raise RuntimeError("no imaging exposures found")
        return f"{len(exposures)} detector exposures"

    def catalogue():
        mast, raw = archive.Mast(), home / "doctor.parquet"
        try:
            for exposure in exposures[:5]:
                if mast.fetch(exposure["name"], raw):
                    return f"{catalog.slim(raw, home / 'doctor.npz')[0]} sources in {exposure['name']}"
            raise RuntimeError("none of 5 exposures has a source catalogue")
        finally:
            raw.unlink(missing_ok=True)
            (home / "doctor.npz").unlink(missing_ok=True)

    def tns():
        if not cfg["tns"]["user_id"]:
            raise RuntimeError("set tns.user_id and tns.user_name in config.toml")
        known.tns_refresh(home, cfg["tns"])
        note = known.tns_match(home, 150.162047, 2.117035)[0]
        if "2026anlz" not in note:
            raise RuntimeError(f"expected AT 2026anlz at the T1-02 position, got: {note}")
        return note

    def stars():
        notes = known.stars(150.162047, 2.117035)[0]
        if any("not checked" in note for note in notes.values()):
            raise RuntimeError(str(notes))
        return notes

    failed = 0
    for name, check in (
        ("MAST search", search),
        ("MAST catalogue", catalogue),
        ("TNS, tested on T1-02", tns),
        ("SIMBAD and Gaia", stars),
    ):
        try:
            print(f"OK    {name}: {check()}")
        except Exception as e:
            failed += 1
            print(f"FAIL  {name}: {type(e).__name__}: {e}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
