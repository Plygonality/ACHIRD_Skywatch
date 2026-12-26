"""Candidates from every tool: the subcommands of ``achird candidates``."""

from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

from achird.cli.common import print_json


def cmd_candidates(args):
    from achird.candidates import CandidateStore

    logging.getLogger("achird").info("Candidate database: %s", args.db)
    return args.run(CandidateStore(args.db), args)


def list_(store, args):
    df = store.list(status=args.status.split(",") if args.status else None)
    cols = [
        "candidate_id",
        "designation",
        "status",
        "scientific_class",
        "data_kind",
        "observatory",
        "anomaly_rank",
        "snr",
        "selection_reason",
    ]
    text = {"anomaly_rank": lambda v: f"{v:.2f}", "snr": lambda v: f"{v:.1f}"}
    show = df[cols].apply(lambda c: c.map(lambda v: "-" if v is None or v != v else text.get(c.name, str)(v)))
    print(show.to_string(index=False) if len(df) else "(no candidates)")


def add_rows(store, args):
    from achird.candidates import from_table

    finds = from_table(
        args.table,
        args.reason,
        args.where,
        ra=args.ra_col,
        dec=args.dec_col,
        snr=args.snr_col,
        observatory=args.observatory,
        instrument=args.instrument,
        filter=args.filter,
    )
    if len(finds) > args.max_rows and not args.yes:
        print(
            f"{len(finds)} rows selected (> --max-rows {args.max_rows}). Candidates cannot be deleted. "
            "Select fewer rows with --where, or confirm with --yes.",
            file=sys.stderr,
        )
        return 2
    done = (
        store.add(finds, f"hand from {Path(args.table).name}", f"table:{finds[0].source_sha256}")
        if finds
        else []
    )
    print(f"{len(done)} rows selected, {sum(new for _, new in done)} new candidates in {args.db}")


def show(store, args):
    print_json(store.get(args.id))


def history(store, args):
    print(store.history(args.id).to_string(index=False))


def add_evidence(store, args):
    payload = json.loads(Path(args.payload).read_text()) if args.payload else None
    print_json({"evidence_id": store.add_evidence(args.id, args.kind, args.summary, payload, args.actor)})


def set_status(store, args):
    store.transition(args.id, args.status, args.reason, args.actor, [int(i) for i in args.evidence or []])
    print(f"{args.id}: {store.get(args.id)['status']}")


def classify(store, args):
    store.classify(args.id, args.cls, args.justification, args.actor, [int(i) for i in args.evidence or []])
    print(f"{args.id}: {store.get(args.id)['scientific_class']}")


def add_note(store, args):
    store.add_note(args.id, args.text, args.author)
    print("note added")


def export(store, args):
    print(store.export(args.path))


def dossier(store, args):
    from achird.reporting.reports import write_dossier

    print_json({k: str(v) for k, v in write_dossier(store, args.id, args.out).items()})


def report(store, args):
    from achird.reporting.reports import write_candidate_catalogue_report

    print_json({k: str(v) for k, v in write_candidate_catalogue_report(store, args.out).items()})


def register(add, common) -> None:
    from achird.candidates.store import default_db

    c = add("candidates", cmd_candidates, "manage the persistent candidate catalogue")
    c.add_argument(
        "--db", default=default_db(), help="by default the one that all ACHIRD tools share: %(default)s"
    )
    subcommands = c.add_subparsers(dest="cand_cmd", required=True)

    def sub(name, run, **kw):
        x = subcommands.add_parser(name, parents=[common], **kw)
        x.set_defaults(run=run)
        return x

    x = sub("list", list_)
    x.add_argument("--status")
    x = sub(
        "add",
        add_rows,
        description="Add rows of a table (CSV, ECSV, FITS or VOTable) that you selected yourself.",
    )
    x.add_argument("table")
    x.add_argument("--reason", required=True, help="why these rows are unusual")
    x.add_argument("--where", help='which rows, for example: "alpha < -1.3"')
    x.add_argument("--observatory", default="")
    x.add_argument("--instrument", default="")
    x.add_argument("--filter", default="")
    x.add_argument("--ra-col", default="ra", help="column with the right ascension in degrees")
    x.add_argument("--dec-col", default="dec", help="column with the declination in degrees")
    x.add_argument("--snr-col", default="snr")
    x.add_argument("--max-rows", type=int, default=100)
    x.add_argument("--yes", action="store_true", help="confirm adding more than --max-rows")
    sub("show", show).add_argument("id")
    sub("history", history).add_argument("id")
    x = sub("evidence", add_evidence)
    x.add_argument("id")
    x.add_argument("--kind", required=True)
    x.add_argument("--summary", required=True)
    x.add_argument("--payload", help="JSON file")
    x.add_argument("--actor", required=True, help="your name, or 'software'")
    x = sub("set-status", set_status)
    x.add_argument("id")
    x.add_argument("status")
    x.add_argument("--reason", required=True)
    x.add_argument("--actor", required=True)
    x.add_argument("--evidence", nargs="*")
    x = sub("classify", classify)
    x.add_argument("id")
    x.add_argument("cls")
    x.add_argument("--justification", required=True)
    x.add_argument("--actor", required=True)
    x.add_argument("--evidence", nargs="*")
    x = sub("note", add_note)
    x.add_argument("id")
    x.add_argument("text")
    x.add_argument("--author", required=True)
    x = sub("export", export)
    x.add_argument("path", help=".csv .json .ecsv or .fits")
    x = sub("dossier", dossier)
    x.add_argument("id")
    x.add_argument("--out", required=True)
    x = sub("report", report)
    x.add_argument("--out", required=True)
