"""Look at a file: inspect, metadata, validate, observatories."""

from __future__ import annotations

from achird.cli.common import print_json


def cmd_inspect(args):
    from achird.adapters.base import detect_adapter, open_dataset

    adapter, score = detect_adapter(args.file) if not args.adapter else (None, None)
    ds = open_dataset(args.file, adapter=args.adapter)
    out = {
        "adapter": args.adapter or adapter.name,
        "identify_score": score,
        "type": type(ds).__name__,
        "summary": ds.summary(),
    }
    if args.provenance and hasattr(ds, "provenance"):
        from dataclasses import asdict

        out["provenance"] = asdict(ds.provenance)
    print_json(out)
    return 0


def cmd_validate(args):
    from achird.adapters.base import open_dataset
    from achird.models.observation import Observation, validate_observation

    ds = open_dataset(args.file, adapter=args.adapter)
    issues = []
    if isinstance(ds, Observation):
        seen = set()
        # adapters may already include the generic checks
        for issue in list(ds.issues) + validate_observation(ds):
            key = (issue.severity, issue.code, issue.message)
            if key not in seen:
                seen.add(key)
                issues.append(dict(issue.__dict__))
    errors = [i for i in issues if i["severity"] == "ERROR"]
    warnings = [i for i in issues if i["severity"] == "WARNING"]
    print_json(
        {
            "file": args.file,
            "type": type(ds).__name__,
            "data_kind": ds.data_kind.value,
            "data_kind_note": getattr(ds, "data_kind_note", "") or ds.metadata.get("data_kind_note", ""),
            "issues": issues,
            "status": "INVALID" if errors else "VALID_WITH_WARNINGS" if warnings else "VALID",
        }
    )
    return 1 if errors else 0


def cmd_observatories(args):
    from achird.acquisition.archives import archive_status
    from achird.adapters.base import list_adapters

    rows = [a.describe() for a in list_adapters()]
    if args.json:
        print_json({"adapters": rows, "archives": archive_status().to_dict(orient="records")})
        return 0
    print(f"{'adapter':<14}{'status':<24}{'observatory':<40}products")
    for r in rows:
        prod = r["supported_products"]
        prod = prod if isinstance(prod, str) else ", ".join(prod)
        print(f"{r['name']:<14}{r['status']:<24}{r['observatory'][:39]:<40}{prod[:80]}")
    print("\nArchives:")
    for r in archive_status().itertuples():
        print(f"  {r.key:<9}{r.status:<14}{r.name} - {r.note}")
    print("\nSee docs/observatories.md for limitations of each adapter.")
    return 0


def register(add) -> None:
    s = add("inspect", cmd_inspect, "show what ACHIRD reads from a file (metadata)")
    s.add_argument("file")
    s.add_argument("--adapter")
    s.add_argument("--provenance", action="store_true")
    s = add("metadata", cmd_inspect, "alias of 'inspect'")
    s.add_argument("file")
    s.add_argument("--adapter")
    s.add_argument("--provenance", action="store_true")
    s = add("validate", cmd_validate, "check a file for problems before analysis")
    s.add_argument("file")
    s.add_argument("--adapter")


def register_observatories(add) -> None:
    s = add("observatories", cmd_observatories, "list supported observatories, products and status")
    s.add_argument("--json", action="store_true")
