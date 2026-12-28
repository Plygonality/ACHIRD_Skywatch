"""Find and download data: search, products, download, verify."""

from __future__ import annotations

import sys
from pathlib import Path

from achird.cli.common import print_json


def cmd_search(args):
    from achird.acquisition.archives import mast_search, obscore_search

    if args.archive == "mast":
        df = mast_search(
            args.ra,
            args.dec,
            args.radius,
            missions=args.missions.split(","),
            product_type=args.product_type or None,
        )
    else:
        df = obscore_search(
            args.archive, args.ra, args.dec, args.radius / 60.0, dataproduct_type=args.product_type or None
        )
    if args.out:
        df.to_csv(args.out, index=False)
    print(df.head(args.show).to_string())
    print(f"\n{len(df)} rows. Nothing was downloaded.", file=sys.stderr)
    return 0


def cmd_products(args):
    from achird.acquisition.archives import mast_products

    df = mast_products(args.obsid)
    if args.out:
        df.to_csv(args.out, index=False)
    print(df.to_string())
    return 0


def cmd_download(args):
    import pandas as pd

    from achird.acquisition.downloader import download

    rows = []
    if args.url:
        rows.append(
            {"download_url": args.url, "productFilename": args.filename, "dataURI": args.url, "size": None}
        )
    if args.products:
        rows += pd.read_csv(args.products).to_dict(orient="records")
    if len(rows) > args.max_files and not args.yes:
        print(
            f"{len(rows)} files selected (> --max-files {args.max_files}). Re-run with --yes to confirm.",
            file=sys.stderr,
        )
        return 2
    done = []
    for r in rows:
        if r.get("public") is False:
            print(
                f"Skipping non-public product {r.get('productFilename')} (no access bypass).", file=sys.stderr
            )
            continue
        size = r.get("size")
        rec = download(
            r["download_url"],
            args.dest,
            archive=args.archive,
            archive_id=str(r.get("dataURI")),
            filename=r.get("productFilename") or None,
            expected_size=int(size) if size and size == size else None,
        )
        done.append(rec.path)
    print_json({"downloaded": done})
    return 0


def cmd_verify(args):
    from achird.acquisition.downloader import verify_directory, verify_download

    reps = []
    for name in args.files:
        if not Path(name).is_dir():
            reps.append(verify_download(name))
            continue
        found = verify_directory(name)
        reps += found or [{"file": name, "status": "NO_ACQUISITION_RECORD"}]
    print_json(reps)
    good = sum(r["status"] in ("VERIFIED", "VERIFIED_DERIVED") for r in reps)
    print(f"{good} of {len(reps)} files verified.", file=sys.stderr)
    return 0 if good == len(reps) else 1


def cmd_cutout(args):
    from achird.acquisition.derived import cutout
    from achird.acquisition.downloader import verify_download

    print_json(verify_download(cutout(args.file, args.out, args.x, args.y, args.size)))
    return 0


def register(add) -> None:
    s = add("search", cmd_search, "search an archive (network)")
    s.add_argument("--ra", type=float, required=True)
    s.add_argument("--dec", type=float, required=True)
    s.add_argument("--radius", type=float, default=2.0, help="arcmin")
    s.add_argument(
        "--archive", default="mast", choices=["mast", "eso", "alma", "cadc", "irsa", "heasarc", "euclid"]
    )
    s.add_argument("--missions", default="JWST,HST")
    s.add_argument("--product-type", default="image")
    s.add_argument("--out", help="save results as CSV")
    s.add_argument("--show", type=int, default=30)
    s = add("products", cmd_products, "list downloadable MAST products for observation IDs (network)")
    s.add_argument("obsid", nargs="+")
    s.add_argument("--out")
    s = add("download", cmd_download, "download products with checksum and provenance (network)")
    s.add_argument("--url")
    s.add_argument("--filename")
    s.add_argument("--products", help="CSV from 'achird products --out'")
    s.add_argument("--dest", default="data/raw")
    s.add_argument("--archive", default="MAST")
    s.add_argument("--max-files", type=int, default=10)
    s.add_argument("--yes", action="store_true", help="confirm downloading more than --max-files")
    s = add("verify", cmd_verify, "re-check downloaded files against their acquisition records")
    s.add_argument("files", nargs="+", help="files, or folders to check with everything in them")
    s = add("cutout", cmd_cutout, "save a part of a FITS image, with a record of the file it comes from")
    s.add_argument("file")
    s.add_argument("--out", required=True, help="the FITS file to write")
    s.add_argument("--x", type=float, required=True, help="centre, 0-based pixels")
    s.add_argument("--y", type=float, required=True)
    s.add_argument("--size", type=int, default=1000, help="pixels (default 1000)")
