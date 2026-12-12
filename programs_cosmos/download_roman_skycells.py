#!/usr/bin/env python
"""
Download Roman WFI skycell products for one program from STScI MAST.

Default query: dataset_category = "skycell", program = 1049
(Roman commissioning).  Files go to
/Volume/exdisk3/data/Roman/cosmos/<dataset>/<file> by default.

Uses astroquery.mast.MastMissions (Roman mission search API).

Examples
--------
  # list what would be downloaded, no files written
  python download_roman_skycells.py --dry-run

  # download everything (re-running skips files already complete)
  python download_roman_skycells.py

  # only .asdf files, into another directory
  python download_roman_skycells.py --extension asdf --outdir /tmp/roman

  # show the searchable columns for the mission
  python download_roman_skycells.py --list-columns

Proprietary / exclusive-access data
-----------------------------------
Commissioning data may still be exclusive access. Create a token at
  https://auth.mast.stsci.edu/token?suggested_name=Astroquery&suggested_scope=mast:exclusive_access
and export it before running:
  export MAST_API_TOKEN=xxxxxxxx

Requires: astroquery >= 0.4.11 (pip install -U astroquery)
"""

import argparse
import csv
import os
import sys
import time
import warnings
from datetime import datetime
from pathlib import Path

import numpy as np
from astropy.table import Table, vstack

try:
    import astroquery
    from astroquery.mast import MastMissions
except ImportError:
    sys.exit("astroquery is not installed: pip install -U astroquery")

DEFAULT_OUTDIR = "/Volume/exdisk3/data/Roman/cosmos"
DEFAULT_PROGRAM = "1049"
DEFAULT_CATEGORY = "skycell"
# 'roman_wfi' is the current astroquery name; 'roman' is the older alias.
MISSION_CANDIDATES = ["roman_wfi", "roman"]
DATASET_KEY = "fileSetName"


def log(msg):
    print(f"[{datetime.now():%H:%M:%S}] {msg}", flush=True)


def resolve_outdir(path):
    """macOS mounts disks under /Volumes; fix a '/Volume/...' typo if needed."""
    p = Path(path).expanduser()
    parts = p.parts
    if len(parts) > 1 and parts[1] == "Volume" and not Path("/Volume").exists():
        alt = Path("/Volumes", *parts[2:])
        if Path("/Volumes", *parts[2:3]).exists():
            log(f"/Volume does not exist; using {alt}")
            return alt
    return p


def check_astroquery_version():
    v = astroquery.__version__
    try:
        nums = tuple(int(x) for x in v.split(".")[:3] if x.isdigit())
    except ValueError:
        nums = ()
    if nums and nums < (0, 4, 12):
        log(f"WARNING: astroquery {v} is old; Roman support is incomplete before "
            "0.4.12. Upgrade with: pip install -U astroquery")


def make_client(mission_arg):
    check_astroquery_version()
    token = os.environ.get("MAST_API_TOKEN")
    kw = {"mast_token": token} if token else {}
    if token:
        log("Using MAST token from $MAST_API_TOKEN")
    else:
        log("No $MAST_API_TOKEN set: only public data will be accessible")

    candidates = [mission_arg] if mission_arg else MISSION_CANDIDATES
    last_err = None
    for mission in candidates:
        try:
            client = MastMissions(mission=mission, **kw)
            client.get_column_list()  # fails if the mission name is unknown
            log(f"MAST mission: {mission}")
            return client
        except Exception as err:  # noqa: BLE001
            last_err = err
            log(f"mission '{mission}' not usable: {err}")
    sys.exit(f"Could not connect to a Roman mission on MAST: {last_err}")


def all_columns(client):
    """All column names of the mission, as a fresh list (astroquery appends to it)."""
    return [str(c) for c in client.get_column_list()["name"]]


def query_datasets(client, program, category, page_size, extra):
    """Query all datasets, paging with offset."""
    criteria = {"program": program, "dataset_category": category}
    criteria.update(extra)
    log(f"Querying datasets with {criteria}")
    pages, offset = [], 0
    while True:
        # pass an explicit list: older astroquery cannot take select_cols="*"
        tab = client.query_criteria(limit=page_size, offset=offset,
                                    select_cols=all_columns(client), **criteria)
        if tab is None or len(tab) == 0:
            break
        pages.append(tab)
        offset += len(tab)
        log(f"  {offset} datasets so far")
        if len(tab) < page_size:
            break
    if not pages:
        return Table()
    return vstack(pages, metadata_conflicts="silent")


def show_category_hint(client, program):
    """If nothing matched, show which dataset categories the program has."""
    try:
        tab = client.query_criteria(program=program, limit=5000,
                                    select_cols=["dataset_category"])
    except Exception as err:  # noqa: BLE001
        log(f"(could not query program {program} without category: {err})")
        return
    if tab is None or len(tab) == 0:
        log(f"Program {program} returned no datasets at all. It may be "
            "exclusive access (set $MAST_API_TOKEN) or not yet in the archive.")
        return
    cats, counts = np.unique(np.asarray(tab["dataset_category"]).astype(str),
                             return_counts=True)
    log(f"Program {program} has these dataset_category values:")
    for c, n in zip(cats, counts):
        log(f"    {c!r}: {n}")


def get_products(client, datasets, batch_size):
    ids = list(np.unique(np.asarray(datasets[DATASET_KEY]).astype(str)))
    log(f"Fetching product lists for {len(ids)} datasets")
    try:
        return client.get_product_list(ids, batch_size=batch_size)
    except TypeError:  # astroquery < 0.4.12 has no batch_size
        prods = [client.get_product_list(ids[i:i + batch_size])
                 for i in range(0, len(ids), batch_size)]
        prods = [p for p in prods if p is not None and len(p)]
        return vstack(prods, metadata_conflicts="silent") if prods else Table()


def parse_kv(items):
    out = {}
    for it in items or []:
        if "=" not in it:
            sys.exit(f"Expected key=value, got {it!r}")
        k, v = it.split("=", 1)
        out[k] = v.split(",") if "," in v else v
    return out


def human(nbytes):
    for unit in ["B", "KB", "MB", "GB", "TB"]:
        if abs(nbytes) < 1024:
            return f"{nbytes:.1f} {unit}"
        nbytes /= 1024
    return f"{nbytes:.1f} PB"


def product_size(row):
    if "size" in row.colnames:
        try:
            return int(row["size"])
        except (TypeError, ValueError):
            return None
    return None


def local_path_for(row, outdir, flat):
    name = Path(str(row["filename"])).name
    if flat:
        return outdir / name
    ds = None
    for col in ("dataset", "fileset", DATASET_KEY):
        if col in row.colnames and row[col]:
            ds = str(row[col])
            break
    return outdir / ds / name if ds else outdir / name


def is_complete(path, size):
    if not path.is_file():
        return False
    if size is None:
        return path.stat().st_size > 0
    return path.stat().st_size == size


def download_all(client, products, outdir, flat, retries, overwrite):
    manifest_rows = []
    n = len(products)
    n_done = n_skip = n_err = 0
    for i, row in enumerate(products, 1):
        uri = str(row["uri"]) if "uri" in row.colnames else str(row["filename"])
        size = product_size(row)
        dest = local_path_for(row, outdir, flat)
        tag = f"[{i}/{n}] {dest.name}"

        if not overwrite and is_complete(dest, size):
            log(f"{tag}: already complete, skipped")
            n_skip += 1
            manifest_rows.append([str(dest), "SKIPPED", "", ""])
            continue

        dest.parent.mkdir(parents=True, exist_ok=True)
        if dest.exists():
            dest.unlink()  # partial or wrong-size file from an earlier run

        status, msg, url = "ERROR", "not attempted", ""
        for attempt in range(1, retries + 1):
            try:
                status, msg, url = client.download_file(
                    uri, local_path=dest, cache=False, verbose=False,
                    mission=client.mission)
            except TypeError:  # older astroquery: no mission keyword
                status, msg, url = client.download_file(
                    uri, local_path=dest, cache=False, verbose=False)
            if status == "COMPLETE" and is_complete(dest, size):
                break
            if status == "COMPLETE":
                status, msg = "ERROR", (f"size mismatch: got "
                                        f"{dest.stat().st_size if dest.exists() else 0}, "
                                        f"expected {size}")
            if msg and "401" in str(msg):
                break  # not authorised: retrying will not help
            log(f"{tag}: attempt {attempt} failed ({msg}); retrying")
            time.sleep(min(60, 5 * attempt))

        if status == "COMPLETE":
            n_done += 1
            log(f"{tag}: downloaded ({human(dest.stat().st_size)})")
        else:
            n_err += 1
            log(f"{tag}: FAILED ({msg})")
        manifest_rows.append([str(dest), status, msg or "", url or ""])

    return manifest_rows, n_done, n_skip, n_err


def main():
    ap = argparse.ArgumentParser(
        description="Download Roman skycell data for one program from MAST.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--program", default=DEFAULT_PROGRAM,
                    help="program (proposal) number")
    ap.add_argument("--category", default=DEFAULT_CATEGORY,
                    help="dataset_category value")
    ap.add_argument("--outdir", default=DEFAULT_OUTDIR, help="output directory")
    ap.add_argument("--mission", default=None,
                    help="MAST mission name (default: try roman_wfi, then roman)")
    ap.add_argument("--dry-run", action="store_true",
                    help="list datasets and files, download nothing")
    ap.add_argument("--extension", nargs="+", default=None,
                    help="only download these file extensions, e.g. asdf json")
    ap.add_argument("--where", nargs="+", metavar="COL=VAL",
                    help="extra dataset search criteria, e.g. optical_element=F158")
    ap.add_argument("--product-filter", nargs="+", metavar="COL=VAL",
                    help="filters on product-list columns, e.g. file_suffix=coadd")
    ap.add_argument("--max-files", type=int, default=None,
                    help="download at most this many files (for testing)")
    ap.add_argument("--flat", action="store_true",
                    help="put all files directly in outdir (no per-dataset folders)")
    ap.add_argument("--overwrite", action="store_true",
                    help="re-download files that are already complete")
    ap.add_argument("--retries", type=int, default=3)
    ap.add_argument("--page-size", type=int, default=5000)
    ap.add_argument("--batch-size", type=int, default=500,
                    help="datasets per product-list request")
    ap.add_argument("--list-columns", action="store_true",
                    help="print the mission's searchable columns and exit")
    args = ap.parse_args()

    warnings.filterwarnings("ignore", category=UserWarning, module="astropy")

    client = make_client(args.mission)

    if args.list_columns:
        cols = client.get_column_list()
        cols.pprint(max_lines=-1, max_width=-1)
        return

    outdir = resolve_outdir(args.outdir)
    if not args.dry_run:
        try:
            outdir.mkdir(parents=True, exist_ok=True)
        except OSError as err:
            sys.exit(f"Cannot create output directory {outdir}: {err} "
                     "(is the external disk mounted?)")

    datasets = query_datasets(client, args.program, args.category,
                              args.page_size, parse_kv(args.where))
    if len(datasets) == 0:
        log("No datasets matched.")
        show_category_hint(client, args.program)
        sys.exit(1)
    log(f"{len(datasets)} datasets matched")

    if "access" in datasets.colnames:
        acc, cnt = np.unique(np.asarray(datasets["access"]).astype(str),
                             return_counts=True)
        log("access: " + ", ".join(f"{a}={c}" for a, c in zip(acc, cnt)))

    products = get_products(client, datasets, args.batch_size)
    if products is None or len(products) == 0:
        sys.exit("No products returned for these datasets.")
    products = client.filter_products(products, extension=args.extension,
                                      **parse_kv(args.product_filter))
    # drop duplicate filenames
    _, first = np.unique(np.asarray(products["filename"]).astype(str),
                         return_index=True)
    products = products[np.sort(first)]
    if args.max_files:
        products = products[:args.max_files]

    total = sum(product_size(r) or 0 for r in products)
    n_have = sum(is_complete(local_path_for(r, outdir, args.flat), product_size(r))
                 for r in products)
    log(f"{len(products)} files, {human(total)} total; "
        f"{n_have} already complete in {outdir}")

    if args.dry_run:
        show = [c for c in ("fileSetName", "dataset", "filename", "file_suffix",
                            "category", "size", "access") if c in products.colnames]
        products[show].pprint(max_lines=-1, max_width=-1)
        if "skycell_name" in datasets.colnames:
            sk = np.unique(np.asarray(datasets["skycell_name"]).astype(str))
            log(f"{len(sk)} distinct skycells")
        log("Dry run: nothing downloaded.")
        return

    stamp = datetime.now().strftime("%Y%m%dT%H%M%S")
    datasets.write(outdir / f"datasets_{args.program}_{args.category}_{stamp}.ecsv",
                   overwrite=True)
    products.write(outdir / f"products_{args.program}_{args.category}_{stamp}.ecsv",
                   overwrite=True)

    rows, n_done, n_skip, n_err = download_all(
        client, products, outdir, args.flat, args.retries, args.overwrite)

    mpath = outdir / f"manifest_{args.program}_{args.category}_{stamp}.csv"
    with open(mpath, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["local_path", "status", "message", "url"])
        w.writerows(rows)

    log(f"Done: {n_done} downloaded, {n_skip} skipped, {n_err} failed. "
        f"Manifest: {mpath}")
    if n_err:
        log("Re-run the same command to retry the failed files.")
        sys.exit(2)


if __name__ == "__main__":
    main()
