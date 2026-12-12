#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# download_cosmos_astro4.sh
#
# Download the Roman WFI COSMOS skycell products (coadd.asdf, segm.asdf,
# cat.parquet) from STScI MAST on astro4, into date directories:
#
#   $OUTDIR/<YYYY-MM-DD>/<dataset>/<file>
#
# Programs (default PROGRAMS="1049 1095"):
#   1049  2026-10-24 + 2026-11-12, F062/F158   ~360 GB (2,730 files)
#   1095  2026-12-07,              F106/F158   ~518 GB (3,846 files)
#   Total ~880 GB: check free space first (df -h /home/suzuki/data).
# (1025 and 1039 are calibration darks/flats, not COSMOS science: excluded.)
#
# Setup on astro4 (once)
#   pip install -U astroquery            # required (>= 0.4.12)
#   pip install roman_datamodels         # optional, to read the .asdf files
#   export MAST_API_TOKEN=xxxxxxxx       # only if the data is proprietary;
#                                        # the current COSMOS data is PUBLIC
#
# Get the scripts on astro4 / astrofs4 from the projects_roman git repo:
#   cd ~/github/projects_roman          # your clone (adjust the path)
#   git pull
#   cd programs_cosmos
#
# Then:
#   ./download_cosmos_astro4.sh --dry-run          # list files + sizes only
#   mkdir -p /home/suzuki/data/Roman/cosmos
#   OUTDIR=/home/suzuki/data/Roman/cosmos
#   nohup ./download_cosmos_astro4.sh > $OUTDIR/download_$(date +%Y%m%d_%H%M%S).log 2>&1 &
#   tail -f $OUTDIR/download_*.log
#
# Re-running skips files that are already complete; failed files are
# retried with backoff. Extra arguments are passed to
# download_roman_skycells.py (e.g. --dry-run, --where optical_element=F158).
#
# Overrides: OUTDIR, PYTHON, PROGRAMS, WORKERS, e.g.
#   PROGRAMS=1095 PYTHON=/opt/conda/bin/python ./download_cosmos_astro4.sh
#
# Speed: WORKERS (default 4) = files downloaded in parallel per program.
# MAST throughput is per connection (~15 MB/s), so 4-8 workers is usually
# several times faster. Programs can also still run as separate parallel
# jobs, e.g.
#   PROGRAMS=1049 WORKERS=4 nohup ./download_cosmos_astro4.sh > $OUTDIR/dl_1049.log 2>&1 &
#   PROGRAMS=1095 WORKERS=4 nohup ./download_cosmos_astro4.sh > $OUTDIR/dl_1095.log 2>&1 &
# ---------------------------------------------------------------------------
set -u

OUTDIR=${OUTDIR:-/home/suzuki/data/Roman/cosmos}
PYTHON=${PYTHON:-python3}
PROGRAMS=${PROGRAMS:-"1049 1095"}
WORKERS=${WORKERS:-4}

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT="$HERE/download_roman_skycells.py"

if [ ! -f "$SCRIPT" ]; then
    echo "ERROR: $SCRIPT not found; copy download_roman_skycells.py next to this script." >&2
    exit 1
fi

if ! "$PYTHON" -c "import astroquery.mast" 2>/dev/null; then
    echo "ERROR: astroquery is not importable with $PYTHON." >&2
    echo "       pip install -U astroquery" >&2
    exit 1
fi

echo "[$(date '+%F %T')] OUTDIR=$OUTDIR PYTHON=$PYTHON PROGRAMS=$PROGRAMS WORKERS=$WORKERS args: $*"

for p in $PROGRAMS; do
    echo "[$(date '+%F %T')] === program $p ==="
    "$PYTHON" "$SCRIPT" --program "$p" --outdir "$OUTDIR" --date-dirs --workers "$WORKERS" "$@"
    rc=$?
    if [ $rc -ne 0 ]; then
        echo "[$(date '+%F %T')] ERROR: program $p failed (exit $rc)." >&2
        echo "  Re-run the same command to resume; complete files are skipped." >&2
        exit 1
    fi
done

echo "[$(date '+%F %T')] All programs done: $PROGRAMS"
