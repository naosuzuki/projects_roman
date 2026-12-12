#!/usr/bin/env bash
# ---------------------------------------------------------------------------
# download_cosmos_nersc.sh
#
# Download the Roman WFI COSMOS skycell products (coadd.asdf, segm.asdf,
# cat.parquet) from STScI MAST at NERSC, into date directories:
#
#   $OUTDIR/<YYYY-MM-DD>/<dataset>/<file>
#   default OUTDIR=/global/cfs/cdirs/m4518/sndb/skyfield/cosmos/roman
#
# Programs (default PROGRAMS="1049 1095"), each run as its own parallel job,
# each with WORKERS (default 4) parallel file downloads:
#   1049  2026-10-24 + 2026-11-12, F062/F158   ~360 GB (2,730 files)
#   1095  2026-12-07,              F106/F158   ~518 GB (3,846 files)
#   Total ~880 GB. Re-running skips files that are already complete;
#   partial files from a killed run are downloaded again.
#
# (a) Setup on NERSC (once)
#   module load python
#   pip install --user -U astroquery        # or use your own conda env
#   pip install --user roman_datamodels     # optional, to read the .asdf files
#   export MAST_API_TOKEN=xxxxxxxx          # only if the data is proprietary
#
# (b) Get the code
#   git clone https://github.com/naosuzuki/projects_roman.git   # or cd to a clone
#   cd projects_roman
#   git fetch origin && git checkout origin/claude/project-thread-7et2tj -- programs_cosmos/
#   cd programs_cosmos
#
# (c) Run
#   ./download_cosmos_nersc.sh --dry-run            # list files + sizes only
#   Long jobs on Perlmutter login nodes may be killed, so prefer the xfer QOS
#   (it can write to CFS):
#     sbatch -q xfer -t 12:00:00 -J roman_dl --wrap "./download_cosmos_nersc.sh"
#   or nohup on a data transfer node (ssh dtn01.nersc.gov), if python and
#   astroquery are available there. Login-node fallback:
#     nohup ./download_cosmos_nersc.sh > roman_dl.out 2>&1 &
#   Per-program logs: $OUTDIR/download_<prog>_<timestamp>.log
#
# Overrides: OUTDIR, PYTHON, PROGRAMS, WORKERS, e.g.
#   PROGRAMS=1095 WORKERS=6 ./download_cosmos_nersc.sh
# Extra arguments are passed to download_roman_skycells.py.
# ---------------------------------------------------------------------------
set -u
umask 002

OUTDIR=${OUTDIR:-/global/cfs/cdirs/m4518/sndb/skyfield/cosmos/roman}
PYTHON=${PYTHON:-python3}
PROGRAMS=${PROGRAMS:-"1049 1095"}
WORKERS=${WORKERS:-4}

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT="$HERE/download_roman_skycells.py"
ts() { date '+%F %T'; }

if [ ! -f "$SCRIPT" ]; then
    echo "ERROR: $SCRIPT not found; it must sit next to this script." >&2
    exit 1
fi
if ! "$PYTHON" -c "import astroquery.mast" 2>/dev/null; then
    echo "ERROR: astroquery is not importable with $PYTHON." >&2
    echo "       module load python; pip install --user -U astroquery" >&2
    exit 1
fi

DRY=0
for a in "$@"; do [ "$a" = "--dry-run" ] && DRY=1; done

echo "[$(ts)] OUTDIR=$OUTDIR PROGRAMS=$PROGRAMS WORKERS=$WORKERS PYTHON=$PYTHON args: $*"

if [ $DRY -eq 1 ]; then
    for p in $PROGRAMS; do
        echo "[$(ts)] === program $p (dry run) ==="
        "$PYTHON" "$SCRIPT" --program "$p" --outdir "$OUTDIR" --date-dirs \
            --workers "$WORKERS" "$@" || { echo "ERROR: program $p failed" >&2; exit 1; }
    done
    exit 0
fi

mkdir -p "$OUTDIR" || { echo "ERROR: cannot create $OUTDIR" >&2; exit 1; }
chgrp m4518 "$OUTDIR" 2>/dev/null || true
chmod g+rws "$OUTDIR" 2>/dev/null || true

stamp=$(date +%Y%m%d_%H%M%S)
pids=(); progs=()
for p in $PROGRAMS; do
    log="$OUTDIR/download_${p}_${stamp}.log"
    "$PYTHON" "$SCRIPT" --program "$p" --outdir "$OUTDIR" --date-dirs \
        --workers "$WORKERS" "$@" > "$log" 2>&1 &
    pids+=($!); progs+=("$p")
    echo "[$(ts)] program $p: PID $! log $log"
done

fail=0
for i in "${!pids[@]}"; do
    if wait "${pids[$i]}"; then
        echo "[$(ts)] program ${progs[$i]}: done"
    else
        echo "[$(ts)] program ${progs[$i]}: FAILED (see its log; re-run to resume)" >&2
        fail=1
    fi
done
exit $fail
