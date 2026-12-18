#!/bin/sh
# KestrelPS entry point.
# usage: run.sh <queries.faa> <db.faa> <out.tsv> <threads>
set -e
d=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$d/nrpsearch" ]; then
  # Defensive: build on first use if the harness did not run build.sh.
  sh "$d/build.sh" >&2
fi
exec "$d/nrpsearch" "$1" "$2" "$3" "$4"
