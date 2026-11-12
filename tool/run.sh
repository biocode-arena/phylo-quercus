#!/bin/sh
# usage: run.sh <msa.fasta> <out.nwk> <threads>
set -e
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
IN=$1
OUT=$2
THREADS=${3:-1}

if [ ! -x "$DIR/bin/quercus" ]; then
  sh "$DIR/build.sh" >&2
fi

OMP_NUM_THREADS=$THREADS
export OMP_NUM_THREADS
OMP_PROC_BIND=false
export OMP_PROC_BIND

exec "$DIR/bin/quercus" "$IN" "$OUT" "$THREADS"
