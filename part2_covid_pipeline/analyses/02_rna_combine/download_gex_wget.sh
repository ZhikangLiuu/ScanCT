#!/bin/bash
BASE_URL="https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/129/E-MTAB-10129/Files"
OUTDIR="$(dirname "$0")/data"
PARALLEL=20

mkdir -p "$OUTDIR"

grep -oP 'heathdc118_pbmc_gex_library_[^"]+' "$(dirname "$0")/E-MTAB-10129-unix-aspera.sh" | \
  xargs -P "$PARALLEL" -I {} \
  wget -q -c -P "$OUTDIR" "${BASE_URL}/{}"

echo "Done."
