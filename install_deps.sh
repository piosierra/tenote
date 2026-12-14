#!/bin/bash
# install_deps.sh -- build stock FastGA and FasTAN (and FasTEA) into <prefix>/bin
# Usage: ./install_deps.sh [prefix=$PWD/deps]
# Needs: git, gcc, make, zlib headers.  R (>= 4.0) with data.table must be
# installed separately (apt: r-cran-data.table, conda: r-data.table, or CRAN).
set -euo pipefail
mkdir -p "${1:-$PWD/deps}"; PREFIX=$(cd "${1:-$PWD/deps}" && pwd)   # portable (no realpath -m on macOS)
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$PREFIX/src" "$PREFIX/bin"
cd "$PREFIX/src"
[ -d FASTGA ] || git clone https://github.com/thegenemyers/FASTGA.git
[ -d FASTAN ] || git clone https://github.com/thegenemyers/FASTAN.git
(cd FASTGA && make -j4)
(cd FASTAN && make -j4)
for f in FastGA FAtoGDB GIXmake GIXrm ONEview ALNtoPAF ANOtoBED GDBtoFA; do ln -sf "$PREFIX/src/FASTGA/$f" "$PREFIX/bin/$f"; done
ln -sf "$PREFIX/src/FASTAN/FasTAN" "$PREFIX/bin/FasTAN"
# tenote's own filter for FastGA alignments past contig ends (uses ONElib; FastGA itself is unchanged)
cc -O2 -o "$PREFIX/bin/tenote_alnfilter" "$HERE/src/alnfilter.c" "$PREFIX/src/FASTGA/ONElib.c" \
   -I"$PREFIX/src/FASTGA" -lpthread -lm -lz 2>/dev/null \
   || echo "warning: could not build tenote_alnfilter; tenote will use the slower ONEview + awk filter" >&2
# tenote's C version of R/trim_paf.awk (same output, ~150x faster)
cc -O2 -o "$PREFIX/bin/tenote_trimpaf" "$HERE/src/trimpaf.c" \
   || echo "warning: could not build tenote_trimpaf; tenote will trim with the much slower awk script" >&2
# optional: FasTEA's TEaln, for tenote --aligner tealn (experimental)
if [ "${TENOTE_FASTEA:-1}" = 1 ]; then
  [ -d FASTEA ] || git clone https://github.com/c-zhou/FASTEA.git || true
  if [ -d FASTEA ] && (cd FASTEA && make -j4); then
    for f in TEaln TEano TEkit; do ln -sf "$PREFIX/src/FASTEA/$f" "$PREFIX/bin/$f"; done
  else
    echo "warning: could not build FasTEA; tenote --aligner tealn will not be available" >&2
  fi
fi
echo
echo "Done. Add to your PATH:  export PATH=$PREFIX/bin:\$PATH"
