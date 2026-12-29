#!/usr/bin/env bash
PROJECT="$PWD"
export TMPDIR="$PROJECT/tmp"
unset MAFFT_BINARIES
mkdir -p "$PROJECT/log" "$TMPDIR"
PAL2NAL="${PAL2NAL:-$(command -v pal2nal.pl || true)}"
GBLOCKS="${GBLOCKS:-$(command -v Gblocks || true)}"
export MATRIX="${MATRIX:-$PROJECT/jones.dat}"
