#!/usr/bin/env bash
set -euo pipefail
[[ $# == 3 ]] || { echo "Usage: $0 croaker.masked.fa source.masked.fa out" >&2; exit 2; }
d=$3
mkdir -p "$d"
faToTwoBit "$1" "$d/lyc.2bit"
faToTwoBit "$2" "$d/src.2bit"
for species in lyc src; do
    twoBitInfo "$d/$species.2bit" "$d/$species.sizes"
done

lastz "$1[multiple]" "$2" --inner=2000 --xdrop=9400 --gappedthresh=3000 \
    --hspthresh=1500 --format=axt > "$d/raw.axt"
axtChain -linearGap=medium "$d/raw.axt" "$d/lyc.2bit" "$d/src.2bit" "$d/raw.chain"
chainMergeSort "$d/raw.chain" > "$d/all.chain"
sizes=("$d/lyc.sizes" "$d/src.sizes")
chainPreNet "$d/all.chain" "${sizes[@]}" "$d/pre.chain"
chainNet "$d/pre.chain" "${sizes[@]}" "$d/lyc.net" "$d/src.net"
netSynteny "$d/lyc.net" "$d/synteny.net"
netToAxt "$d/synteny.net" "$d/pre.chain" "$d/lyc.2bit" "$d/src.2bit" "$d/net.axt"
axtSort "$d/net.axt" "$d/sorted.axt"
axtToMaf -tPrefix=lyc. -qPrefix=src. "$d/sorted.axt" "${sizes[@]}" "$d/aligned.maf"
