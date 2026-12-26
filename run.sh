#!/bin/sh
set -eu
root=$(pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
python3 -B "$root/submission/theta.py"
python3 -B "$root/submission/ears.py"
g++ -std=c++17 -ftrapv -O3 "$root/submission/verify.cpp" -o verify
for k in 3 4 5 6 7
do
    ./verify "$k" < "g$k.txt"
done
if test "${1-}" = audit
then
    python3 -B "$root/submission/rows.py"
    g++ -std=c++17 -O3 -ftrapv "$root/submission/audit.cpp" -o audit
    for k in 3 4 5 6 7
    do
        ./audit "$k" < "g$k.txt"
    done
fi
