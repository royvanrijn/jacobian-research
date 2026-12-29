#!/usr/bin/env bash
# Run from the repository root. Allow about 2.8 GB under .scratch.
set -euo pipefail
cache=.scratch/petersen-census
mkdir -p "$cache"
g++ -std=c++20 -O3 -march=native -fopenmp research/combinatorics/replay/check_petersen_census.cpp -o "$cache/check"
cd "$cache"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-10}
base=https://houseofgraphs.org/data/snarks
while read -r n count hash; do
    if [[ ! -e $n.g6 ]]; then
        url=$base/Generated_graphs.$n.04.sn.cyc4.g6
        if ((n >= 30)); then
            curl -fsSL --retry 2 "$url.gz" | gzip -dc > "$n.part"
        else
            curl -fsSL --retry 2 "$url" > "$n.part"
        fi
        echo "$hash  $n.part" | sha256sum --check
        mv "$n.part" "$n.g6"
    fi
    echo "$hash  $n.g6" | sha256sum --check
    ./check "$n" "$n.g6" "$count"
done <<'DATA'
10 1 7aec0fba73c081d7eebc551fc46b2484e73e58b2d36718dee105dbb6226e76aa
18 2 f81c6c6b80fe23c914faaee64cca1b2b2d68db3ec9269b2ee32d7e6cb7bfaa61
20 6 b80c7200e7f42c7c48813db421b96f73770d5addd9e9618667297891e23d789b
22 31 c1dfc387e82aa5855ebb0764447ea29f76162c64a42dbad6e38568dce5394a7d
24 155 b37054ca65e44994bef2f408f165fef8db9f5a048d43d5e3deb80fb62789fc07
26 1297 64c9dfa2631d398a026667708f46e3baaf1ce2d4cbe75d9ac66db595f719bfc3
28 12517 3fec199e28343742f70557715dc605ac232897b37bf17b38f43e8c0d42358d23
30 139854 bc6f29ec50910eae345ced81f87800686deb069dd1cb383d73dbcc56765f247d
32 1764950 37d2e2870dd145aa8db65540a0af952056a886715ba9ec8d13977840d6b8703b
34 25286953 bf92f6a4a16c30685e6a50e95860821cf79e8be1e508658f9ea93ffd3de19d05
DATA
