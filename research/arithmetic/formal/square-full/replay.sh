#!/usr/bin/env bash
# Build the two pinned source dependencies and the local formalization.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p .lake
checkout_sources() {
    local dir=$1 repo=$2 rev=$3
    shift 3
    if [[ ! -e $dir ]]; then
        git init -q "$dir"
        git -C "$dir" remote add origin "https://github.com/$repo.git"
        git -C "$dir" sparse-checkout set "$@"
        git -C "$dir" fetch --filter=blob:none --depth=1 origin "$rev"
        git -C "$dir" checkout --detach "$rev"
    fi
    test "$(git -C "$dir" rev-parse HEAD)" = "$rev"
    test -z "$(git -C "$dir" status --porcelain --untracked-files=all -- "$@")"
}
up=.lake/openai
checkout_sources "$up" openai/math 0a7d702ba75db81ba09de7600adeefcd637588c1 lean
checkout_sources .lake/formal-conjectures google-deepmind/formal-conjectures \
    dafc97c41c5b3807281840878d096534769e7876 \
    FormalConjecturesForMathlib FormalConjectures/ErdosProblems
cmp lean-toolchain "$up/lean/lean-toolchain"
python3 - <<'PY'
import json
from pathlib import Path
def pins(root):
    packages = json.loads((Path(root) / 'lake-manifest.json').read_text())['packages']
    return {entry['name']: entry['rev'] for entry in packages}
upstream = pins('.lake/openai/lean')
for name, revision in pins('.').items():
    if upstream.get(name) != revision:
        raise SystemExit(f'Pin differs from OpenAI manifest for {name}')
PY
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-6}"
lake --version
if [[ ! -e .lake/packages/mathlib/.lake/build/lib/lean/Mathlib.olean ]]; then
    lake exe cache get || lake exe cache get
fi
lake build SquareFull
# Type-check directly against the upstream propositions. Import the definitions,
# never the problem module containing its unproved declarations.
python3 - <<'PY'
from pathlib import Path
import re
source = Path('.lake/formal-conjectures/FormalConjectures/ErdosProblems/943.lean').read_text()
proof = Path('SquareFull/Erdos943.lean').read_text()
targets = re.findall(r'^theorem (erdos_943[.\w]*) :\n(.*?) := by', source, re.M | re.S)
if [name for name, _ in targets] != ['erdos_943', 'erdos_943.variants.upper_bound_seven_eighteenths']:
    raise SystemExit('Unexpected Formal Conjectures targets')
checks = ['import SquareFull.Erdos943', 'open AdditiveCombinatorics Nat Filter']
for name, goal in targets:
    if f'theorem {name} :\n{goal} := by' not in proof:
        raise SystemExit(f'Signature differs from Formal Conjectures for {name}')
    checks.append(f'example :\n{goal} := Erdos943.{name}')
Path('.lake/CheckErdos943.lean').write_text('\n'.join(checks) + '\n')
PY
lake env lean .lake/CheckErdos943.lean
echo "Checked both pinned Formal Conjectures signatures for problem 943"
lake env lean Audit.lean
if [[ ${1:-} == --fresh ]]; then
    lake env leanchecker -v --fresh SquareFull
fi
if [[ ${1:-} == --kernel ]]; then
    lake env lean --run Replay.lean
fi
