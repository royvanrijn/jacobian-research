#!/usr/bin/env bash
# Build the two pinned source dependencies and the local formalization.
set -euo pipefail
cd "$(dirname "$0")"
case "${1:-}" in
    ""|--kernel|--fresh) ;;
    *) echo "Usage: bash replay.sh [--kernel|--fresh]" >&2; exit 2 ;;
esac
mkdir -p .lake
if [[ -d vendor ]]; then
    sha256sum --quiet -c SHA256SUMS
fi
checkout_sources() {
    local dir=$1 repo=$2 rev=$3
    shift 3
    local bundled="vendor/${dir##*/}"
    if [[ -d $bundled ]]; then
        test "$(cat "$bundled/REVISION")" = "$rev"
        if [[ ! -e $dir ]]; then ln -s "../$bundled" "$dir"; fi
        test "$dir" -ef "$bundled"
        return
    fi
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
# Avoid downloading the full Mathlib Git history in a clean project.
if [[ ! -d .lake/packages/mathlib ]]; then
    ml=.lake/packages/mathlib
    git init -q "$ml"
    git -C "$ml" remote add origin https://github.com/leanprover-community/mathlib4.git
    rev=$(python3 -c 'import json; print(next(p["rev"] for p in json.load(open("lake-manifest.json"))["packages"] if p["name"] == "mathlib"))')
    git -C "$ml" fetch --depth=1 origin "$rev"
    git -C "$ml" checkout --detach "$rev"
fi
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
spec = ['import FormalConjecturesForMathlib.Data.Nat.Full',
        'import FormalConjecturesForMathlib.Combinatorics.Additive.Convolution',
        'import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics',
        'open AdditiveCombinatorics Nat Filter']
checks = ['import PinnedSpec', 'import SquareFull.Erdos943']
for name, goal in targets:
    if f'theorem {name} :\n{goal} := by' not in proof:
        raise SystemExit(f'Signature differs from Formal Conjectures for {name}')
    spec.append(f'def PinnedSpec.{name} : Prop :=\n{goal}')
    checks.append(f'example : PinnedSpec.{name} := Erdos943.{name}')
Path('.lake/PinnedSpec.lean').write_text('\n'.join(spec) + '\n')
Path('.lake/CheckErdos943.lean').write_text('\n'.join(checks) + '\n')
PY
lake env lean -R .lake -o .lake/PinnedSpec.olean .lake/PinnedSpec.lean
lake env bash -c 'LEAN_PATH=".lake:$LEAN_PATH" lean .lake/CheckErdos943.lean'
echo "Checked both pinned Formal Conjectures signatures for problem 943"
lake env lean Audit.lean
if [[ ${1:-} == --fresh ]]; then
    lake env leanchecker -v --fresh SquareFull
fi
if [[ ${1:-} == --kernel ]]; then
    lake env lean --run Replay.lean
fi
