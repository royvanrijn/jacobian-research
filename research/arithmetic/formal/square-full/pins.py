"""Stage shallow Git checkouts of the Lake manifest. Never modify package sources."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import json
import re
import subprocess
import tempfile

PACKAGES = Path('.lake/packages')
FC = PACKAGES / 'formal_conjectures'
BENCH = 'bench-v1-lean4.27.0'
BENCH_REV = '7a41db3d761324599812d6ca6cb6a9f311046dc7'
DEFS = 'v4.33.1'
DEFS_REV = 'fd5c0ab5d1a77c2dfc6bd1102e40a350e6a02965'
# The later problem file cited in the paper also contains the 7/18 variant.
SPEC_REV = 'dafc97c41c5b3807281840878d096534769e7876'
OAI = '0a7d702ba75db81ba09de7600adeefcd637588c1'
MATHLIB = 'd13f23b723b8a846827a245b89c10fc7d3f11612'


def git(directory, *args):
    return subprocess.check_output(['git', *args], cwd=directory, text=True).rstrip()


def packages(root):
    data = json.loads((root / 'lake-manifest.json').read_text())
    return {entry['name'].strip('«»'): entry for entry in data['packages']}


def checkout(item):
    name, pin = item
    rev = pin['rev']
    if (pin['type'] != 'git' or not re.fullmatch('[a-f0-9]{40}', rev)
            or not re.fullmatch(r'[\w-]+', name) or not pin['url'].startswith('https://github.com/')):
        raise ValueError(f'Unexpected Lake dependency {name}')
    path = PACKAGES / name
    if not path.exists():
        # Leave existing checkouts alone, including after interrupted downloads.
        with tempfile.TemporaryDirectory(dir=PACKAGES) as work:
            repo = Path(work) / name
            git(work, 'init', '-q', name)
            git(repo, 'remote', 'add', 'origin', pin['url'])
            options = []
            if name == 'formal_conjectures':
                # The problem and all its placeholders stay out of the source tree.
                git(repo, 'sparse-checkout', 'set', 'FormalConjecturesForMathlib')
            if name == 'OAI':
                # Include the upstream package configuration and its patch files.
                options = ['--filter=blob:none']
                git(repo, 'sparse-checkout', 'set', 'lean/patches', 'lean/OAI/LinearAlgebra',
                    'lean/OAI/RingTheory', *('lean/OAI/NumberTheory/' + part for part in
                    ('ABC', 'ExtendedRiemannHypothesis', 'Ostmann', 'Transcendence', 'Vojta')))
            git(repo, 'fetch', '-q', '--depth=1', *options, 'origin', rev)
            git(repo, 'checkout', '-q', '--detach', rev)
            repo.rename(path)
    if git(path, 'rev-parse', 'HEAD') != rev:
        raise ValueError(f'{path} differs from lake-manifest.json. Use a fresh project directory.')
    if name in ('formal_conjectures', 'OAI', 'mathlib'):
        if git(path, 'status', '--porcelain', '--untracked-files=all'):
            raise ValueError(f'Local edits in {path}. Use a fresh project directory.')


def require_tag(tag, revision):
    ref = 'refs/tags/' + tag
    if subprocess.run(['git', 'show-ref', '--verify', '--quiet', ref], cwd=FC).returncode:
        git(FC, 'fetch', '-q', '--depth=1', 'origin', f'{ref}:{ref}')
    if git(FC, 'rev-parse', ref + '^{commit}') != revision:
        raise ValueError(f'Tag {tag} differs from the pinned commit')


def prepare():
    pins = packages(Path('.'))
    for name, rev in [('OAI', OAI), ('formal_conjectures', DEFS_REV), ('mathlib', MATHLIB)]:
        if pins[name]['rev'] != rev:
            raise ValueError(f'Unexpected {name} revision')
    if pins['formal_conjectures']['inputRev'] != DEFS or pins['OAI']['subDir'] != 'lean':
        raise ValueError('Check the Formal Conjectures tag and OAI package directory')
    PACKAGES.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(checkout, pins.items()))
    upstream = PACKAGES / 'OAI/lean'
    if (upstream / 'lean-toolchain').read_bytes() != Path('lean-toolchain').read_bytes():
        raise ValueError('Lean toolchain differs from the OAI pin')
    for name, dep in packages(upstream).items():
        if pins[name]['rev'] != dep['rev']:
            raise ValueError(f'{name} differs from the OAI manifest')
    require_tag(DEFS, DEFS_REV)
    require_tag(BENCH, BENCH_REV)
    if subprocess.run(['git', 'cat-file', '-e', SPEC_REV + '^{commit}'], cwd=FC,
                      stderr=subprocess.DEVNULL).returncode:
        git(FC, 'fetch', '-q', '--depth=1', 'origin', SPEC_REV)
    print(f'Checked {len(pins)} Lake revisions, the toolchain and both Formal Conjectures tags')


if __name__ == '__main__':
    prepare()
