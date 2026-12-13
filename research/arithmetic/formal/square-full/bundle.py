#!/usr/bin/env python3
"""Build a source supplement from a completed, pinned Lake build."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parent
PROJECT = 'erdos943-lean'


def assemble(destination):
    files = {}

    def add(name, path):
        if not path.is_file() or path.is_symlink() or name in files:
            raise ValueError(f'Invalid or repeated input {name}')
        files[name] = path.read_bytes()

    for name in ['README.md', 'lean-toolchain', 'lakefile.toml', 'lake-manifest.json',
                 'replay.sh', 'SquareFull.lean', 'Audit.lean', 'Replay.lean']:
        add(name, ROOT / name)
    for path in (ROOT / 'SquareFull').glob('*.lean'):
        add(path.relative_to(ROOT).as_posix(), path)

    # Each imported upstream module has one .olean. Package the matching
    # source from its clean Git revision. No executable objects are included.
    build = ROOT / '.lake/build/lib/lean'
    for repo, library, subdir in [('openai', 'OAI', 'lean'),
                                  ('formal-conjectures', 'FormalConjecturesForMathlib', '')]:
        base = ROOT / '.lake' / repo
        revision = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=base).strip()
        if revision not in files['replay.sh']:
            raise ValueError(f'Unexpected revision of {repo}')
        objects = list((build / library).rglob('*.olean'))
        if not objects:
            raise ValueError('Run bash replay.sh before packaging')
        paths = [Path('LICENSE'), Path('lean-toolchain') if not subdir else Path('lean/lean-toolchain')]
        if subdir:
            paths.append(Path('lean/lake-manifest.json'))
        else:
            paths.append(Path('FormalConjectures/ErdosProblems/943.lean'))
        paths.extend(Path(subdir) / obj.relative_to(build).with_suffix('.lean') for obj in objects)
        files[f'vendor/{repo}/REVISION'] = revision + b'\n'
        git = ['git', 'ls-tree', '-r', '-z', 'HEAD', '--', *map(str, paths)]
        blobs = {line.split(b'\t', 1)[1].decode(): line.split(b'\t', 1)[0].split()[-1]
                 for line in subprocess.check_output(git, cwd=base).split(b'\0') if line}
        hashes = subprocess.check_output(['git', 'hash-object', '--no-filters', '--', *map(str, paths)],
                                         cwd=base).splitlines()
        for path, digest in zip(paths, hashes, strict=True):
            if blobs.get(str(path)) != digest:
                raise ValueError(f'Source differs from the pinned tree: {path}')
            add(f'vendor/{repo}/{path}', base / path)
        print(f'{len(objects)} compiled {repo} modules included as source')

    files['SHA256SUMS'] = ''.join(f'{sha256(data).hexdigest()}  {name}\n'
                                  for name, data in sorted(files.items())).encode()
    with zipfile.ZipFile(destination, 'w') as archive:
        for name, data in sorted(files.items()):
            info = zipfile.ZipInfo(f'{PROJECT}/{name}', (2026, 12, 13, 0, 0, 0))
            info.create_system = 3
            info.external_attr = (0o100755 if name == 'replay.sh' else 0o100644) << 16
            archive.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    print(sha256(destination.read_bytes()).hexdigest(), destination.name)


if __name__ == '__main__':
    if len(sys.argv) != 2 or Path(sys.argv[1]).suffix != '.zip':
        raise SystemExit('Usage: python3 bundle.py OUTPUT.zip')
    assemble(Path(sys.argv[1]))
