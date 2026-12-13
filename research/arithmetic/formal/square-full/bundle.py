"""Write the local Lean sources and pins to a deterministic ZIP."""
from hashlib import sha256
from pathlib import Path
import sys
import zipfile

ROOT = Path(__file__).resolve().parent


def assemble(destination):
    names = ['README.md', 'lean-toolchain', 'lakefile.toml', 'lake-manifest.json',
             'replay.sh', 'pins.py', 'check.py', 'bundle.py', 'SquareFull.lean',
             'Audit.lean', 'Replay.lean']
    names += [p.relative_to(ROOT).as_posix() for p in (ROOT / 'SquareFull').glob('*.lean')]
    files = {name: (ROOT / name).read_bytes() for name in sorted(names)}
    files['SHA256SUMS'] = ''.join(f'{sha256(data).hexdigest()}  {name}\n'
                                  for name, data in files.items()).encode()
    with zipfile.ZipFile(destination, 'w') as archive:
        for name, data in sorted(files.items()):
            info = zipfile.ZipInfo(f'erdos943-lean/{name}', (2026, 12, 13, 0, 0, 0))
            info.create_system = 3
            info.external_attr = (0o100755 if name == 'replay.sh' else 0o100644) << 16
            archive.writestr(info, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    print(sha256(destination.read_bytes()).hexdigest(), destination.name)


if __name__ == '__main__':
    if len(sys.argv) != 2 or Path(sys.argv[1]).suffix != '.zip':
        raise SystemExit('Usage: python3 bundle.py OUTPUT.zip')
    assemble(Path(sys.argv[1]))
