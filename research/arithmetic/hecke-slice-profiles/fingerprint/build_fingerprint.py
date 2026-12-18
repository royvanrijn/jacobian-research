#!/usr/bin/env python3
"""Build or compare data/class_field_fingerprint.json, the output of class_field_fingerprint.gp.

    build_fingerprint.py run LO HI       run gp (PARI/GP 2.15) on the range and write the data file
    build_fingerprint.py parse RAW       write the data file from an existing gp output
    build_fingerprint.py compare RAW     compare an existing gp output with the data file

The data file lists, for every odd squarefree N in the range, the cubic fields of discriminant N or -N in which
2 splits completely, with the class groups and 2-Selmer bases of the cubic field and of its quadratic resolvent.
The meaning of the Selmer rows is described at the top of class_field_fingerprint.gp.
"""
import json
import os
import pathlib
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "class_field_fingerprint.json"


def parse(text):
    version = bounds = None
    fields = []
    done = False
    for line in text.splitlines():
        line = line.strip()
        parts = line.split(";")
        if parts[0] == "pari":
            version = json.loads(parts[1])
        elif parts[0] == "range":
            bounds = [int(parts[1]), int(parts[2])]
        elif line == "done":
            done = True
        elif len(parts) == 5 and parts[0].isdigit():
            quadratic, cubic = json.loads(parts[3]), json.loads(parts[4])
            fields.append({"level": int(parts[0]), "disc": int(parts[1]), "polynomial": parts[2],
                           "quadratic": {"certified": quadratic[0], "class_group": quadratic[1], "selmer": quadratic[2]},
                           "cubic": {"certified": cubic[0], "class_group": cubic[1], "selmer": cubic[2]}})
        elif line and "Warning" not in line:
            raise SystemExit(f"unexpected output line: {line[:120]}")
    if not done or version is None or bounds is None:
        raise SystemExit("the gp output is incomplete")
    return {"source": "fingerprint/class_field_fingerprint.gp", "pari_version": version, "range": bounds, "fields": fields}


def dump(record):
    head = {k: v for k, v in record.items() if k != "fields"}
    lines = [json.dumps(f, separators=(",", ":")) for f in record["fields"]]
    return json.dumps(head)[:-1] + ', "fields": [\n' + ",\n".join(lines) + "\n]}\n"


def main(argv):
    if len(argv) == 4 and argv[1] == "run":
        env = dict(os.environ, FINGERPRINT_LO=argv[2], FINGERPRINT_HI=argv[3])
        done = subprocess.run(["gp", "-q", str(HERE / "class_field_fingerprint.gp")], stdin=subprocess.DEVNULL,
                              capture_output=True, text=True, env=env, check=True)
        record = parse(done.stdout)
    elif len(argv) == 3 and argv[1] in ("parse", "compare"):
        record = parse(pathlib.Path(argv[2]).read_text())
    else:
        raise SystemExit(__doc__)
    if argv[1] == "compare":
        stored = json.loads(DATA.read_text())
        same = stored == record
        print("PASS" if same else "FAIL", f"the gp output equals the stored fingerprint ({len(record['fields'])} fields)")
        return 0 if same else 1
    DATA.write_text(dump(record))
    print(f"wrote {DATA.name}: {len(record['fields'])} fields, range {record['range']}, PARI {record['pari_version']}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
