"""Two-descent enumeration of the selected row, independent of the ternary counts."""
import hashlib
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor


def block(i):
    program = """read("descent.gp");
{
forprime(q=%d,%d,if(q%%4==3 && kronecker(q,431)==-1,
 if(desc(-13*q)[1]==2 && desc(-137*q)[1]==2 && desc(-181*q)[1]==0,
   v=desc(-13*137*181*q);
   if(v[1]!=2 || (v[2]!=0 && v[2]!=2),error("unexpected plane ",q));
   print(q," ",v[2]/2))));
}
""" % (i*5000+1, (i+1)*5000)
    run = subprocess.run(["gp", "-q", "-f", "-s", "256M"], text=True, input=program, cwd=Path(__file__).parent,
                         capture_output=True, check=True)
    for line in run.stderr.splitlines():
        if line.strip() and 'Warning: new stack size' not in line:
            raise RuntimeError(run.stderr)
    return [s for s in run.stdout.splitlines() if s and s[0].isdigit()]


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=8) as pool:
        data = [s for rows in pool.map(block, range(40)) for s in rows]
    print(len(data), sum(s.endswith(' 1') for s in data))
    digest = hashlib.sha256(''.join(s+'\n' for s in data).encode()).hexdigest()
    print(digest)
    if digest != "121780e8805e4b4b557fbbad651bb1dcac2a72ba315597e98e5b72499b98a65d":
        raise ValueError("two-descent labels differ from the theta calculation")
    if len(data) != 567 or sum(s.endswith(' 1') for s in data) != 279:
        raise ValueError("two-descent check failed")
