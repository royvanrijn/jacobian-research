"""Generate the first prime rectangle of THETA_PRIME_CODES.md, using PARI/GP."""
import json
import sys
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] /
                       "arithmetic/hecke-slice-profiles/replay"))
from check_selmer_line import COMMON, LOCAL_TESTS, gp

RECTANGLE = r"""
{
  my(P=List(),Q=List());
  forprime(p=3,3000,
    if(kronecker(p,431)==-1,
      if(p%4==1 && #P<11,listput(P,p));
      if(p%4==3 && #Q<64,listput(Q,p))));
  require(#P==11 && #Q==64,"prefix sizes");
  print(Vec(P)); print(Vec(Q));
  my(X=apply(vertex,Vec(P)),Y=apply(vertex,Vec(Q)),Z=v->v[3]*u^v[4][2]);
  print(vector(#Q,j,sum(i=1,#P,
    my(b=localbit(Y[j],Z(X[i]),0));
    require(b==localbit(X[i],Z(Y[j]),0),"graph symmetry");
    2^(i-1)*b)))
}
"""


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for the prime example")
    rows, primes, columns = map(json.loads, gp(COMMON + LOCAL_TESTS + RECTANGLE).splitlines())
    assert rows == [13, 17, 37, 73, 89, 101, 113, 137, 181, 193, 233]
    assert len(primes) == len(columns) == 64 and primes[-1] == 1567
    assert all(0 <= c < 2048 for c in columns)
    words = [sum(((x & c).bit_count() % 2) << j for j, c in enumerate(columns))
             for x in range(1, 2048)]
    assert len(set(words)) == 2047 and 0 not in words
    first = 0
    overlap = 64
    for a, b in combinations(words, 2):
        hit = a & b
        assert hit
        first = max(first, (hit & -hit).bit_length())
        overlap = min(overlap, hit.bit_count())
    mask = (1 << first) - 1
    distance = min((x & mask).bit_count() for x in words)
    final_distance = min(x.bit_count() for x in words)
    assert (first, primes[first - 1], distance) == (52, 1319, 15)
    assert (final_distance, overlap) == (18, 2)
    print(f"first intersection at n={first}, q={primes[first-1]}, d={distance}")
    print(f"n=64, q={primes[-1]}, d={final_distance}, I={overlap}")


if __name__ == "__main__":
    main()
