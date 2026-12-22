#!/usr/bin/env python3
"""Screen fixed marks, then test on two successive sets of first-zero primes.

Python 3.10+ for the recorded table. Use Sage -python with --replay to
regenerate the table with PARI/GP. Interpretations as second bits use BSD0.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
from itertools import combinations, product
from math import prod

P = [2393, 5393, 6217, 7673, 11497, 15193, 19417, 22993, 27457, 28097,
     28537, 34337, 35569, 36097, 39937, 43777, 51449, 51473, 52081, 53617,
     56569, 58193, 60737, 60953, 60961, 62929, 66721, 72617, 85889, 87721]
TRAIN, TEST, FINAL = P[:10], P[10:20], P[20:]
SELECT = [6217, 22993]
MIXED = [28537, 51473]
# Singletons, increasing pairs within TRAIN, TRAIN x TEST and (SELECT + MIXED) x FINAL.
GROUPS = [P, [a*b for a, b in combinations(TRAIN, 2)],
          [a*b for a, b in product(TRAIN, TEST)], [a*b for a, b in product(SELECT + MIXED, FINAL)]]
VALUES = [
    [0, 8, 16, -8, -128, 0, 120, 56, 0, -24,
     64, -8, -16, -16, 8, 40, 64, 40, -88, -32,
     -160, -8, -8, 8, 8, 104, 88, -64, -8, -440],
    [312, 24, -696, -16, 160, 168, 40, 240, -248, -40,
     -48, -736, 768, -344, 56, 512, -1056, 128, 272, 184,
     -1848, 3448, 104, 176, 144, 136, 24, -656, -528, -1816,
     -528, -752, -432, 856, -2088, -376, -2592, -3480, -200, -712,
     192, 1608, -72, 56, 40],
    [-128, -112, 0, 216, 248, -496, -768, -560, 64, -208,
     360, 1416, 184, 952, 568, -456, -176, -1024, -32, 408,
     -344, -24, -320, 176, -1176, -136, -88, -72, 528, -1048,
     -592, 16, -312, 72, -560, -104, -248, 2040, -584, -1144,
     -2112, 88, -136, -456, -616, 3224, 232, 416, 80, 528,
     760, -416, 736, -624, -936, 392, 296, 424, 224, -616,
     8, -304, -232, -16, 1280, -672, -232, -32, 304, 1440,
     -552, -696, -384, -488, 856, -296, -696, 0, 424, 544,
     520, 1664, 296, 1592, 432, -3856, 296, -856, 1976, -136,
     296, -1272, 592, -376, -264, 1040, -1616, -1184, -352, 368],
    [-880, -704, 312, -80, 2256, -64, -600, -32, 80, -296,
     1120, -208, -824, 1136, -1088, -3352, -1176, -168, -480, 392,
     680, 560, -648, -1016, 1040, -512, 440, -360, -120, -1080,
     -352, 4392, -2864, 5392, -512, 0, 288, -520, 736, -48],
]

# For each ell count all representations by the primitive binary form.
# Use one root modulo 431 and restore the whole proper automorphism orbit.
ENUM = r"""
count(v,n)={
 my([w,a,b,c,A,B,C]=v,r=lift(sqrt(Mod(a*n,431))),h=sqrtint(a*n),cnt=0,g=gcd([A,2*B,C]),f=Qfb(A/g,2*B/g,C/g),d=f.disc);
 if(d>=-4 && f!=Qfb(1,1,1),error("extra unit"));
 forstep(l=r-431*((h+r)\431),h,431,
  my(m=a*n-l^2); if(m%(431*g),next);
  m=m\(431*g);
  my(V=qfbsolve(f,m,3));
  for(i=1,#V,
    my([y,z]=V[i]);
    for(k=1,if(d==-3,3,1),
      my(t=b*y+c*z);
      cnt+=((t-l)%a==0)+((t+l)%a==0);
      [y,z]=[-z,y+z]
    )
  )
 );
 w*cnt
};
tht(n)=sum(i=1,#F,count(F[i],n));
"""


def regenerate(jobs, controls=False):
    from check_prime_pairing import BASE, gp
    from check_prime_spin import forms
    marks = gp(BASE + r"""
forprime(p=2,87721,if(admissible(p)&&ellrank(curve(p))[3]==0,print(p)))
""")
    assert list(map(int, marks.split())) == P
    data = forms()
    assert len(data) == 26
    assert all(0 < a < 239 and A*C-B*B == 4*a for _, a, b, c, A, B, C in data)
    seed = ENUM + 'F=' + str(data) + ';\n'

    def one(m):
        return int(gp(seed + 'print(tht(' + str(17447*m) + '))\n', stack="128M"))

    groups = [P, [19417*2393]] if controls else GROUPS
    with ThreadPoolExecutor(jobs) as pool:
        return [list(pool.map(one, group)) for group in groups]


def sign(c):
    assert c % 8 == 0
    return 1-2*((c//8) % 2)


def assess(C, marks, sample):
    others = [q for q in sample if q not in marks]

    def word(q):
        # z_a(q) x product of m(p,q), symmetric in the selected marks.
        return sign(C[q])**(len(marks)-1) * prod(sign(C[a])*sign(C[a*q]) for a in marks)

    weights = [Fraction(1, q) for q in others]
    values = [word(q) for q in others]
    score = sum(w*v for w, v in zip(weights, values))/sum(weights)
    return score, values.count(1), ''.join('+' if x == 1 else '-' for x in values)


def tail(sample, score):
    # Fixed training orientation, one-sided reference tail over all 1024 sign lists.
    w = [Fraction(1, q) for q in sample]
    threshold = sum(w)*score
    return sum(sum(x*y for x, y in zip(v, w)) >= threshold
               for v in product((-1, 1), repeat=len(w)))


def report(values):
    C = {q: v for keys, row in zip(GROUPS, values, strict=True)
         for q, v in zip(keys, row, strict=True)}
    assert len(C) == 215 and [C[q] for q in [19417, 2393, 19417*2393]] == [120, 0, 168]
    assert all(v % 8 == 0 for v in C.values())
    selected = []
    tails = []
    for size in (1, 2):
        ranked = sorted(combinations(TRAIN, size),
                        key=lambda S: (-abs(assess(C, S, TRAIN)[0]), S))
        for marks in ranked[:10 if size == 1 else 4]:
            score, plus, word = assess(C, marks, TRAIN)
            follow, count, newword = assess(C, marks, TEST)
            orientation = 1 if score > 0 else -1
            keep = [q for q in TRAIN if q not in marks][1:]
            drop = assess(C, marks, keep)[0]
            print(marks, word, plus, '%+.5f' % score, '%+.5f' % drop,
                  newword, count, '%+.5f' % follow, tail(TEST, follow*orientation))
            if size == 1:
                tails.append(tail(TEST, follow*orientation))
                if score*drop > 0 and score*follow > 0:
                    selected.append(marks[0])
    assert sorted(selected) == SELECT
    assert min(tails) == 56
    print('fair independent reference, best of ten', 1-(1-min(tails)/1024)**10)
    for a in SELECT:
        # Prediction fixed before computing these pairs: B2(a*q) = 1 in excess.
        score, _, word = assess(C, [a], FINAL)
        counts = [sum(sign(C[a*q]) == -1 for q in sample if q != a)
                  for sample in (TRAIN, TEST, FINAL)]
        assert counts == [6, 7, 3 if a == 6217 else 5]
        ones = counts[-1]
        print(a, word, '%+.5f' % score, 'second ones', ones,
              'directional tail', tail(FINAL, -sign(C[a])*score))
    # Reverse the training rectangle. Fix the only perfect pair, test on FINAL.
    perfect = [list(pair) for pair in combinations(TEST, 2)
               if abs(assess(C, pair, TRAIN)[0]) == 1]
    assert perfect == [MIXED] and assess(C, MIXED, TRAIN)[1] == 0
    score, plus, word = assess(C, MIXED, FINAL)
    print(MIXED, word, '%+.5f' % score, 'negative', 10-plus,
          'directional tail', tail(FINAL, -score))
    return C


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay', action='store_true')
    parser.add_argument('--jobs', type=int, default=3)
    parser.add_argument('--controls', action='store_true',
                        help='regenerate the prime list, singletons and the 19417 x 2393 control')
    args = parser.parse_args()
    if args.controls:
        assert regenerate(args.jobs, True) == [VALUES[0], [168]]
    if args.replay:
        assert regenerate(args.jobs) == VALUES
    report(VALUES)
