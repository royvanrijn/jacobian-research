#!/usr/bin/env python3
"""Certify the ramified-class test for the octahedral lift by PARI/GP.

No stored Hecke algebra is used. Each row gives the discriminant,
number of dyadic roots, class invariants, certification, ramified
rational primes, their class bits, a rational test prime and the
class bit of its degree-two prime.
"""

import subprocess


def main():
    gp = r"""
bit(K,a) = lift(bnfisprincipal(K,a,0)[1]%2);
ram(K,p) = select(a->a.e==2,idealprimedec(K,p))[1];
{
for(i=1,2,
    K=bnfinit([x^3-x^2+14*x-16,x^3-x^2+22*x+16][i],1);
    pr=Vec(factor(abs(K.disc))[,1]);
    l=[7,5][i];
    t=select(a->a.f==2,idealprimedec(K,l))[1];
    print([K.disc,#polrootspadic(K.pol,2,70),K.cyc,bnfcertify(K),
        pr,vector(#pr,j,bit(K,ram(K,pr[j]))),l,bit(K,t)]);
)
}
"""
    result = subprocess.run(
        ["gp", "-fq"], input=gp, text=True, capture_output=True, check=True
    )
    assert not result.stderr, result.stderr
    print(result.stdout, end="")
    assert result.stdout.splitlines() == [
        "[-3431, 3, [2], 1, [47, 73], [0, 0], 7, 1]",
        "[-13823, 3, [2], 1, [23, 601], [1, 1], 5, 1]",
    ]


if __name__ == "__main__":
    main()
