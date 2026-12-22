"""Run with sage -python check_bianchi_431_galois.py and PARI/GP.
The GP computation includes unconditional class group and unit certification.
The tangent-cone calculation only uses the two local rows and ONE tame square.
"""

from ast import literal_eval
from itertools import combinations
from subprocess import run

from sage.all import GF, PolynomialRing

GP = r"""
f=x^3-x-8; g=x^2-x+2; P=polcompositum(f,g)[1];
B=bnfinit(P,1);
print([B.disc,B.cyc,B.tu[1],bnfcertify(B)]);
w=nfisincl(g,P)[1]; y=nfisincl(f,P)[1];
C=bnfisprincipal(B,idealpow(B,B.gen[1],2))[2];
U=concat([-1,11+10*w],concat(lift(B.fu),[lift(nfbasistoalg(B,C))]));
res(b,T)={my(m=idealval(B,b,T)\2,v=b/4^m); forstep(i=1,7,2,if(idealval(B,v-i,T)>=3,return(i))); error("odd")};
for(i=1,6,T=idealprimedec(B,2)[i]; print([res(2*w+1,T),res(2*y+1,T),apply(z->res(z,T),U)]));
signread(b,T)={my(m=idealval(B,b,T)\2);if(nfmodpr(B,b/(-431)^m,T)^215==1,1,-1)};
for(i=1,4,T=idealprimedec(B,431)[i];if(T.e==2,print([nfmodpr(B,w,T),apply(z->signread(z,T),U)])));
readt(b,T)={my(v=b);if(idealval(B,b,T),error("nonunit"));if(nfmodpr(B,v,T)^((T.p^T.f-1)/2)==1,0,1)};
for(i=1,11, a=[[3,0],[1,2],[3,-2],[5,0],[-1,2],[-5,2],[3,2],[-3,4],[-1,4],[-5,4],[1,4]][i]; z=a[1]+w*a[2]; p=[3,11,11,5,7,23,23,29,29,37,37][i]; V=select(T->idealval(B,z,T)>0,idealprimedec(B,p));print([a,apply(T->[T.f,apply(b->readt(b,T),U)],V)]))
"""


def check():
    proc = run(
        ["gp", "-fqs", "512M"], input=GP, text=True, capture_output=True, check=True
    )
    assert not proc.stderr, proc.stderr
    output = list(map(literal_eval, proc.stdout.splitlines()))
    print(output)
    assert output[0] == [-63716023, [2], 2, 1] and len(output) == 20
    P = PolynomialRing(GF(2), names="a,b,x,y,c,z,h")
    a, b, x, y, c, z, h = P.gens()

    def lin(bits):
        return sum((r for r, t in zip(P.gens(), bits) if t), P.zero())

    def row(t, aux):
        V = [v for u, i, v in sorted(output[1:7]) if u == t]
        assert [i for u, i, v in sorted(output[1:7]) if u == t] == [1, 3, 7]

        def mat(residues):
            l, m, n = [lin([i in residues for i in v]) for v in V]
            return l + n, m + n, n

        e, f, d = mat((3, 7))
        i, j, _ = mat((3, 5))
        return [(d, f), (e, d), (aux, j), (i, aux)]

    M = row(7, z)
    N = row(5, h)
    assert M == [(a + c, 0), (x + c, a + c), (z, x), (y + c, z)]
    assert N == [(a + b + y + c, 0), (x + y + c, a + b + y + c), (h, x + y), (y + c, h)]
    tame = [lin([j < 0 for j in v]) for _, v in sorted(output[7:9])]
    assert tame == [a + b + y, a]
    # Three-cycle traces sum all coefficients. For a transposition use
    # the value on its square at the exchanged pair.
    for (r, s), places in output[9:]:
        assert len(places) in (1, 2)
        assert [f for f, v in sorted(places)] in ([3], [6], [1, 2])
    readings = [lin(max(places)[1]) for _, places in output[9:]]
    assert readings == [b, a + b + x, a + x, 0, c, a + x, a + b + x, 0, 0, x, x + y]
    minors = [i * l - j * k for A in (M, N) for (i, j), (k, l) in combinations(A, 2)]
    J = P.ideal(minors + [tame[1] ** 2])
    assert tame[0] ** 2 in J
    basis = J.normal_basis()
    assert len(basis) == 32
    assert [sum(t.degree() == i for t in basis) for i in range(4)] == [1, 7, 15, 9]
    print("Hilbert function (1,7,15,9), upper length 32.")


if __name__ == "__main__":
    check()
