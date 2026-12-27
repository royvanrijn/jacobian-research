"""Directed checks for the binary window application BCW2."""
from flint import arb as A, ctx

ctx.prec = 200
f = 1/(2*A.pi()).sqrt()


def first_root(L):
    """DPC2 row 1 on [L,L+100], with its unchanged initial allowance."""
    q = A("1.111")
    z = A("5.75e-8")*(L+100)*q
    p = z*A("2.98")*q.sqrt()
    R = A(".99")-110*z
    assert q*L > 20000 and R > 0
    return (p/2+(p*p/4+R*(A("4.04")*A(".20")+A("1e-14"))/L).sqrt())/R


def check():
    H, E = A(21800), A(".0121")
    l, u = A(".55"), A(".798")
    q = A("1.111")
    assert l-11/H > A(".086") and 2*A(".086")*H > 1
    assert ((u+11/H)**2+A(".258")**2).sqrt()+A(".10") < A(".96")
    assert 65*E < 1 and A(3)/A(".15")**2 < 134
    assert 12*(A(".08")**2/2).exp() < A("12.1")
    assert A("12.1")+A("32.5") < 45
    C = A("4.68")*(q-l).sqrt()+A("17.3")*E+(A(6250).sqrt()+10000*E+45)/H
    assert C/l < 7 and A("1.46")*C*E < A(".067")
    D = u-l-A(".001")-A(20)/65**2-A(3)/24**2-134*E**2
    assert D > A(".217") and 14*f < A("5.6")
    c = (7/D).sqrt()+A("5.6")+7*E/D
    assert c < A("11.8") and A("3.03")*A("11.8")**2 < 422
    assert A("3.03")*((40/(u-l)).sqrt()+A("5.6"))**2 > 422
    for L in range(21800, 35000, 100):
        x = first_root(A(L))
        assert x < E
        old = u-l-A(".001")-294*x*x
        assert old > 0
        coeff = (40/old).sqrt()+(21/old).sqrt()+A("5.6")+295*x/old
        assert coeff < A("47.1")
    assert coeff > 47  # Last radius interval
    print("First selection coefficient below", c)
    print("DPC2 (6) on [34900,35000]", coeff)
    print("BCW2 passed all 132 intervals")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
