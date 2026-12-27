"""Directed margins for SSP1–SSP3. Run with python-flint."""
from flint import arb as A, ctx

ctx.prec = 200
pi = A.pi()
f = 1/(2*pi).sqrt()
Q0 = A(1300)
Q1 = A(50000)
g = A("2e-8")


def affine():
    assert A(3).sqrt()*f/2 < A(".35") and 3*f/4 < A(".30")
    k = (-A(2)).exp()/pi
    c = (A(3)/2).sqrt().erfc()/(2*f*(-A("1.5")).exp())
    assert A(".58")*A(3).sqrt() > 1
    assert (1/(A(".42")*k)).sqrt() < A("7.5") and 1/(A(".42")*2*k*c) < 62
    assert A("4.68")*(1+1/Q0).sqrt() < A("4.69")
    assert A("2.5")/Q0.sqrt() < A(".07")
    a = A(".60")/A(3).sqrt()
    assert a*A("4.68")+A(".35")*(A("2.5")+A("4.69")+A(".07")+A("7.5")) < 7
    assert a*A("17.3")+A(".35")*(10+A("17.3")+10+62) < 42
    # For larger Q the cutoff uses 1.02 Q so the tail decreases.
    assert A("1.02")*4/3+A(112)/Q0 < A("1.45")
    tail = 32*(-A(".04")**2*Q0**2/4).exp()
    assert tail*A("3.2")*Q0 < A(".01") and tail*165 < A(".01")
    assert A(8)/3*7+A(".01") < 19


def weight():
    L = Q1+32
    d = g*L
    u = A("6.32")
    a = 1-g*g/4
    assert A("6.31")/a < u and 1/a < A("1.001")
    assert (u*d).exp() < A("1.01")
    H = ((u+d/a)**2+1/a)*(u*d).exp()
    assert H < 43
    assert 1-A("1.5")*u*g*Q1-22*d*d > A(".99")
    assert 43*((pi/2).sqrt()+1/(2*Q0))+A(".6")*A("6.4") < 60
    assert (A("6.31")+d/2+A(".01"))*(A("6.33")*d).exp() < A("6.4")
    assert 8*pi*Q1**2*((-A("60.5")).exp()+A(130-512).exp()) < A("1e-14")
    assert 2*f*u < A("5.05") and 19*u < 121 and 60*d < A(".061")
    assert A(3).sqrt()-1 < A(".74")


def signed_area():
    for Q, C, B, cap in [(Q0,"3.2",118,"12.3"), (A(20000),"2.98",110,"11.5")]:
        for i in range(1,201):
            x,z = A(i-1)/10000,A(i)/10000
            l = A(".508")+7*z*z
            d = l+A("1.6")/Q
            a = (145+1500*z)/Q
            h = a+A("4.68")*l.sqrt()+A("17.3")*z
            U = d*a+A("4.68")*(d**3/3).sqrt()+A("17.3")*d*z
            V = A(3).sqrt()/2*h*h*z+(A("2.5")*l.sqrt()+10*z)/Q
            T = 14*z+(A(40).sqrt()/2+30*z)/Q
            N = 2*U+T
            M = 2*U+4*V+2*T
            cost = (A("5.05")*(A(".74")*M+A(".26")*N)+A(".6")*M
                    +121/Q+A(".061")*(A(C)+B*z))
            assert cost < A(cap)+490*x
        print("Signed coefficients for Q >=", Q, cap, 490)


def recuts():
    # Same intervals and q values as DPC2. Use BCW2 on the first recut.
    rows = [("1.26", "1"), ("1.111","1"), (".893",".445"),
            (".864",".44"), (".856",".42"), (".846",".42")]
    terminal = []
    for base in range(21800,35000,100):
        L, H = A(base), A(base+100)
        P = A("4.04")*A(".20")
        for i,(r,s) in enumerate(rows):
            scale = A(s)
            q = A(r)/scale
            L,H = L*scale,H*scale
            assert q*L > Q0 and q*H < Q1
            u = A("1e-8")*H*q
            c = A("11.5") if q*L > 20000 else A("12.3")
            R = A(".99")-490*u
            b = c*u*q.sqrt()
            y = (P+A("1e-14"))/L
            E = (b/2+(b*b/4+R*y).sqrt())/R
            assert R > 0 and E**2 < A(".0004")*q
            if i == 0:
                continue
            if i == 1:
                assert E < A(".0121")
                P = 422*E*E
            elif i < 5:
                length = A(".20") if i == 2 else A(".24")
                D = length-A(".022")-134*E*E
                assert D > 0
                C = (7/D).sqrt()+A("3.2")+7*E/D
                P = A("3.03")*C*C*E*E
            else:
                terminal.append(E*H.sqrt())
    print("Maximum terminal upper bound",max(terminal,key=float))
    assert all(t < A(".03402") for t in terminal)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    affine()
    weight()
    signed_area()
    recuts()
    print("SSP1–SSP3 checks passed")
