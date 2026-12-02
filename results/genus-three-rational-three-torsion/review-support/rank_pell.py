"""Focused reviewer diagnostics from the displayed PDF constants (Sage 10.9).

Internal corroboration using installed Sage/PARI/mwrank, not an independent
implementation, external replay, or proof of historical priority.
"""
from sage.all import EllipticCurve, PolynomialRing, PowerSeriesRing, QQ

R = PolynomialRing(QQ, "t")
t = R.gen()
F = t**8-6*t**7-t**6+18*t**5+93*t**4-36*t**3-4*t**2+48*t+16
A = -t**8+8*t**7-4*t**6-52*t**5-115*t**4+296*t**3+746*t**2+764*t-139
S = PowerSeriesRing(QQ, "s", default_prec=20)
series = S(list(reversed(A.list()))) * S(list(reversed(F.list()))).sqrt()
B = sum(series[12-k]*t**k for k in range(13))
assert B**2-F*A**2 == 19440000
print("Pell polynomial B reconstructed from the PDF definition:", B)
print("Pell norm:", B**2-F*A**2)

for h in [QQ(3)/2, -QQ(3)/4, -QQ(7)/6]:
    E = EllipticCurve([0,h*h,0,2*h*(h+1),(h+1)**2])
    raw_pari = E.pari_curve().ellrank()
    C = E.integral_model().mwrank_curve()
    assert C.rank() == 0 and C.certain()
    assert raw_pari[1] == 0
    assert E.rank(use_database=False, proof=True, algorithm="pari") == 0
    print("h =", h, "label =", E.cremona_label(),
          "PARI ellrank =", raw_pari,
          "mwrank =", C.rank(), "certain =", C.certain(),
          "torsion order =", E.torsion_order(),
          "conductor =", E.conductor())
print("PASS: separate mwrank/PARI zero upper bounds, labels and Pell reconstruction.")
