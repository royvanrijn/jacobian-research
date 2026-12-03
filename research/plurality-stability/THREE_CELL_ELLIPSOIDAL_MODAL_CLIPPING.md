# Clipping in the radial spectral residual norm

The radial comparison gives a quadratic constraint on the residual
after projecting onto a trial mode. Retaining that quadratic form
makes a stricter amplitude test possible than replacing it by a
single \(L^2\) budget. This applies to every width profile that can
meet the aligned-arc comparison, without stationarity assumptions.
[Flat radial row](THREE_CELL_FLAT_ROW_SPECTRAL.md)
· [Full-row comparison](THREE_CELL_FULL_ROW_TILT_COMPARISON.md)

## The residual quadratic form

Write \(H=L^2(W\,dn)\) for the lower-row Hilbert space, and
let \(C\) be the column map for the retained centered features.
Set \(K=CC^{\mathsf T}\), and denote the ordinary balance subspace
by \(H_0\). If the omitted operator costs at most \(\tau\)
relative to the full corrected row, the full comparison and
the lower-row bound imply the necessary inequality
\[
 a\|z\|_H^2\le\langle z,Kz\rangle_H,\qquad a=2-\tau.
\]
Let \(\varphi\in H_0\) be a unit trial, \(P\) the orthogonal
projection in \(H_0\) away from \(\varphi\), and set
\[
 B=aI-PKP,\qquad
 b=PK\varphi,\qquad
 \lambda=\langle\varphi,K\varphi\rangle_H .
\]
Use \(B\) on the projected subspace. Assume its positive gap
is at least \(\delta>0\). Decompose \(z=A\varphi v+r\)
in the label plane, where \(|v|=1\) and \(Pr_i=r_i\).
Completing the square in the necessary inequality gives
\[
 \big\|B^{1/2}(r-AB^{-1}b\,v)\big\|_H^2
       \le A^2\big(\lambda-a+\langle b,B^{-1}b\rangle_H\big).
 \tag{EC1}
\]
The norm on the left sums the three label coordinates. In
particular their tilted moments use the same residual budget.
The same Schur complement applies to multiple orthogonal trials.

## Directed support witnesses

For a measurable test vector \(w\), let
\(S_w=\int h_{\Delta_3-p_*}(w)\,W\,dn\), where
\(h_{\Delta_3-p_*}(w)=\max_i w_i-\sum_i w_i/3\).
Every width profile satisfies \(\langle w,z\rangle_H\le S_w\).
In the following formulas \(P\) also projects away the ordinary
balance vector when applied to a test outside \(H_0\).
Define
\[
 Q_w=\sum_i\langle P w_i,B^{-1}P w_i\rangle_H .
\]
Cauchy–Schwarz in (EC1) gives the necessary bound
\[
 A\left[\sum_i v_i\langle w_i,\varphi\rangle_H
   -\frac{\|b\|_H\|P w\|_H}{\delta}
   -\sqrt{(\lambda-a+\|b\|_H^2/\delta)Q_w}\right]\le S_w .
 \tag{EC2}
\]
If its left coefficient is positive, a single test field excludes
every amplitude above the corresponding threshold. A direction
ball is handled by bounding the change of its first term by
the direction radius times \((\sum_i\langle w_i,\varphi\rangle_H^2)^{1/2}\).

There is no need to invert an interval matrix. Put
\(G_c=C^{\mathsf T}PC\), \(M=aI-G_c\), and
\(h_i=C^{\mathsf T}Pw_i\). Woodbury gives
\(Q_w=a^{-1}[\|Pw\|_H^2+\sum_i h_i^{\mathsf T}M^{-1}h_i]\).
For any exact dyadic proposal \(g_i\), complete the square to get
\[
 h_i^{\mathsf T}M^{-1}h_i
 \le 2h_i^{\mathsf T}g_i-g_i^{\mathsf T}Mg_i
             +\frac{\|h_i-Mg_i\|^2}{\delta}.
\]
The test fields are constant on finite radial panels. All their
overlaps with the weight, the balance vector and the features
use Gaussian powers integrated by the incomplete gamma recurrence.

## Transport of a fixed amplitude cap

For a later row \(W_s\) and trial \(\varphi_s\), use the probe
\(g=(W_s/W)\varphi_s\) in the original Hilbert space.
Its vector pairing with \(z\) equals the new modal vector.
By (EC1), a previously verified \(A\le A_*\) implies
\[
 \left|\int W_s\varphi_s z\,dn\right|
 \le A_*\left[
 |\langle g,\varphi\rangle_H|
 +\left(\frac{\|b\|_H}{\delta}
        +\sqrt{\frac{\lambda-a+\|b\|_H^2/\delta}{\delta}}\right)
        \|Pg\|_H
 \right].
\]
The two inner products use the original Gram because the
numerator of \(g\) is a combination of the same radial feature
functions and the ordinary balance term. For a sharper bound on
the square-root term, evaluate \(\langle Pg,B^{-1}Pg\rangle_H\)
using the same finite resolvent as in (EC2).
In a directed scout at \(29/40\), this transported cap raises the
first-tilt gain to \(0.6386\). The conditional iteration then
stalls before the strict terminal test. The cap and
the smaller-amplitude comparison are separate inequalities.

## Directed amplitude exclusions at \(29/40\)

Use the flat exterior \(11/25\) at scaled radius ten and the
initial first gain \(12/25\). The spectral trial is
\(Cu/\|Cu\|_H\) for the exact dyadic vector in the receipt.
The checker certifies the complementary norm below \(24/25\)
for the finite Gram and includes the omitted trace in \(a\).
Sixteen adjoining angle intervals cover \([0,\pi/3]\), the
ordered label directions up to permutation. For a fixed panel
field the directional term is a linear combination of cosine
and sine. The checker verifies that it is positive on the angle
interval and uses concavity to bound it at the endpoints, or
retains a direct interval lower bound. The resulting comparison
excludes \(A\ge101/400=0.2525\) for every direction, with directed
margin greater than \(0.000159\) in (EC2) after dividing by \(A\).
It also verifies the following stronger caps within distance
\(1/200\) of each listed direction.

| Direction | Excluded amplitudes |
| --- | ---: |
| \((2,-1,-1)/\sqrt6\) | \(A\ge43/200\) |
| \((1,0,-1)/\sqrt2\) | \(A\ge1/4\) |

All test fields, spectral trial coefficients and inverse proposals
are exactly retained. The comparison at \(29/40\) still requires
controlling the profiles below these amplitude caps.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_clipping.py --verify --workers 6
~~~

[Checker](check_three_cell_ellipsoidal_clipping.py)
· [Directed receipt](three_cell_ellipsoidal_clipping_verification.json.xz)
