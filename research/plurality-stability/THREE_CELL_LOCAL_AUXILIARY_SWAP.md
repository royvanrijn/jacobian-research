# Finite local auxiliary swaps at a maximizing partition

Let \(A\) be an ordinary balanced planar Gaussian noise-stability
maximizer at \(0<r<1\). For distinct labels \(i,j\), select any
measurable \(E\subset A_i\), \(F\subset A_j\) of equal positive
Gaussian mass. Put \(U_i=T_r1_{A_i}\), \(g=1_E-1_F\),
\(s=1_E+1_F\), and \(\|u\|_r^2=\langle u,T_ru\rangle\).
Then
\[
  \langle g,U_i-U_j\rangle
      \ge \tfrac12\|g\|_r^2+\frac{\arcsin r}{\pi}\|s\|_r^2.     \tag{XS1}
\]
The term on the positive sum \(s\) persists when the endpoint
sets are close and their signed energy almost cancels.
Neither set needs a radial description. The comparison holds
at the maximizing correlation itself without a slope condition.

Use one independent standard Gaussian coordinate \(Z\). In \(E\),
change label \(i\) to \(j\) exactly on \(Z>0\). In \(F\), change
\(j\) to \(i\) exactly on \(Z<0\). The complement of \(E\cup F\)
keeps its original labels. Equal masses and halfspace probabilities
give exact ordinary balance. The planar maximizer extended to
three dimensions remains optimal there by dimension reduction.
[Dimension reduction for balanced maximizers](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).

The transfer field in the direction \(\mathbf e_j-\mathbf e_i\)
is \(h=\tfrac12g+s(1_{\{Z>0\}}-\tfrac12)\). Its cross term against
the original partition is \(-\langle g,U_i-U_j\rangle\), since
averaging over \(Z\) leaves \(g/2\). Its exact quadratic gain is
\(2\|h\|_r^2\) in the three-dimensional \(r\)-norm. The two
terms of \(h\) are orthogonal for the product noise operator.
The covariance of the two centered halfspace indicators in the
auxiliary coordinates is \(\arcsin(r)/(2\pi)\), by the
bivariate quadrant probability formula. This gives
\(2\|h\|_r^2=\tfrac12\|g\|_r^2+(\arcsin r/\pi)\|s\|_r^2\).
The gain is nonpositive, proving (XS1).

For comparison the deterministic balanced swap requires
\(\langle g,U_i-U_j\rangle\ge\|g\|_r^2\).
Write \(M=\|1_E\|_r^2+\|1_F\|_r^2\),
\(C=\langle1_E,T_r1_F\rangle\), and \(c=\arcsin(r)/\pi\).
The lower bound in (XS1) exceeds that of the deterministic
test whenever
\[
                     \frac C M>\frac{1/2-c}{1+2c}.
\]
Thus the two tests can be used together. The auxiliary
test is particularly relevant when noise often takes one
selected set into the other.

## Unequal masses and a local score consequence

For unequal masses \(m_E,m_F>0\), use an upper auxiliary
halfline of probability \(\lambda/m_E\) on \(E\) and a lower
halfline of probability \(\lambda/m_F\) on \(F\), where
\(0<\lambda\le\min(m_E,m_F)\). Let their endpoints be
\(q_E,q_F\). This preserves the Gaussian masses exactly.
The transfer field has mean in the auxiliary coordinate
\(\lambda g_0\), where \(g_0=1_E/m_E-1_F/m_F\). Its degree-one
auxiliary Hermite coefficient is the positive field
\(b=\phi(q_E)1_E+\phi(q_F)1_F\). Infinite endpoints give zero
density. Orthogonality of Hermite degrees and positivity of each
\(r^n T_r\) give the necessary bound
\[
 \langle g_0,U_i-U_j\rangle
    \ge\lambda\|g_0\|_r^2+\frac r\lambda\|b\|_r^2.              \tag{XS2}
\]
This test retains the same planar labels outside the two
selected pieces throughout.

Let \(W=U_i-U_j-\beta_i+\beta_j\) in an actual maximizing
partition. If \(E,F\) of equal mass \(m>0\) are both contained
in a region whose Gaussian-relative Mehler kernel is at least
\(k>0\) on its square, and \(|W|\le\epsilon\) on their union,
then (XS1) implies
\[
                   \epsilon\ge 2c k m .
\]
Indeed the adjusted price term cancels, the left side in (XS1)
is at most \(2m\epsilon\), and its positive-sum term is at
least \(4c k m^2\). This bounds the mass of simultaneous
near-tie sets on the two sides. Geometry or spatial probes are
still required to supply such sets for the unresolved profiles.

## A fixed-region linear cut on the actual Gaussian assignment

Fix disjoint spatial regions \(E_0,F_0\) of equal mass \(m\).
They need not be perfectly assigned. Let
\[
 \eta=\gamma(E_0\setminus A_i)+\gamma(F_0\setminus A_j),\qquad
 L_0=\langle T_r(1_{E_0}-1_{F_0}),f_i-f_j\rangle,\qquad
 {\cal R}_0=\tfrac12\|1_{E_0}-1_{F_0}\|_r^2+
             \tfrac{\arcsin r}{\pi}\|1_{E_0}+1_{F_0}\|_r^2 .
\]
On \(U=E_0\cup F_0\) let \(K_*\) be any uniform upper
on \(M_r(x,y)\) for \(x,y\in U\), and let
\(L_*=\min(2,L\,\operatorname{diam}U)\) with the uniform
pair-score gradient bound \(L=r\sqrt{2/\pi}/\sqrt{1-r^2}\).
Then every actual maximizer satisfies the affine cut
\[
    L_0+
      \left[L_*+8K_*m\left(\tfrac12+\tfrac{\arcsin r}{\pi}\right)\right]
                      \eta \ \ge\ {\cal R}_0 .                 \tag{XS2}
\]
To prove it, trim \(E_0\cap A_i,F_0\cap A_j\) to their common
mass \(m'\), with \(m-m'\le\eta\). The two removed pieces have
identical mass \(m-m'\). The score contrast integral thus
changes by at most \(L_*(m-m')\) using oscillation on \(U\).
For each of the signed difference and sum fields, the
\(L^1\) difference from its fixed-region field is \(2(m-m')\),
and the sum of their \(L^1\) norms is at most \(4m\).
By the kernel upper the difference of the corresponding
squared noise norms is at most \(8K_*m(m-m')\). Substitute
in (XS1). If \(m'=0\), use the same inequalities with the
zero test. Both \(L_0\) and \(\eta\) measure the same
unknown assignment. The sector layout elsewhere is arbitrary.
In particular (XS3) can be retained as a fixed spatial-probe
row without introducing products of unknown slice masses.
One global bound for a bounded \(U\subset B_R\) is
\(K_*\le d^{-1}e^{rR^2/(1+r)}\), where \(d=1-r^2\).

## Two directed .920 witnesses with pure or nearly pure core

The verifier has two exact inputs of equal-mass unions of
polar rectangles and rational angular phase choices. They
are based on the finite root extension to its full radial
panels and the positive-corridor balanced mean width law.
The first has the same elementary volume masses after a
rational ordinary balance correction. The second uses
the exact mean of each finite width law in its panels.
Both specify consecutive angular arcs with fitted phases.
The witness verification checks exact ordinary balance,
full containment in the correct labels, and exact equal
Gaussian masses of the selected regions.

At \(.920\), for the root reconstruction with \(m=.0015\)
the auxiliary gain exceeds \(5\cdot10^{-6}\). For the corridor
reconstruction with \(m=.004\) it exceeds \(6.6\cdot10^{-5}\).
The replay also verifies that the deterministic swap of the
same patches decreases stability in both cases. The theorem
covers the two specified realizations and every assignment
that strictly violates (XS3).

For verification, expand the exact polar Mehler kernel
with \(\mu_n=\operatorname{Gamma}(1+n/2,d)\) and the
normalized angular coefficient \(a_m\). For any fields
\(u,v\) with \(|u|,|v|\le1\), the degree-\(n\) pairing is
\[
 d r^n\!\!\sum_{\substack{|m|\le n\m\equiv n\ (2)}}
 \frac{\Gamma(1+n/2)^2}{((n-m)/2)!((n+m)/2)!}
              \mathbb E_{\mu_n}a_m(u)\,
                \overline{\mathbb E_{\mu_n}a_m(v)} .
\]
Every coefficient ratio is at most one by log-convexity
of \(\Gamma\), so Parseval, Jensen and Cauchy--Schwarz give
an absolute omitted tail at most \((1+r)r^{N+1}\) for the
cross pairing. Self tails are nonnegative, so they can be
omitted in the auxiliary gain lower. The proof uses
\(N=210\), giving a tail below \(4.391\cdot10^{-8}\).
All radial integrals are exact half-integer Gamma survival
recurrences with directed values at rational survival
boundaries, and angular moments are directed sines and
cosines. The verifier never searches the rectangles or
fits any phase.


## Whole-band replay of the two fixed witnesses

Let \(G(r)\) be the gain in (XS1) for one fixed reconstruction
and its fixed \(E,F\), and \(\gamma_r=\arcsin(r)/\pi\).
Throughout \([.892,.920]\), the Hermite multipliers satisfy
\[
  \sup_n nr^{n-1}\le\frac{1}{1-r}\le12.5,\qquad
  \sup_n n(n-1)r^{n-2}
      \le \frac{4r^{-2}}{e^2(-\log r)^2}<110 .
\]
The first follows from the binomial mass at exactly one
defect. For the second maximize \(x^2e^{-(-\log r)x}\)
over \(x\ge0\), and use \(-\log r\ge1-r\).
Also \(\gamma_r\le1/2,\ \gamma_r'<1,\ \gamma_r''<5\).
As \(\|1_E\pm1_F\|_2^2=2m\) and
\(\|f_i-f_j\|_2^2=2/3\), Cauchy--Schwarz gives
\[
       G''(r)
         \le 110\sqrt{4m/3}+(220+50+10)m .
\]
In particular \(G''<6\) for the root witness and \(G''<10\)
for the corridor witness. The same positive polar
calculation verifies endpoint lower bounds \(5\cdot10^{-6}\)
on 14 equal subintervals for the first witness and
\(6.6\cdot10^{-5}\) on seven equal subintervals for the second.
For a function with \(G''\le C\) a subinterval chord minus
\(C h^2/8\) is a uniform lower bound, where \(h\) is the
subinterval length. The resulting full-band gains are
greater than \(2\cdot10^{-6}\) and \(4.6\cdot10^{-5}\),
respectively. These whole-band exclusions apply to the two exact reconstructions.

[Directed checker](check_three_cell_local_auxiliary_swap.py)
· [Root input](three_cell_local_auxiliary_swap_root.json)
· [Corridor input](three_cell_local_auxiliary_swap_corridor.json).
