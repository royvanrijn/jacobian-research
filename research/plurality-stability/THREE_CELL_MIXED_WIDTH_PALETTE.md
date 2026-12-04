# Mixed equal-width and half-binary circular profiles

Let \(r\in[.8985,.9028]\) and let \(A\) be a balanced planar
partition. At each physical radius \(R\), suppose its three
circular masses are either \(p_*=(1/3,1/3,1/3)\) or a
permutation of \((0,1/2,1/2)\). Write \(B\) for the radial
set on which the latter case occurs. If \(B\) has positive
radial measure, the simplex strictly improves stability in
each of the following three cases.

- \(B\subset[0,69/50]\).
- \(B\subset[3/2,\infty)\).
- \(B\subset[0,21/50]\cup[27/10,\infty)\).

The selected missing labels and the angular assignments are
arbitrary. Only ordinary global balance is required, including
in the third case. The bound also applies to the independently
aligned arc envelope.

## Reduction to one radial quadratic form

Write \(d\nu(R)=R e^{-R^2/2}\,dR\) for the radial probability
measure, \(W_r\) for the joint radial density relative to
\(\nu\otimes\nu\), and \(\Phi_\kappa(p,q)\) for the pairing of arcs with a common midpoint under the normalized
angular kernel \(e^{\kappa\cos\theta}/I_0(\kappa)\), where
\(\kappa=rRS/(1-r^2)\).
Set
\[
  C_\kappa=\Phi_\kappa(1/2,1/2),\quad
  D_\kappa=3\Phi_\kappa(1/3,1/3)-\tfrac43 C_\kappa,\quad
  L_\kappa=3\Phi_\kappa(1/3,1/3)-2\Phi_\kappa(1/3,1/2).
\]
On \(B\) put \(h_i=1_{\{J=i\}}-1/3\), where \(J\) is the
missing label. Put \(h_i=0\) off \(B\). Since the widths
are \(p_*-h/2\), balance gives \(\int h_i\,d\nu=0\) for
each \(i\), and \(\sum_i h_i^2=(2/3)1_B\).

The arc envelope on \(B\times B\) contributes \(2C_\kappa\)
when the missing labels agree and \(C_\kappa\) otherwise.
Its difference from the simplex pairing there is
\(C_\kappa h(R)\cdot h(S)-D_\kappa\). The difference on each
ordered mixed block is \(-L_\kappa\). Angular convolution is
positive semidefinite. Apply Cauchy–Schwarz in its quadratic
form to the two centered-at-zero arcs with indicators
\(\sqrt3\,1_{\rm arc(1/3)}\) and
\((2/\sqrt3)1_{\rm arc(1/2)}\). This gives \(2L_\kappa\ge D_\kappa\).
Also \(D_\kappa\ge0\), since \(\Phi_\kappa(p,p)/p^2\) is
nonincreasing for \(0<p\le1/2\). The latter ratio is
\(\int_{-1}^1(1-|u|)k_\kappa(2\pi p u)\,du\), with
\(k_\kappa\) decreasing on \([0,\pi]\).

With \(K_C=W_r C_\kappa\) and
\(D_r(R)=\int W_r(R,S)D_\kappa\,d\nu(S)\), we obtain
\[
 S_r(A)-S_r(T)
 \le \sum_i\langle h_i,K_C h_i\rangle
             -\tfrac32\int D_r\sum_i h_i^2\,d\nu.              \tag{MW1}
\]
The following estimates use the same \(h_i\) for both terms.

## Inner support

Put \(d=1-r^2,\ g(R)=e^{-r^2R^2/(2d)}\). The unnormalized
angular half-arc self-pairing is
\[
 F_C(\kappa)=\int_0^1(1-t)e^{\kappa\cos\pi t}\,dt/2 .
\]
Thus \(K_C(R,S)=g(R)g(S)F_C(\kappa)/d\). In the same
unnormalized convention the quantity \(D_\kappa I_0(\kappa)\)
is the integral of the exponential against
\[
 j(t)=
 \begin{cases}
  1/3-5t/6,&0\le t\le2/3,\\
  -2/3+2t/3,&2/3\le t\le1.
 \end{cases}
\]
It has zero integral. Folding \(t\) and \(1-t\) to \(0\le t\le1/2\)
gives an even coefficient density \(j(t)+j(1-t)\).
This is \(1/3-3t/2\) through \(t=1/3\), and \(-1/6\) afterward.
It has mean zero and one sign change. Every positive even
moment against the decreasing cosine power is nonnegative.
The odd coefficient density \(j(t)-j(1-t)\) is
\(1/3-t/6\) through \(1/3\) and \(5/6-5t/3\) afterward,
so every odd moment is nonnegative. Integration of the
linear term gives \(11/(12\pi^2)\). Consequently
\[
 D_r(R)\ge
 \frac{11r}{12\pi^2\sqrt d}\sqrt{\frac\pi2}\,
                      R e^{-r^2R^2/(2d)} .                   \tag{MW2}
\]
Here the radial integral of \(S^2 e^{-S^2/(2d)}\)
is \(d^{3/2}\sqrt{\pi/2}\).

The low-order estimates here also supply the inner block of
the split support comparison. For a zero-mean radial field the constant term \(F_C(0)=1/4\)
gives the quadratic form of \((g-1)\otimes(g-1)/(4d)\).
Use \(1-g(R)\le r^2R^2/(2d)\). The remaining kernel is
nonnegative, with
\[
 0\le F_C(\kappa)-\tfrac14
       \le \kappa/\pi^2+\kappa^2e^\kappa/8.                  \tag{MW3}
\]
The upper bound follows from the first coefficient and the
exponential Taylor remainder. Each even power coefficient is
nonnegative. The odd coefficients are nonnegative by folding
the decreasing overlap weight. In particular the remaining
radial kernel is positive semidefinite, by expanding in
nonnegative multiples of \((R^mg(R))(S^mg(S))\).

If \(b=2/5\) and \(D_r(R)\ge cR\) on \([0,b]\), the two
Cauchy–Schwarz bounds needed for (MW3) are
\[
 \int_0^b R^2/D_r\,d\nu\le b^3/(3c),\qquad
 \int_0^b R^4/D_r\,d\nu\le b^5/(5c).
\]
The replay uses (MW2) to lower bound \(c\). This gives
\((2/3)\langle h,K_C h\rangle/\int D_r h^2\,d\nu<.57\)
for nonzero centered fields supported on the inner interval.
The bound uses its componentwise form after summing labels.

## Extended centered inner support

A finite trace estimate with the exact Mehler kernel pushes the
inner radius to \(69/50\). Let \(\beta_m\) be the \(m\)-th
cosine-power moment of \((1-t)/2\) and \(\gamma_m\) that of
\(j(t)\) on \([0,1]\). Both sequences are nonnegative, with
\(\beta_0=1/4,\ \gamma_0=0\). For any fixed nonnegative
degree \(m\), expand \(\cos^m(\pi t)\) into
\(2^{-m}\binom{m}{j}\cos((m-2j)\pi t)\).
The cosine moments of the two weights are exact: for positive
\(n\), the half-arc weight has moment \(1/(\pi^2 n^2)\)
when \(n\) is odd and zero otherwise. The difference weight
has moment \(3(1-\cos(2n\pi/3))/(2\pi^2 n^2)\) minus four
thirds of the half-arc moment. The constants at \(n=0\)
are the means already given.

The row in (MW1) has the positive expansion
\[
  D_r(R)=g(R)\sum_{m\ge1}
       \frac{\gamma_m}{m!}
       \left(rR\sqrt{\tfrac2d}\right)^m\Gamma(1+m/2).
 \tag{MW4}
\]
Use the first 40 terms for a lower bound. On a closed rate
slab \([l,u]\), bound \(g\) below at \(u\) and the root
\(\sqrt{2/d}\) and \(r\) below at \(l\).
In the pair kernel the degree \(m\) term is the rank-one
form with feature \(g(R)R^m\) and coefficient
\(\beta_m(r/d)^m/(d m!)\).
For \(m\le28\), subtract a fixed dyadic constant \(c_m\)
from the feature, which preserves its pairing with every
centered field. Weighted Cauchy–Schwarz bounds the form by
\[
 \frac{\beta_m(r/d)^m}{d\,m!}\!
 \left(\int_0^{69/50}\frac{|g(R)R^m-c_m|^2}{D_r(R)}\,d\nu(R)\right)
                                      \int D_r h^2\,d\nu .
\]
This sums bounds on the centered rank-one forms. The dyadic
constants are fixed across all slabs. To enclose each integral,
divide the radial interval into 1800 equal cells. Factor \(R\)
out of (MW4) to cancel the same factor in \(d\nu(R)\).
The polynomial remaining after division by \(R\) has all
nonnegative coefficients, so endpoint bounds on it and the
Gaussian factors enclose each cell. The tail keeps the
unshifted feature and uses
\(\beta_m\le1/4\), \(g(R)^2\le1\) and the geometric majorant
of the exponential series from degree 29, with argument
at most \(u(69/50)^2/(1-u^2)\). The directed sum, multiplied
by \(2/3\), is below \(.986\) on the full 86-slab cover.

## Outer support

Use the semicircle angular expansion
\[
 K_C=\tfrac14 T^{[0]}_r+
               \tfrac2{\pi^2}\sum_{\substack{m\ge1\\m\ {\rm odd}}}
                                m^{-2}T^{[m]}_r ,
\]
where \(T^{[m]}_r\) is the OU radial operator in angular
frequency \(m\). On centered radial fields the \(m=0\) norm
is at most \(r^2\), and each \(m\ge3\) operator has norm \(r^m\).
In \(m=1\), retain the normalized radial factors
\(e_1(R)=\sqrt t\) and \(e_3(R)=\sqrt{t/2}(2-t)\),
\(t=R^2/2\), of the Hermite levels 1 and 3. Use \(r^5 I\)
for the remaining levels. The centered Gram of the two
factors has diagonal \(1-\pi/4,\ 1-\pi/32\) and mixed entry
\(-\pi/(8\sqrt2)\). Thus the first-angular norm is at most
\(r^5\) plus the largest eigenvalue of this two-by-two Gram
weighted by \(r-r^5\) and \(r^3-r^5\). The resulting upper
bound at the upper rate endpoint bounds all the rates,
by monotonicity of the compressed OU quadratic forms.

The angular density satisfies \(j(t)\ge1/3-5t/6\). Therefore
\(D_\kappa\) is at least \(1/3-5\mathbb E_\kappa[t]/6\)
as well as zero. The angular expectation decreases with
\(\kappa\), since its derivative is the covariance of \(t\)
and the decreasing cosine. For \(R\) at least the declared
outer radius \(a\), bound the conditional second radius
below by the positive part of its axial projection
\(rR+\sqrt{d}Z\), where \(Z\) is standard normal. On each
Gaussian quantile-free bin \([z,z+1/8]\) use its lower endpoint
and the directed correlation bounds to lower bound
\(\kappa\). Upper and lower rectangles for the angular mean
then give a directed lower bound on \(D_r\) uniformly for
\(R\ge a\). The replay uses \(a=3/2\) and checks that this
lower row exceeds \((2/3)\) times the centered \(K_C\) norm
by more than \(6\cdot10^{-4}\).

## Split support with global balance

Let \(I=[0,21/50]\), \(O=[27/10,\infty)\), and let \(h\) be centered
on their union. The leading rank-one form is still
\((g-1)\otimes(g-1)/(4d)\), because only the total mean needs
to vanish. For its outer component use
\[
 \tfrac1{4d}\int_O (g-1)^2/D_r\,d\nu
              \le \frac{e^{-a^2/2}}{4d\,\inf_O D_r},\qquad a=27/10.
\]
For the remaining kernel's outer block use the full \(K_C\)
in Loewner order. On functions supported in \(O\), the
\(m=0\) norm is at most \(r^2+(1-r^2)e^{-a^2/2}\).
The \(m=1\) norm is at most
\(r^3+(r-r^3)(1+a^2/2)e^{-a^2/2}\). These follow by retaining
their first eigenfunctions and bounding the tails of their
squared norms. No mean condition is used on either component.

On the mixed block the remaining kernel is bounded by
\[
 0\le K_C-\tfrac1{4d}g\otimes g
 \le (2d)^{-1}
       \exp\!\left[\frac{-r^2(R^2+S^2)+2rRS}{2d}\right].
\]
The replay maximizes this bound using \(R\le21/50\) and \(S\ge27/10\):
discard \(r^2R^2\) and use that
\(l^2S^2-2u(21/50)S\) increases on this range, for the two
rate endpoints \(l,u\). Bound the mixed operator by this
kernel maximum times
\(\sqrt{(\int_I D_r^{-1}d\nu)(\int_O D_r^{-1}d\nu)}\).
Together with the mixed rank-one bound, the two diagonal
bounds give a two-by-two matrix in the two weighted norms.
The checker verifies its top eigenvalue after multiplication
by \(2/3\) is below \(.98\). This proves strictness in (MW1)
even when the two components have compensating label masses.

    .venv/bin/python -B research/plurality-stability/check_three_cell_mixed_width_palette.py

[Semicircle covariance comparison](THREE_CELL_JOINT_RADIAL_HEAD_COMPARISON.md)
· [Fixed palettes and variable half-binary widths](THREE_CELL_HALF_BINARY_RADIAL_COMPARISON.md)
