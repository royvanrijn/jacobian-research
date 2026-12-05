# Pair displacement and balanced cuts in the dilation test

Let \(f=1_A\) be an ordinary balanced planar three-cell maximizer at
\(r\in[.90,.91]\). Let \(G\) be rotation by \(120^\circ\) with the
matching cyclic label permutation, \(P=(I+G+G^2)/3\), and write
\(F=Pf,\ H=f-F,\ b=\|T_{\sqrt r}H\|_2,\ B=b^2\).
Use \(Y=\sum_{n\ge1}n^2r^n W_n(H)\) for the weighted second degree
moment, with the Hermite weights summed over labels. The following
conditions each put the actual maximizer in the strict simplex basin.

| Sufficient condition on the same assignment | Maximum \(b\) |
| --- | ---: |
| Actual balanced maximizer | \(3.4\cdot10^{-7}\) |
| In addition, \(Y\le16B\) | \(2\cdot10^{-6}\) |
| In addition to \(Y\le16B\), a simplex contact with lower Laplace reserve \(\int e^{-.059w}g\,d\pi_r\ge.66B\) | \(3.17\cdot10^{-6}\) |

The last reserve is the one in (BA5) and (FLC4), and \(w=|X|^2+|Y'|^2\)
for correlated endpoints \(X,Y'\). The proof retains the pair
displacement in the cyclic volume test, and uses complementary
balanced cuts to control the unsmoothed noncyclic mass. The thresholds
apply on the entire indicated band with their stated candidate
conditions. The unrestricted correlation coverage is unchanged.
[Cyclic decomposition of DC6](THREE_CELL_CYCLIC_DILATION_ENTRY.md) ·
[Exact balance at a lower anchor](THREE_CELL_BALANCED_ANGULAR_ANCHOR.md) ·
[Lower-anchor reserve](THREE_CELL_FINITE_LOWER_ANCHOR_DILATION_CAP.md)

## A balanced split controls distance between maximizing assignments

For this step let \(r\in(0,1)\). Compare a balanced planar maximizer
\(f\) with any ordinary balanced competitor \(k\). Put \(D=k-f\),
\(m=\gamma_2(f\ne k)\), \(\epsilon=S_r(f)-S_r(k)\), and let \(m_{ij}\)
be the mass of the transfer from label \(i\) to label \(j\). There is
a quantitative comparison
\[
 \epsilon+\|T_{\sqrt r}D\|_2^2
       \ \ge\ \frac{\pi r}{9}\sum_{i\ne j}m_{ij}^3
       \ \ge\ \frac{\pi r}{324}\,m^3 .                           \tag{PD1}
\]
To prove it, split each of the six transfer sets into two equal
Gaussian masses. Form \(D_+\) and \(D_-\) by independently choosing
which half of each transfer contributes to \(D_+\), and assigning
the complementary halves to \(D_-\).
The resulting patches \(f+D_\pm\) are ordinary and balanced.
Indeed \(\int D_\pm d\gamma_2=\tfrac12\int Dd\gamma_2=0\).
Maximality and quadratic expansion give
\[
 \|T_{\sqrt r}D_+\|_2^2+\|T_{\sqrt r}D_-\|_2^2
    \le -2\langle D,T_r f\rangle
    =\epsilon+\|T_{\sqrt r}D\|_2^2 .
\]
Thus \(\|T_{\sqrt r}(D_+-D_-)\|_2^2\) is at most twice the last
quantity.

Choose the splitting direction on each positive-mass transfer
\(E_{ij}\) as follows. Its conditional coordinate medians are
\(a_1,a_2\). The planar Gaussian density bound \(1/(2\pi)\), together
with the area \(2t^2\) of an \(\ell^1\) ball of radius \(t\), gives
\[
 \int_{E_{ij}}\bigl(|x_1-a_1|+|x_2-a_2|\bigr)d\gamma_2(x)
 \ \ge\ \int_0^{\sqrt{\pi m_{ij}}}(m_{ij}-t^2/\pi)\,dt
 \ =\ \frac{2\sqrt\pi}{3}m_{ij}^{3/2}.
\]
Split at the median of a coordinate that contributes at least half
this sum. The two half-set first moments differ by at least
\(\sqrt\pi\,m_{ij}^{3/2}/3\) in that coordinate. The squared length
of the label vector \(e_j-e_i\) is two. Hence averaging the squared
first Hermite projection of \(D_+-D_-\) over the independent choices
of half signs gives a lower bound of
\((2\pi/9)\sum_{i\ne j}m_{ij}^3\). All cross terms vanish. At least
one choice of signs reaches this bound. Its smoothed energy is at
least \(r\) times that projection energy. The last inequality of
(PD1) follows from the convexity of \(m_{ij}^3\) over six entries.

Now take \(k=Gf\), so \(\epsilon=0\). The order-three orthogonal
action gives
\(\|Gf-f\|_2^2=3\|H\|_2^2=2m\) and
\(\|T_{\sqrt r}(Gf-f)\|_2^2=3B\). Thus (PD1) implies
\[
                      \|H\|_2^2\le
                        \left(\frac{288 B}{\pi r}\right)^{1/3}.
                                                               \tag{PD2}
\]
This uses global maximality of \(f\) through finite balanced
recolorings, with no regularity or interface assumption. In
particular, under any upper bound \(M\ge\|H\|_2^2\) with
\(0<B\le M e^{-2}\), the concave majorant argument of (CDE6) gives
\[
             \mathscr D_r(H)\le
      (2+r+r^{-1})\,B\,\frac{\log^2(M/B)}{\log^2 r}.             \tag{PD3}
\]
We apply it with \(M=(288 B/(\pi r))^{1/3}\). This is an upper
bound on the sum of all unsmoothed spectral masses. A missing
mass \(M-\|H\|_2^2\) can be assigned at zero in the Jensen argument.

## The positive angular measure retains pair displacement

Return to \(r\in[.90,.91]\) and the notations of (CDE1)–(CDE4).
In particular \(R=|X|,\ S=|Y'|,\ c=\cos\angle(X,Y')\),
\(d=1-r^2,\ \alpha=rRS/d\), and \(\Delta_{R,S}(c)\) is the
nonnegative cumulative difference of the two circular agreement
measures. The positive measure used in angular integration by
parts is
\[
  d\mu=d\pi_r(R,S)\,\frac{\alpha e^{\alpha c}}{I_0(\alpha)}
                             \Delta_{R,S}(c)\,dc .
\]
Its marginal in \((R,S)\) is \(g\,d\pi_r\), and
\(\mu(1)\le B\) by maximality over the simplex. Regard it as a
measure on the Gaussian endpoint pair by giving it the displayed
density relative to the \((R,S,c)\) law and leaving all other
conditional directions unchanged. The actual pair law has angular
density \(e^{\alpha c}/(\pi I_0(\alpha)\sqrt{1-c^2})\).
Since \(\Delta(c)\le\mu_T([c,1])\le\arccos(c)/\pi\),
\[
 \frac{d\mu}{d\mathbb P_r}
 \ \le\ \alpha\sin\theta\,\theta
 \ \le\ 2\alpha(1-\cos\theta)
 \ \le\ \frac r d |X-Y'|^2,\qquad \theta=\arccos c .              \tag{PD4}
\]
The middle inequality is \(u\le \tan u\) for \(u=\theta/2\).

Let \(Z=(X+Y')/\sqrt{2(1+r)}\) and \(V=(X-Y')/\sqrt{2(1-r)}\)
be the independent standard Gaussian midpoint and displacement.
Write \(x=|Z|^2/2,\ y=|V|^2/2,\ \xi=x+y\).
Then \(w=|X|^2+|Y'|^2=2(1+r)x+2(1-r)y\).
The right side of (PD4) is \(4ry/(1+r)\le2y\).
Under the Gaussian pair law, \(x,y\) are independent mean-one
exponentials. Given \(\xi\), \(y\) is uniform on \([0,\xi]\).
Therefore for a nonnegative test \(Q\),
\[
 \int Q(\xi)\,d\mu\ \le\
                 \int_0^\infty Q(\xi)\,\xi^2 e^{-\xi}\,d\xi .
                                                               \tag{PD5}
\]

Let \(A_r\) be the derivative ratio in (CDE3). Substituting
\(|X-Y'|^2=2(1-r)|V|^2\) gives the exact formula
\[
 A_r=-3+\ell_+|Z|^2+\ell_-|V|^2
             +\frac r4(|Z|^4-|V|^4)-\frac{r^2}{d}(Z\cdot V)^2,
 \quad
 \ell_\pm=\frac{1+5r^2\mp5r}{2(1\mp r)} .
\]
Indeed the quartic numerator in (CDE3), after writing
\(u=|X-Y'|^2\), is
\(\big(r(1-r)^2w(w-u)-r^2u^2-r^2(R^2-S^2)^2\big)/4\).
The midpoint and displacement substitution gives the displayed
formula. Also \(\ell_\pm\ge5/2\) since \(5r^2\ge4\).
Use \((Z\cdot V)^2\le4xy\) for the upper estimate
\[
 \begin{split}
 -A_r&\le3-5\xi+r(y^2-x^2)+4r^2xy/d
       \le 3-5\xi+\mathcal K_r\xi^2,\\
 \mathcal K_r&=r^2/d+d/4,\\
 r(y^2-x^2)+4r^2xy/d
        &=\left(\frac1d-\frac12\right)w\xi-\frac{w^2}{4d}.
 \end{split}                                                    \tag{PD6}
\]
The first quartic bound maximizes
\(r(2p-1)+4r^2 p(1-p)/d\) at \(p=1/2+d/(4r)\), with \(p=y/\xi\).
The last identity retains both radial variables exactly before
maximization. Finally, \(\mathscr D_r(F)=-\int A_r\,d\mu\), by
(CDE3) and \(\mathscr D_r(T)=0\).

## The directed entry bounds

Choose \(\mathcal K=\mathcal K_{.91}\), which bounds \(\mathcal K_r\)
on the band by differentiation. For a cutoff \(L\) with
\(\mathcal K L\ge5\), the maximum of \(3-5\xi+\mathcal K\xi^2\)
on \([0,L]\) is its value at \(L\). Above \(L\) its increment is
at most \(\mathcal K(\xi^2-L^2)\).
Using (PD5) gives
\[
 \mathscr D_r(F)\ \le\
  (3-5L+\mathcal K L^2)B
    +\mathcal K e^{-L}(2L^3+10L^2+24L+24).                       \tag{PD7}
\]
For \(b\le3.4\cdot10^{-7}\) take \(L=41\) and combine with (PD3).
The upper bound increases with \(B\) up to this cutoff, since
\(B\log^2(K B^{-2/3})\) has positive derivative when
\(\log(K B^{-2/3})>4/3\). In the directed replay one uses
\(K=(288/(\pi\cdot.90))^{1/3}\), the smaller \(|\log(.91)|\),
and the larger \(2+.90+1/.90\).
For \(Y\le16B\) use the measured spectral bound
\((2+r+r^{-1})Y\) directly and take \(L=36\). The resulting
total is below \(2.5\cdot10^{-8}\) at \(b=2\cdot10^{-6}\).

For the last line of the table, \(\mu(1)=B\) at the contact and
\(\int e^{-.059w}d\mu\ge.66B\) by hypothesis. Set
\(L=37,\ \eta=6820\). For \(\xi\le L\), the last expression in
(PD6) is bounded by
\[
  (Lw-w^2/4)/(1-.91^2)-Lw/2\ \le\
                         \eta(1-e^{-.059w}).
\]
Here \(0\le w\le2(1+.91)L<4L\), which permits the use of
the largest rate in the denominator. The checker verifies the
second inequality by concavity of \(1-e^{-.059w}\) on \([0,1]\)
and directed interval subdivision on \([1,142]\).
For \(\xi>L\) one may add \(\mathcal K\xi^2\) to the same upper
bound, since \(1-e^{-.059w}\ge0\).
Thus (PD5) gives
\[
 \mathscr D_r(F)\ \le\
    (3+.34\eta)B+
    \mathcal K e^{-L}(L^4+4L^3+12L^2+24L+24).
\]
Adding \((2+r+r^{-1})Y\) at \(Y\le16B\) and \(b\le3.17\cdot10^{-6}\)
again gives a strict upper bound of \(2.5\cdot10^{-8}\).
All three cases therefore enter (DC7). At \(b=0\) the cyclic
angular loss has zero total mass, and the original cyclic entry
applies.

    .venv/bin/python -B research/plurality-stability/check_three_cell_dilation_pair_displacement.py

[Directed numerical checks](check_three_cell_dilation_pair_displacement.py)

At a rightmost contact an [upper-anchor comparison](THREE_CELL_UPPER_ANCHOR_DILATION.md)
retains both dilation terms in this same positive angular measure
and gives a larger entry threshold without measured spectral data.
