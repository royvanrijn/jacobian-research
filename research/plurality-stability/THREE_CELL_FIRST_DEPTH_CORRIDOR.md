# Same-label corridor contraction and a first-depth-crossing test

Write \(F_{ij}=T_i\cap A_j\) for the ordered transfer sets relative
to an aligned reference tripod \(T\). The normal \(t\) points into
\(T_i\) and \(z\) points along the reference \(ij\) ray. We study
the branch left by (STP1): a balanced actual score winner at
\(r\in[9/10,91/100]\), with \(D=\gamma_2(A\ne T)\le3/200000\),
that could tie or exceed the simplex. Such a partition must have
positive transfer mass with \(t>1/200\) in \(B_{19}\setminus B_2\).
The forcing tests also cover the enlarged depth and correlation bands
listed below.
[STP1](THREE_CELL_SHALLOW_TRANSFER_RIGIDITY.md)
· [BW1–BW2](THREE_CELL_BALANCED_WINNER_DEPTH.md)

## FD1. Same-label transfer in a tail corridor must be sourced

Fix \(s>0\) and \(H>0\). Retain the actual transfer set
\[
  F=F_{ij}\cap\{z\ge s,\ 0<t\le H\},\qquad
  q(z)=\int 1_F(z,t)\,d\gamma_1(t).
\]
No graph or connectedness hypothesis is imposed. Let
\[
 E_{ij}=2\,1_{F_{ij}\setminus F}+1_{F_{ik}}+1_{F_{kj}}
                -2\,1_{F_{ji}}-1_{F_{jk}}-1_{F_{ki}},
\]
where \(k\) is the third label. Define \(P(z)\) to be the nonnegative
part of the essential supremum of
\(\beta_i-\beta_j+T_rE_{ij}(z,t)\) over the actual transferred fiber
\(F(z)\), and let \(P=0\) on empty fibers. The inequality resulting
from retaining the same-label source is
\[
 (1-\lambda)\frac{k_r}{\phi(0)}\|q\|_{L^2(\gamma_1)}^2
       \le \int q(z)P(z)\,d\gamma_1(z),\qquad
 k_r=\Phi(rs/\sigma)\frac{2\Phi(rH/\sigma)-1}{H},\quad
 \sigma=\sqrt{1-r^2}.
\]
Uniform directed bounds on the contraction factor are as follows.

| Tangential start \(s\) | Width \(H\) | Upper bound on \(\lambda\) |
|---:|---:|---:|
| \(2\) | \(21/10000\) | \(0.942\) |
| \(12/5\) | \(3/20\) | \(0.917\) |
| \(3\) | \(7/20\) | \(0.951\) |
| \(7/2\) | \(7/20\) | \(0.866\) |
| \(2\) | \(1/200\) | \(0.942\) |

For a wider rate band, the same test on ten adjoining slabs of width
\(1/200\) gives the following uniform bounds on \([9/10,19/20]\).

| Tangential start \(s\) | Width \(H\) | Upper bound on \(\lambda\) |
|---:|---:|---:|
| \(2\) | \(21/10000\) | \(0.979\) |
| \(14/5\) | \(3/20\) | \(0.962\) |
| \(3\) | \(21/10000\) | \(0.902\) |
| \(5\) | \(7/20\) | \(0.930\) |

In particular a tail corridor cannot sustain its transfers using
only its own positive Mehler contributions when its price difference
is nonpositive. If more transfers in the same direction exist outside
the retained corridor, their contribution is explicitly preserved
in \(P\). The source is signed throughout and includes subtracting
the opposing transfers. A price, an excluded same-direction source,
or an appropriate spectator transfer must supply a positive source
over some actual transferred fibers.

To prove this, the reflection formula gives \(U_{ij}(z,t)\ge k_r t\)
for \(z\ge s\), \(t\le H\), using concavity of
\(\Phi(rt/\sigma)-1/2\). The adjusted actual winner rule on \(F\) gives
\[
 k_r t\le P(z)+2\,T_r1_F(z,t)
       \le P(z)+\frac{2 e^{H^2/2}}{\sigma}(T_r^1 q)(z).
\]
The last step bounds the one-dimensional normal Mehler density
relative to \(\gamma_1\) by \(\sigma^{-1}e^{t^2/2}\) and keeps the
tangential OU operator exact. On each fiber the available range of
\(t\) starts at zero and the density is bounded by \(\phi(0)\).
Consequently
\[
 \frac{k_r}{\phi(0)}q
 \le P+\frac{2e^{H^2/2}}{\sigma}\,
          1_{[s,\infty)}T_r^1 1_{[s,\infty)}q.
\]
Multiply by \(q\) and integrate. The claimed \(\lambda\) can be taken
as \(2\phi(0)e^{H^2/2}\|1_{[s,\infty)}T_r^1 1_{[s,\infty)}\|/
(\sigma k_r)\). In particular \(\|q\|\le\phi(0)\|P\|/(k_r(1-\lambda))\).

For the OU compression norm, conjugate from \(L^2(\gamma_1)\)
to \(L^2(dz)\) by multiplication by \(\sqrt{\phi(z)}\). Its
symmetric kernel is
\[
 \frac1{\sqrt{2\pi}\sigma}
 \exp\left[-\frac{1+r^2}{4(1-r^2)}(z^2+u^2)+
                      \frac{rzu}{1-r^2}\right].
\]
The integral over \(u\ge s\) is
\[
 \sqrt{\frac{2}{1+r^2}}\,
 \exp\left[-\frac{(1-r^2)z^2}{4(1+r^2)}\right]
 \Phi\!\left(\frac{2rz/(1+r^2)-s}
                    {\sqrt{2(1-r^2)/(1+r^2)}}\right).
\]
Bound the prefactor at \(a=9/10\), the decay at \(b=91/100\),
and the last argument by \((z-s)\sqrt{(1+b^2)/(2(1-b^2))}\).
This argument is nonnegative and is obtained by first increasing the
numerator using \(2r/(1+r^2)\le1\). Schur's test bounds the
operator norm by the largest row. The checker uses monotone
endpoint bounds on the exponential and \(\Phi\) separately in
2048 panels in \(z-s\in[0,4]\), and the bare exponential beyond.
The remaining coefficient is bounded above by
\[
 \frac{e^{H^2/2}}{
 a\Phi(as/\sqrt{1-a^2})\,[1-b^2H^2/(6(1-b^2))]} .
\]
This follows using
\(\int_0^1e^{-w^2v^2/2}dv\ge1-w^2/6\) in the exact identity
\(2\Phi(w)-1=2\phi(0)w\int_0^1e^{-w^2v^2/2}dv\).

## FD2. A balanced crossing can pass a pointwise winner test

The first-depth test cannot use just preceding thin support,
the balance and centroid gauge, and the winner inequalities at
the crossing itself. At \(r=9/10\), the following ordinary partition
has exact balance and centroid alignment, agrees with the reference
apart from transfers of depth \(\le h\) before radius \(8\),
and satisfies both score winner inequalities at a transferred point
of depth \(43h/42>h\) just outside radius \(8\). The construction
works for both \(h=21/10000\) and \(h=1/200\).
The positive contribution from its preceding same-label transfer
suffices at the crossing. It fails other necessary winner equations.

For each of three cyclic directions \(i\to j\) transfer
\[
 [25/4,8]\times(0,h),\qquad
 [8,801/100]\times(0,h_+),\qquad
 h_+=22h/21.
\]
Use the pair coordinates \((z,t)\) above. On the same ray transfer
the rectangle \(z\in[1/2,1],\ -\kappa<t<0\) in the reverse direction.
The six strips on different rays are disjoint, and the partition
is cyclically equivariant, hence all labels have measure \(1/3\).
Choose \(\kappa>0\) by
\[
 [\Phi(\kappa)-1/2][\phi(1/2)-\phi(1)]
   =[\Phi(h)-1/2][\phi(25/4)-\phi(8)]
    +[\Phi(h_+)-1/2][\phi(8)-\phi(801/100)].
\]
The right-hand side is positive, and the checker places
\(\kappa<10^{-9}\). This exactly cancels the projected rotational
first moment, since a normal transfer across a ray pairs with
\(z\) in the rotation coordinate. Cyclic equivariance allows
only the identity and quarter-turn components in the aligned
centroid plane. The identity coefficient stays positive by the
small label distance, so this is the centroid-matrix gauge.
It also satisfies the BW2 depth cap on \(B_2\), as the checker
gives \(\kappa<75D\). The resulting total label distance is
approximately \(5.012\cdot10^{-12}\) for \(h=21/10000\)
and \(1.193\cdot10^{-11}\) for \(h=1/200\).

Use zero prices. At \(x=(8001/1000,43h/42)\) the predecessor
rectangle alone supplies pair contrast
\[
 2\left[\Phi((8-rz)/\sigma)-\Phi((25/4-rz)/\sigma)\right]
   \left[\Phi((h-rt)/\sigma)-\Phi(-rt/\sigma)\right].
\]
Every adverse source lies in the halfspace of tangential
coordinate \(z'\le1\) in these same pair coordinates:
the other rays have negative tangential projection, and the
reverse rectangle on this ray ends at 1. Its total adverse
contribution is at most \(2\overline\Phi((rz-1)/\sigma)\).
The reference pair gap is at most \(2\Phi(rt/\sigma)-1\).
The resulting winning gap against \(i\) is greater than \(10^{-4}\).
The third phase, including its modified part, lies in the opposing
tangential halfspace \(z'\le0\), so its score is below \(1/10\).
Thus the assigned label \(j\) also beats the third label.
This verification uses no favorable contribution from the
post-crossing strip.

At \(y=(6251/1000,19h/21)\) in the same preceding rectangle,
the assigned label loses against \(i\) by more than \(1/500\).
For its own positive source use the product upper bound given by
\(z'\ge25/4,\ 0<t'\le h_+\), and charge all positive sources
from other rays by \(2\overline\Phi((rz-1)/\sigma)\).
The reflection formula lower bounds the opposing reference gap
by \(\Phi(rz/\sigma)(2\Phi(rt/\sigma)-1)\).
Therefore the example is a precise obstruction to the
single-crossing screen and not a stationary partition.
The whole-corridor test (FD1) incorporates a class of the
missing source equations.

## FD3. Explicit spectator-source bounds with radial masks

The two positive spectator terms in the \(i\to j\) score
comparison come from \(F_{ik}\) and \(F_{kj}\). Their combined
mass is at most \(2D/3\). Indeed the nonnegative balanced transfer
flows on the three labels decompose into directed cycles. A
cycle of length two uses at most one of these two successive
arrows, and a cycle of length three uses at most two.

In the \(ij\) reference coordinates \((z,t)\), the whole cell
\(T_k\) has \(z\le0\). For \(F_{ik}\) the source coordinate along
its own pair ray is \(u\ge-v/\sqrt3\), with source depth \(v\ge0\).
The \(ij\) tangential coordinate is \(-u/2+\sqrt3\,v/2\le
2v/\sqrt3\). Thus a source depth cap \(H_\alpha\) on a radial
ring \(R_\alpha^-\le|y|\le R_\alpha^+\) puts both positive
spectator sources in \(z_y\le d_\alpha=2H_\alpha/\sqrt3\).
For a target \(x=(z,t)\),
\[
 \operatorname{dist}(x/r,\{y:\ |y|\in[R_\alpha^-,R_\alpha^+],
                               \ z_y\le d_\alpha\})
 \ge \max\{z/r-d_\alpha,\ R_\alpha^- -|x|/r,\
                        |x|/r-R_\alpha^+,\ 0\}=:\delta_\alpha .
\]
This gives a positive source envelope with coefficients
\[
 c_\alpha(x)=\frac{\exp(|x|^2/2)}{1-r^2}
                   \exp\left(-\frac{r^2\delta_\alpha^2}{2(1-r^2)}\right).
\]
If \(\xi_\alpha\) are the unknown spectator source masses on these
rings, use \(\sum_\alpha c_\alpha(x)\xi_\alpha\) with
\(\sum_\alpha \xi_\alpha\le2D/3\). When depth envelopes grow with
radius, each coefficient keeps its own angular cutoff and radial
separation. Other parts of the signed source \(E_{ij}\) remain as
in FD1. The source subset \(F_{kj}\) can always use \(d_\alpha=0\)
independently of depth.

For thin spectator sources with a common cap \(H_o\) the simpler
bound for \(|t|\le H\) and \(z\ge b(2H_o/\sqrt3)\) is
\[
 T_r(1_{F_{ik}\ \mathrm{thin}}+1_{F_{kj}\ \mathrm{thin}})(z,t)
 \le \frac{2D}{3(1-b^2)}
 \exp\left(\frac{z^2+H^2}{2}-
              \frac{(z-2bH_o/\sqrt3)^2}{2(1-a^2)}\right).
\]
This follows from the same Mehler square and the same combined
mass budget. It is often much smaller than the global pressure term.

## FD4. A first thick transfer forces signed outward support

Assume all transfers in \(B_R\) have depth at most \(h\) and
\(D\le3/200000\). For \(x=(z,t)\in F_{ij}\) with
\(R\le |x|\le R+1/100\), \(R\ge2\), and \(t>h\), set \(C=e_j-e_i\).
The table gives strict lower bounds on the outward source.

| Correlations | \(h\) | \(T_r(1_{B_R^c}C)(x)\) for \(h<t\le1/50\) | \(T_r(1_{B_R^c}C)(x)\) for \(t\ge1/50\) | \(2T_r1_{F_{ij}\cap B_R^c}(x)\) for \(h<t\le1/50\) |
|---|---:|---|---:|---|
| \([.90,.91]\) | \(.0021\) | \(1.8\cdot10^{-5}\) for \(R\le4.2\) | \(.028\) | \(5\cdot10^{-5}\) for \(R\le2.8\) |
| \([.90,.91]\) | \(.005\) | \(1.3\cdot10^{-5}\) for \(R\le4.95\) | \(.023\) | \(1.6\cdot10^{-4}\) for \(R\le2.95\) |
| \([.90,.95]\) | \(.0021\) | \(6\cdot10^{-6}\) for \(R\le3.61\) | \(.027\) | \(4.7\cdot10^{-5}\) for \(R\le2.6\) |

These statements use no near-tie graph. They retain the dependency
on the support already seen at previous radii. They do not prove
that this outward source violates its own winner equations.

For the shallow test put \(H=1/50\), \(z_*=\sqrt{4-H^2}\),
\(a=9/10\), and let \(b\) be the upper correlation endpoint.
The transfer cone gives \(z\ge z_*\). The positive preceding
\(F_{ij}\) contribution is at most
\[
 2\phi(0)\frac h\sigma\,
       \Phi((R-rz)/\sigma).
\]
The tangent cut uses \(z_y\le R\), and the positive normal strip
has length \(h\) and conditional density at most \(\phi(0)/\sigma\).
For the tangential factor use
\[
 (R-rz)/\sigma
 \le R\sqrt{(1-a)/(1+a)}+
             \frac{bH^2}{\sqrt{1-b^2}(2+z_*)}.
\]
Indeed \(z\ge\sqrt{R^2-H^2}\), and use
\(R-z\le H^2/(R+\sqrt{R^2-H^2})\) when the left side is positive.
The reference score gap is at least
\[
 2\phi(0)\frac{t}{\sigma}\,
     a\Phi(a z_*/\sqrt{1-a^2})
       (1-b^2H^2/(6(1-b^2))).
\]
Subtract the upper preceding same-pair contribution, the thin
spectator envelope from FD3 with \(H_o=h\), and the pressure
bound from BW2. The pressure coefficient is 16 for the first
two rows and 26 for the last.
For \(H\le t\le6/5\), the cone forces
\(z\ge\sqrt{4-(6/5)^2}\). Use the lower reference gap at \(H\),
the full normal strip estimate \(2h\phi(0)/\sqrt{1-b^2}\) for
the preceding own-pair source, and FD3 for the two positive
spectator sources. For \(t\ge6/5\) use the reflected far-depth
gap \(1/2-2\overline\Phi(at/\sqrt{1-a^2})\) and bound the whole
preceding contrast by \(12h\phi(0)/\sqrt{1-b^2}\), using the
three full strips. This gives the second directed margin.

For the last claim, any positive spectator \(F_{ik}\) point
with \(ij\) tangent \(z_y\ge7/5\) has source depth at least
\(\sqrt3(7/5)/2\). The source \(y\) lies in \(T_i\), and its depth to the
\(ik\) plane equals \(\sqrt3 z_y/2+t_y/2\).
The same far-depth gap exceeds the BW2 pressure plus the BW1
density bound on \(B_{83/20}\) for \(b=.91\) and on \(B_4\)
for \(b=.95\). No such source point lies in the applicable
ball. The remaining spectator sources lie either in the
tangential halfspace \(z_y\le7/5\) or outside that ball.
Use the completed-square Mehler bound for the former with
\(z\ge z_*\) and for the latter with \(|x|\le R+1/100\).
Charge the larger coefficient against the combined mass
\(2D/3\) and subtract from the shallow signed margin.
Negative outward sources cannot help this crossing.

Run the directed constants with

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_first_depth_corridor.py
~~~
