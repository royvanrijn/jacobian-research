# Radial flux at a triple tie and binary cuts at smaller scales

Let \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2}\), and \(g=2\cdot10^{-15}\).
We use ordinary measurable balanced Gaussian triples. Use the adjusted
scores, triple ties and genuine junctions of
[STT1–STT3](THREE_CELL_SEPARATED_TRIPLE_TIES.md).

* **RTR1.** At any adjusted triple tie in \(B_{15.5}\) of a planar
  maximizer for \(0<e\le g\), all three labels occupy a definite
  fraction of each sufficiently large inner annulus of width six
  in noise units, in the range below. The integrated shortfall from
  three units of angular variation of the smoothed trace costs a
  constant per dyadic scale. There is a first tripod fit of radius
  \(H\in[6.5\cdot10^7,1.8\cdot10^8]\) in noise units with mixed
  integral below 32.
* **RTR2.** After one further cut the full transverse sections used
  for subsequent fits contain only two labels. This gives (6) below
  with a coefficient depending on the current error.
* **RTR3.** For \(0<e\le g\), all adjusted triple ties of any planar
  maximizer in \(B_{15.5}\) are regular, and distinct ties there are
  farther than \(6\cdot10^7e\) apart.
* **RTR4.** In every dimension \(d\ge2\) the regular simplex cylinder
  uniquely maximizes balanced Gaussian three-cell noise stability,
  up to the usual symmetries and null sets, for
  \[
                          1-2\cdot10^{-30}\le r<1 .
  \]
  The balanced low-influence voting bound follows at each fixed rate.

The first step uses the internal cut at **every** radius. It forces
the trace to approach every vertex of the label simplex on average.
Hence a small variation excess permits a much lower threshold for
assigning arcs. The same lower bound rules out degenerate fillings.
Later, keeping track of the entire preceding comparison domain makes
the centering cost on the next sections explicitly binary.

For comparison, [Laux and Otto, §4, Proposition 4.1 and Lemma 4.5](https://arxiv.org/abs/1602.05857)
use a one-dimensional threshold estimate in controlling motion by
the excess near two majority phases. Here no majority pair is
prescribed at a tie. We deduce the binary region from a three-label
fit for a stationary maximizer with volume constraints. The local
comparison inputs are [TRF1](THREE_CELL_TRANSVERSE_REFITTING.md),
[IL1–IL2](THREE_CELL_INTEGRATED_LAGS.md) and
[STR1–STR4](THREE_CELL_STRIP_TRANSPORT.md).

## RTR1. A lower bound on the angular variation

Fix a proposed tie \(p\) as in RTR1. Unless stated otherwise, work
in coordinates \(p+ex\), so the displacement kernel is the unit
Gaussian. Write \(f=\phi(0)\) for the standard normal density at
zero and put
\[
 a=6.5\cdot10^7,\qquad b=1.8\cdot10^8 .
\]

### Winner area and same-label flux

Here is the table of area bounds used throughout. At a winning
point of the indicated physical norm, its label occupies at least
\(\alpha t^2\) in its disk of **physical** radius \(t\).

| Norm at most | Radius range | \(\alpha\) | Lower and upper factors |
| ---: | --- | ---: | --- |
| 16 | \(130e\le t\le.0004\) | .008 | .993, 1.007 |
| 16 | \(16000e\le t\le.0004\) | .26 | .993, 1.007 |
| 16 | \(3000e\le t\le.002\) | .20 | .966, 1.035 |
| 16 | \(16000e\le t\le.002\) | .25 | .966, 1.035 |
| 5 | \(16000e\le t\le.01\) | .20 | .94, 1.062 |

Use [SE (1)–(2)](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
as in STR3 with log bounds \(-17t\) through displacement five and
\(17t+.0001|z|\) above, replacing 17 by 6 in the last row.
The initial score exceeds .331 by [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md).
For the first row integrate from 4 using 1.35 and the lower
coefficient .84. For the other rows use .411 from 200, first
with .84 and then from 300 with 1.36, as in STR3.

For each label \(i\) put \(V_i(R)=|A_i\cap B_R|\) in noise units.
Use the same-label flux \(C_i(R)\) of SE (1) from that set to
\(A_i\setminus B_R\), normalized at \(p\). For \(3000\le R\le15b\)
we have \(eR<.002\). Thus by the third row and SE (1),
\[
 3C_i(R)\ge .966(1.36)\sqrt{V_i(R)}-.6e(1.035)V_i(R)>.57R.
\]
Sources deeper than six inside the circle contribute below
\(.001R\). Indeed at depth \(u\ge6\) the displacement has length
at least \(u\). Its tilted Gaussian tail is bounded by
\(2(1.035)e^{-u^2/4}\) using the exponential upper factor in SE.
Integrate with circumference at most \(2\pi R\). The marginal
factor is at most 1.035. Consequently for every label
\[
                  |A_i\cap(B_R\setminus B_{R-6})|\ge .17R.     \tag{1}
\]

### Passing to circular maxima

Use [the smoothing and trace conventions of TRF1](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range).
Let \(v_i\) be the clock transforms of the Gaussian smoothings
of deviation \(1/\sqrt2\), so \(v_i\ge0,\ \sum v_i\le1\).
Let \(P(B_R)\) and \(V(R)\) denote half the summed total variation
in the disk and on its circle respectively. Write \(K(R)\) for
the ordered unweighted cut touching the disk.

For \(2900\le R\le15b+1000\) the STR3 disk estimates still give
\(K(R)\le3.352R\), and every improvement supported there is at most
\(120eR^2+10^{-99}\). Indeed the midpoint factor differs from
one by at most \(16eR\) through displacement 32 and is everywhere
below \(\exp(130)\). The mass cost is still at most \(1.5e\)
times the total variation change in masses by STT. Hence
\[
 \int_{B_R}(1-v_{A(x)}(x))\,dx\le8.05R,\qquad
 2fP(B_R)\le K(R+40)+10^{-40}.
\]
The latter uses \(R+40\) within range. Thus \(P(B_R)\le4.27R\),
or \(4.21R\) for \(R\ge a\).

Set \(M_i(R)=\max_{\partial B_R}v_i,\ D(R)=\sum_i(1-M_i(R))\).
For \(x\) in the inner annulus of (1), compare \(v_{A(x)}(x)\)
with the value of the same coordinate on the circle along its
radius. Integrating over the annulus and using (1) gives
\[
 .17 R D(R)\le \int_{B_R\setminus B_{R-6}} (1-v_{A(x)}(x))\,dx
         +6\int_{B_R\setminus B_{R-6}}\sum_i|\nabla v_i|\,dx .
\]
The factor six uses the inner radial coordinate in the area
element, no greater than the coordinate at which the derivative
is evaluated. On \([L,\min(2L,15b)]\), \(L\ge3000\), integrate
and use that each point occurs for length at most six. Then
\[
                 \int D(R)\,dR\le
               2[6(8.05)+36(8.54)]/.17 .
\]
The sum of the three circle minima is at most \(D(R)\), by
evaluating each coordinate at a cyclic neighbor's maximum.
Each coordinate makes at least twice its range in total variation.
Using at most 20 dyadic intervals we obtain
\[
 V(R)\ge3-2D(R),\qquad
 \int_0^{15b}(3-V)_+\le 9000+2\int_{3000}^{15b}D(R)\,dR
                           < .001 b .                          \tag{2}
\]
In particular \(P(B_R)\ge3R-.001b\) throughout the search.

### Selecting an accurate trace

Use the radial traces and exterior mixed error \(E_\gamma(R)\)
of TRF (3) at confidence \(1-\gamma\). The same proof bounds
its integral on any \([l,L]\subset[a,15b]\) by \(350L\)
at \(\gamma=.01\), and by \(13L\) at \(\gamma=.38\).
One can use the measurable upper bounds there throughout.
For the first search call the radius acceptable if the .01
error is at most \(T=500000\).

On \([5b,15b]\) the integrated variation is at most
\(4.21(15b)-15b+.001b\) by (2). The unacceptable length is
at most \(350(15b)/T\). Thus some acceptable \(q_1\) has
\(V<4.9\), hence at most four jumps. Use the straight filling
of length at most \(3.65q_1\) in TRF1. At any acceptable radius
\(q\ge b\) with filling length \(kq\) and at most four jumps,
the comparison with radial continuation gives
\[
          2fP(B_{q-40})\le2f(kq+80)+2T+120e q^2+1,
          \qquad P(B_{q-40})\le(k+.008)q .
\]
Consequently on \([b+100,q_1-50]\) there is an acceptable
circle with \(V<3.92\). Indeed the variation is at most
\(3.658q_1-2.999b\), below \(3.92(q_1-b-200-350q_1/T)\).

Take the infimum \(q_*\) of those radii. By the three-radius
filling \(P(B_{q_*-40})\le3.008q_*\). From \(b+100\) to
\(q_*-40\) the variation is at least 3.92 on acceptable
radii. On the others subtract only the loss .92 and the
integrated shortfall in (2). This gives
\[
 P(B_b)\le3.008(b+140)+.92(350)(15b)/T+.001b<3.02b
\]
also by monotonicity if the interval is empty.

On \([a,b]\), (2) now gives \(\int(V-3)_+<.021b\).
Discarding \(V>3.18\) and \(D>.01\) leaves length above
\(b-a-.021b/.18-.0005b/.01>.47b\).
There is a remaining \(H\) with \(E_{.38}(H)\le30\).

At this radius each label reaches .99. The cyclic trace at
confidence .62 has exactly three jumps. Indeed if it has more,
some label has two .62 peaks separated **on both arcs** by a
different confident label. For that coordinate the two peaks
can be taken to include the global maximum, by using the run
containing it and any other run. Both intervening minima are
at most .38. The lower of the two minima is the global minimum.
Hence this coordinate contributes at least \(.62-.38=.24\)
beyond its range to half the total variation. This contradicts
\(V\le3.18\) since the sum of ranges is at least \(3-2D\).
This use of the radial lower bound permits the lower confidence.

### The three spokes are transverse

Let \(y_1,y_2,y_3\) be the unit directions of the trace jumps.
For any interior vertex \(Hz\), fill with segments to \(Hy_i\)
and use the radial exterior. Write \(k(z)=\sum_i|z-y_i|\).
By the same comparison, with only 60 added length and error 30,
\[
 2f[3(H-40)-.001b]\le2f[k(z)H+60]+61+120eH^2 .
\]
In particular \(6(3-\min k)<.14^2\), by continuity on the
closed disk and projection. Put \(w=\sum y_i\). Testing \(z=w/3\)
and using \(\sqrt{1+t}\le1+t/2\) gives \(|w|<.14\).
Thus \(.86<|y_i+y_j|<1.14\) for each pair, so
\(|y_i\cdot y_j|<.64\). In particular \(\sum y_i y_i^\top\) has
operator norm at most 2.28 by the Gram row sums. For \(|z|\le1\),
\[
 |y_i-z|\ge1-y_i\cdot z+
                    (|z|^2-(y_i\cdot z)^2)/4
\]
by rationalizing, with continuity at coincidence. Hence
\(k(z)\ge3-.14|z|+.72|z|^2/4\). Its minimizer has norm at
most .78 and is interior. The three spokes meet at \(120^\circ\)
and have outward radial derivative at least .60 at the circle.
By the TRF incidence estimate the weighted exterior error
increases by at most \(3(2)/4\) on continuing the rays.
Thus the mixed integral for this tripod is below 32, as claimed.

## RTR2. Binary sections after the first cut

In the notation of [STR2–STR3](THREE_CELL_STRIP_TRANSPORT.md),
write \(Q\) for the support radius about the fitted vertex \(o\),
\(m\) for changed area, \(J\) for the ordered relative cut of the
splice against its exterior tripod, \(X=\sqrt J,\ E=X/\sqrt H\).
We use the STR3 geometry unchanged. The bounds below are checked
inductively in RTR3. We assume \(H\ge15500,\ E\le.0018\),
\(Q\le2.05H\), vertex offset at most \(.068H\) from \(p\),
and the sector error \(.0585H\) on \(B_{.984H}(p)\).

After a cut the radius becomes \(H'=.56H\). The actual part of
the new splice lies in \(B_{.912H}(o)\), hence in the old
observation disk. The vertex moves at most \(.075H\) and each
ray direction changes by at most \(24E\) in Euclidean norm.
For an actual point there with **new** forward coordinate
at least \(.63H'\), the old forward coordinate is at least
\[
           (.63(.56)-.075-24(.0018))H>.0585H .
\]
The spectator sector of the old tripod is contained in the
nonpositive halfspace, so the spectator cannot occur. Outside
the new domain the new tripod itself is binary on these sections.
Therefore after the first cut, for every frame the entire splice
on \(s\ge.63H\), using the current \(H\), is binary. Each such
statement uses just one preceding step. No cumulative angle
estimate is required.

### Pinning the center from the right

Use the tangential coordinate \(s\) and sorted center \(c_s\)
of a ray frame, and the centering and sorting slacks \(C,S_1,S_2\)
of [QJ10](THREE_CELL_NEAR_ONE_QUANTITATIVE_JUNCTION.md).
On binary fibers the half-width vanishes, and at separation
\(l=|s-t|\), by [J12–J13](EUCLIDEAN_THREE_CELL_JUNCTION.md),
\[
 C=2\phi(l)\,[\mathbb E|Z+c_s-c_t|-\mathbb E|Z|]
       \ge2\phi(l)\phi(1)\Psi(c_s-c_t),\quad
 \Psi(x)=\min(x^2,|x|),                                        \tag{3}
\]
where \(Z\) is a standard scalar Gaussian. The inequality follows
from the second derivative \(2\phi\) and convexity. At all lags
together the integral of \(S_1+S_2+C\) over \(s<t\) is at most \(J\)
by the global nonnegative decomposition. Restricting to the
binary half-strip is allowed.

Choose \(s\in[.635H,.86H]\) and remove points with
\(\int_0^2 C(s,s+l)\,dl>1000J/H\), costing length at most
\(.001H\). If \(J=0\) the splice is the tripod by QJ6, and the
last-disk argument applies directly. Apply [IL1 (2)](THREE_CELL_INTEGRATED_LAGS.md)
to \(|c_s|\) from the **right** with
\(k(l)=2\phi(l)\phi(1)\) on \(0<l<2\). Only the integration
from \(s\) to \(Q\) is needed, since \(c=0\) farther right.
The moment and densities satisfy
\(M>.178,\ \|a\|_\infty<.66,\ \|p_{\rm lag}\|_\infty<1.1,\ 1/k<40\),
where \(a(l)=lk(l)/M,\ p_{\rm lag}(v)=\int_v^2 a(l)\,dl\).
Indeed \(M=2\phi(1)(\Phi(2)-1/2-2\phi(2))\).
The right average is bounded by
\(\sqrt{(Q-s)J/M}+27J\). Compare the actual center with this
average using (3) and Cauchy–Schwarz once more. This gives
\[
 |c_s|\le\sqrt{1.415HJ/M}+27J+\sqrt{44000J/H}+44000J/H
             <3.2\sqrt{JH}.                                    \tag{4}
\]
Thus the common slope in TRF (8) costs at most \(5.1E\).

### Integrating the flat-cut errors

Write \(\delta_s\) for the binary mismatch length from the
mass-matching step. The two outer errors coincide. For
\(p_s=\min(\delta_s,.04)\) and \(|c_s-c_t|\le.5\), the
positive Gaussian form from IL1 (5) with single-fiber constant
three gives
\[
        \phi(l)(p_s^2+p_t^2)\le3\sqrt2\exp(.25)(S_1+S_2).
\]
For a larger shift the left side is at most \(5.5C\) by (3).
Integrate over binary pairs \(s<t\) with \(l<3\). On the
interval within 20 of the allowed cuts both lag directions
are available since \(.635H-23>.63H\). Thus each such fiber
is counted with weight \(2\Phi(3)-1\), giving
\[
                  \int_{.635H-20}^{.86H+20}p_s^2\,ds\le6J.       \tag{5}
\]

Use the same half-unit cells as STR3, excluding 20-neighborhoods
of bad cells. The remaining selection length exceeds \(DH\)
with \(D=.14\), since \(.225-.001-81(300)E^2>.14\).
The integral of excess over .04 on good cells is at most
\(76000J\) by the STR3 estimate on both outer errors.
For flat cuts, on each full binary fiber the mismatch from
the newly fitted line is bounded by
\[
               \delta_t+|c_s-c_t|+5.1E|s-t| .
\]
Average with Gaussian lag through distance 20 and uniform section
on the remaining set. Equation (5) and the excess bound give
\(\sqrt{6/D}\,E+76000E^2/D\) for the first term. By (3) the
integral of \(\phi(s-t)\Psi(c_s-c_t)\) in both orders is
at most \(J/\phi(1)<4.14J\). Thus the second term costs at most
\(\sqrt{4.14/D}\,E+4.14 E^2/D\). The last costs at most
\(10.2f E\). These estimates use a common upper bound for
the fitted slope. Each section can be selected independently
with averaged error at most \(C_1 E\), where
\[
              C_1=\sqrt{6/D}+\sqrt{4.14/D}+4.2+76005E/D .
\]
Consequently the product estimate of TRF gives
\(I'\le3(C_1E)^2/4\). It compares only the parts of the
fibers at the crossing. There the old splice is the actual
partition, and the new tripod agrees with its binary line.

## RTR3. Closing the induction

Use the [STR3 comparison and descent](THREE_CELL_STRIP_TRANSPORT.md#str3-refitting-about-a-tie).
For \(8680\le Q\le2b\) and \(|o-p|\le2b\) the same estimates give
\[
 m\le20.2Q^{3/2}X+8800QJ,\qquad
                   .99J\le42e m+4.04I+10^{-49}.
\]
Indeed the area proof STR2 (3) still fits at the smaller lower
radius. The projected weight has Lipschitz bound \(16e\),
values between .99 and 1.01, and projection changes only pairs
at displacement at least \(2Q\). The same two Gaussian tail
estimates apply at the reduced upper radius.

Initially \(Q=2H,\ I<32\) by RTR1, and \(E<E_0=.0018\) follows
from
\[
 (.99-84(8800)gH)E_0^2>
      42(20.2)2^{3/2}gH E_0+130/H .
\]
Check \(a,b\) by concavity. We maintain \(E\le E_0\) and
\(N=X/(gH^{3/2})\le14000\), the latter initially by
\(E_0<14000ga\). Stop at \(H<15500\), so \(H\ge8680\)
even on the last disk.

The sector test of STR3 with disk radius \(.016H\) and
\(D_s\le2\cdot10^{-6}H\) in IL1 (4) still has height error
below \((.0585-.016)H\). The actual area upper bound for
a violating winner, divided by \(H^2\), is
\[
 .032(500000/H+240)E^2+\sqrt{160000(.032)}E/H .
\]
For \(H\ge187500\) this is below \(.20(.016)^2\).
Below that scale insert \(E\le14000g(187500)\) to obtain
less than \(.008(.016)^2\), and \(.016H\ge130\). Both cases
contradict the winner area table. Thus the sector error on
\(B_{.984H}(p)\) is at most \(.0585H\) and the vertex offset is
below \(.068H\). Every triple tie in \(B_{.96H}(p)\) lies
within \(.136H<.96H'\) of \(p\).

On the first cut use STR3 with height \(15\sqrt{JH}\), slope
bound \(24E\) and \(B=2250\). Subsequent cuts use RTR2 with
smaller height and slope. The STR3 cap radius \(.912H\) and
cut interval \([.635H,.86H]\) give the same vertex motion
bound \(.075H\) and \(Q'=1.01H<2.05H'\). Since \(20/H<.002\)
at each parent, both endpoints of mixed pairs are still inside
the observation disk. On the circular crossing the distance
to every old ray exceeds \(.29H\) by
\(.910^2-.86^2>.29^2\). This exceeds the sector error and
also the ray motion. The flat crossing retains positive forward
coordinate and no spectator.

The square coefficient from the area term at the new fit is
at least \(.99-42(8800)(1.01)gb>.83\). Hence for every step
\[
  X'\le1050gH^{3/2}+BE,\quad
  B=\begin{cases}
           2250&\text{first cut},\\
           32+1050000E&\text{subsequent cuts}.
       \end{cases}                                             \tag{6}
\]
This uses \(B\ge\sqrt{3(4.04)/(4(.83))}C_1\) for RTR2, with
\(10^{-24}\) for the tail absorbed in the first coefficient.
In all cases \(B/\sqrt H<.28\). Initially use \(H\ge a\).
Later insert \(E\le\min(E_0,14000gH)\). Up to the crossing
point the bound is convex as a function of \(\sqrt H\), then
decreasing. Check 15500 and the crossing point. Therefore
\[
 1050gb+.28E_0<E_0\sqrt{.56},\qquad
 1050+.28(14000)<14000(.56)^{3/2},
\]
proving both induction bounds.

Finally \(X<14000g(15500)^{3/2}<.000057\). Apply
[TRF1, common orientation](THREE_CELL_TRANSVERSE_REFITTING.md#a-common-orientation-on-the-last-disk).
The radius-five windows remain inside the actual domain.
The conditional kernel perturbations on each window are at
most \(1000e\le2\cdot10^{-12}\) by the same exponent and
prefactor bounds. With the prices these fit the score and
gradient allowances, using tail cutoff \(5-10^{-11}\) and
\(10^{-9}\) for the perturbations. Thus all zeros have
the same regular orientation. The sector exclusion omits
every lowest linear label on the \(.96H\) circle, giving
absolute degree one. Uniqueness goes back through the
nested disks and \(.96a>6\cdot10^7\). This proves RTR3.

## RTR4. Charging actual ends at a right contact

For \(e\le2\cdot10^{-17}\) use STR4. In the added band take
an actual balanced planar maximizer with
\(S'_r(A)\le S'_r(T)\) at fixed shapes, \(T\) the centered tripod.
Use the clipping and tilt proof of [STT2](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact).
Clip at a generic \(a_0\in(15.40,15.41)\), with constant exterior.
Count junctions through radius \(a_0+16h\), with total density
\(W=\sum_p\rho(p)\) for the standard planar Gaussian density
\(\rho\). By RTR3 each is an isolated regular triple with exactly
three ends and their spacing exceeds \(d_0=6\cdot10^7 e\).

In the arclength estimate STT (2), charge a missing tail directly
to its end. At distance \(u h\) along the path from an end \(p\),
\(0\le u\le16\), the missing row on that side is at most
\(1-\Phi(u)\) and the density at most \(\rho(p)\exp(256h)\).
Integrate along that path and use
\(\int_0^\infty(1-\Phi(u))du=f\). This costs at most
\(3fh\exp(256h)\rho(p)\) per vertex, even if a path has two
charged ends. The short-loop exclusion and the lower multiplier
\(1-10000h^2-10^{-55}\) in STT are unchanged. The seam
and imbalance allowances still fit for \(h>1.99\cdot10^{-17}\).
After dividing by the multiplier and applying the same
[CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and polar bounds, the
larger \(Y\) of linear regret and tilt of the clipping satisfies
\[
                        Y\le257(.005h+1.21hW).                 \tag{7}
\]

Cap the doubling in STT2 at .002. For a deletion with partner
distance \(s\), the first table with coefficient .25 applies
to the \(.42s\) disks. They contain area above \(.044s^2\)
of each label. The tilt comparison in the \(.921s\) midpoint
disk keeps density ratio .90 by \(\exp(-16(3)(.002))>.90\).
Using overlap 46 and the geometric sum gives total deleted
weight at most \(42000Y/d_0\). The rim lies above
\(15.40-4.5(.002)>15.39\) and its weight is below .001 as
in STT2. At final separation take \(t=.0005\). Each remaining
center outside \(B_{2t}\) has a least linear label costing at
least \(.7t\) per unit area in the disjoint radius-\(t\) disks.
That area exceeds \(.25t^2\). At most one other center remains.
Hence
\[
                 W\le .161+(42000/d_0+5.1\cdot10^{10})Y .
\]
The coefficient returned to (7) is below .25. Thus \(Y<70h\),
the clipped perimeter is below .6, and the total weight outside
the possible single central survivor is below .06. At most one
genuine junction lies in \(B_1\).

On \(B_5\) a winner gap above .04 would cost at least
\((.04-.01)(.20)(.01)^2\phi(5.01)f>70g\) in linear regret.
The STT2 covering argument on the radius-.1 circle gives a
genuine junction since every lowest linear label is omitted
there. Every genuine junction in \(B_5\) must be within
\(2(.04)/\sqrt3<.05\) of zero. On \(B_{.05}\) apply
[STR1](THREE_CELL_STRIP_TRANSPORT.md#str1-strip-estimate)
with \(d=.00006,\ t=.00004,\ s=.4\). The cost is below
\[
 \frac{\sqrt{2(.6)(70g)}+70g/[(d-t)s]}{\phi(.05+t+s)f}
             <.26t/2 .
\]
The winner area bound excludes such a gap. Thus the unique
junction in \(B_5\) is within \(2(.00006)/\sqrt3<.00007\)
of zero. The same .04 bound on \(B_5\), PRJ2 and the internal
cut give [AS4, uniform propagation](THREE_CELL_AXIS_SEPARATION.md#uniform-propagation)
as in STR4. This excludes further junctions through radius 21,
so [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) forces the simplex.

A failure including a tie outside the simplex orbit would
give such a nonsimplex maximizer by
[AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md) and
[Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583).
Since \(g^2/2=2\cdot10^{-30}\), this proves RTR4. The
[fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [real-power openness on compact subsets at power two](REAL_POWER_TRIPOD_PHASES.md)
apply as in STR4. No power neighborhood uniform up to one is asserted.

## Verification and scope

With assertions enabled and python-flint installed, run in this directory

    python3 check_three_cell_radial_trace.py
    python3 check_three_cell_strip_transport.py
    python3 check_three_cell_integrated_lags.py
    python3 check_three_cell_transverse_refitting.py
    python3 check_three_cell_separated_triple_ties.py

The [directed arithmetic](check_three_cell_radial_trace.py)
checks scalar margins. The inherited checkers run at their
original parameters. The analytic proofs above give the changes
of range. These are internal checks.

The [unrestricted gap](THREE_CELL_COVERAGE.md) remains
\((.9335,1-2\cdot10^{-30})\). The lower angular budget (2)
costs only logarithmically in the outer radius, but selecting the
first trace still spends a fixed absolute crossing error. The
last-disk orientation argument still requires absolute smallness
after (6). The contact estimate also needs enough initial spacing
to absorb the deletion cost in (7).
