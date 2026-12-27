# Two projections at a junction and a threshold for binary sections

Use \(e=\sqrt{2(1-r)}\), \(h=\sqrt{1-r^2}\), \(f=\phi(0)\)
for standard normal density \(\phi\), and \(\rho\) for standard
planar Gaussian density. Set
\[
           g=10^{-8},\qquad a=21800,\qquad b=35000.
\]

* **DPC1.** At any adjusted triple tie in \(B_{6.3}\) of an ordinary
  balanced planar three-cell maximizer with \(0<e\le g\), there
  is a tripod fit with \(H\in[a,b]\) in noise units and positive
  signed mixed integral \(I_+<.20\).
* **DPC2.** All these ties are regular and have mutual distances
  greater than \(20900e\).
* **DPC3.** Two centers at distance \(d\), each with every label
  occupying at least \(.23(.18d)^2\) area in its radius-\(.18d\)
  disk, force ordinary tilt at least \(.034d\) in the radius-\(1.22d\)
  disk about either center. For the simultaneous count below,
  the coefficient of the nearest-neighbor charge is at most 810.
* **DPC4.** For
  \[
                          1-5\cdot10^{-17}\le r<1
  \]
  the regular three-cell simplex cylinder uniquely maximizes
  balanced Gaussian noise stability in each dimension \(d\ge2\),
  up to orthogonal maps, permutations and null sets. The balanced
  low-influence voting bound follows at each fixed rate.

Two estimates allow the local test to work at a smaller radius.
For a flat cut between binary sections, one smoothed section
supplies a threshold against which the full mismatch of every
neighbor can be charged. For a pair of junctions, a projection
may be short, but two projections at a prescribed angle have
a product lower bound. We choose the directions so that either
choice at one end works with either choice at the other.

## DPC1. Spend the confidence loss only on candidate circles

Use [ACA1–ACA2](THREE_CELL_ANGULAR_CANCELLATION.md) at the tie
\(p\), in coordinates \(p+ex\), with \(R=15b+1000\). We have
\(g(R+40)<.0062\). The lower cut, mass, midpoint and constant
fill tests hold with the same constants. In particular for the
ordered unit cut touching the disk,
\[
      6fq-660\le K(q),\qquad K(q)\le3.45q\quad(q\ge2900)
\]
through \(R\), with the first bound also below 2900.
The [SAH2](THREE_CELL_SECTOR_ANCHORS.md#sah2-selecting-the-comparison-disk)
circular energy \(M(q)=\int_{\partial B_q}U/(2f)\), where
\(U=\sum u_i(1-u_i)\) for the smoothed probabilities \(u_i\),
has \(\delta(q)=M(q)-3+300/q\ge0\) above \(b\).
For a trace with more than three runs at confidence \(1-\gamma\)
we have \(\delta\ge1-2\gamma\).

Write \(T_\gamma(q)\) for the exterior mismatch in
[TRF (3)](THREE_CELL_TRANSVERSE_REFITTING.md#a-first-fit-in-a-prescribed-range).
For \(b\le q\le15b\) there is a common nonnegative error \(N(q)\)
such that
\[
 \int_b^L N(q)dq\le5L,\qquad
 M(q)<5\ \Longrightarrow\
 T_\gamma(q)\le N(q)+
     \begin{cases}
       200&\gamma=.01,\\
       80&\gamma=.025,\\
       14&\gamma=.15 .
     \end{cases}                                                \tag{1}
\]
Indeed use the clock scores \(v_i\) and half the label
\(\ell^1\) distance. In the TRF triangle inequality put in \(N\)
the discrepancy from the actual partition to \(v\) at the outer
point and the radial variation of \(v\) back to the circle.
The disk bounds \(8.34q,4.34q\) and arclength ratios through 20
give coefficient at most \(1.001^2(f(8.34)+4.34/4)<5\).
For the remaining discrepancy from \(v\) to the step trace,
the pointwise bound on the circle is \(1.2U/\gamma\) as in
[SCM1 (3)](THREE_CELL_SIGNED_CUT_MOMENT.md#a-signed-circular-comparison).
At a confident point \(u_i\ge1/2\) for the chosen label.
Elsewhere \(\gamma\le\sum u_i(1-v_i)\le1.2U\).
Thus this last term costs at most
\(1.001 f(1.2)(2f)5/\gamma\) on the candidate circles.
The high energy circles can be discarded by the variation test
alone.

Use [SCM2 (8)](THREE_CELL_SIGNED_CUT_MOMENT.md#integrate-before-bounding-the-jump-angles)
minus 830 as the allowance \(B(q,T)\) for \(K(q)/(2f)-3q\)
with at most three jumps. For clarity, this use extends the
noise range of that proof. All physical radii still satisfy
\(eq<.0062\) through \(R\), and the scale cutoff 4000,
the peak test \(127/4000<.05\), the integrated mismatch
coefficient 74, and the Taylor bounds in ACA1 apply as before.
The only changes in SCM2 (6)–(8) are to use \(g=10^{-8}\)
for \(e\) in the increasing upper bound and retain the full
term \(31g(4000)^2\). We do not use the subsequent numerical
simplification of the logarithm in SCM2.

Put \(w=1.30b\). In the searches of
[PSC2](THREE_CELL_PAIRED_SECTOR_CHANGES.md#finding-the-first-trace)
use the following tests.

1. On \([4b,15b]\) use \(\gamma=.01\) and \(N\le1200\).
   Five jumps cost at least 4.9 in variation. The integral of
   \(\delta\) is at most \(1.34(15b)+2000\), below
   \(1.89(15b-4b-5(15b)/1200)\). Hence some \(q_1\) has at most
   four jumps, \(M<5\), and \(T\le1400\).
2. The PSC2 four-jump filling still costs at most \(3.465q_1\)
   in length. In ACA2 (3) use \(2f(3.465q+80)+2801<2.85q\)
   for \(q\ge4b\). Thus the allowance above \(3.465q\) is
   \(B_4(q)=80+(2801+34gq^2)/(2f)\). Use \(\gamma=.025\)
   and \(N\le570\) on \([w,q_1-50]\). For \(4b\le q\le15b\),
   \[
    .465q+B_4(q)+1600+300\log(q/w)
                    <.95(q-w-200-5q/570).
   \]
   The difference is convex since \(68g/(2f)>300/(4b)^2\).
   This gives \(q_2\) with at most three jumps and \(T\le650\).
   If \(q_2>2b+50\) replace it on \([w,2b]\) by the same test,
   using
   \[
     B(15b,650)+1600+300\log(15b/w)<.95(2b-w-200-5(2b)/570).
   \]
3. On \([b+100,w-60]\) take \(\gamma=.15,\ N\le101\).
   With \(Q=2b+50\),
   \[
          B(Q,650)+1600+300\log(Q/b)<.70(w-b-200-5w/101).
   \]
   Thus \(K(q_3)/(2f)\le3q_3+B(w,115)<3q_3+486\).

In each test the successful energy bound implies \(M<5\)
before applying (1).

### Sorting and the minimizing vertex

In PSC2 take
\[
 \begin{split}
 K_0&=1.009(2f(486)+661+450\log((b+20)/(a-20))),\\
 M_0&=(1+40/a)^2(6f+K_0/(b-a)),\\
 D&=(1+106/(a-20))(2.002M_0-1.002(6f-2\cdot10^{-12}))
                  +10^{-27}-6f<.23 .
 \end{split}
\]
Indeed \(1.009(1-187/(a-20))>1\), and for deficient slices
use 830 and 415 since \(.999(.04(a-20)-9)-8f>830\) and
\(4f/830<.002\). The two-shell mismatch is below 1.45.
In the ACA2 variable vertex test use its \(D_0\) with the
new \(a,b,g\). The exterior cost \(1.26(1.45)\) fits the
same allowance. The test at .56 bounds the norm of the
jump sum by .56. Since \(1.56<2\cos(.66)\), all gaps are
above 1.32 and below \(\pi\), giving an interior minimizer.
The second test \(D_0+6(6.31)gb(.26)<.75(.26)^2\)
puts it within \(.26H\) of \(p\).

Rechoose the marks as in PSC2. The available lengths exceed
\(1.32a-240>28500\), giving local mismatch below
\(48(1.45)/28500<.0025\). The same mark allowance
\(106J_c/(a-20)\) suffices. The two vertex tests apply again.
The sweeps now lie within six length units of the jumps, still
away from the mark neighborhoods. In PSC2 (5) replace .218,
.205 and .0013 respectively by .23, .26 and .0025. The same
derivative test at zero gives \(I_+<.20\).

## DPC2. Testing a whole family of binary sections against one threshold

Use [ACA3](THREE_CELL_ANGULAR_CANCELLATION.md#aca3-refitting-on-the-smaller-disk)
for the compact splice with agreement radius \(H\) about \(p\),
support radius \(Q=qH\) about the fitted vertex, changed area
\(m\), ordered relative cut \(J\), and \(E=\sqrt{J/H}\).

### A threshold from a single section

In a binary half-strip write \(A_s\subset\mathbb R\) for the
descending label on the section at forward coordinate \(s\),
\(H_c=(-\infty,c)\), and let \(c_s\) be the mass-matching
center and \(\delta_s=|A_s\triangle H_{c_s}|\).
For two binary sections put
\[
 D(s,t)=\iint \phi(y-x)|1_{A_s}(x)-1_{A_t}(y)|\,dx\,dy,\qquad
 W(s,t)=2(D(s,t)-2f).
\]
By the nonnegative decomposition in
[RTR2 (3)](THREE_CELL_RADIAL_TRACE.md#pinning-the-center-from-the-right)
the integral of \(\phi(t-s)W(s,t)\) on binary sections with
\(s<t\) is at most \(J\). Here \(W\) includes both sorting
terms as well as the center term.

If \(\delta_s\le.15\), set \(u=\phi*1_{A_s}\).
There is a unique \(\lambda_s\) with \(u(\lambda_s)=1/2\), and
\[
 |\lambda_s-c_s|\le f\delta_s/(2\phi(.08)),\qquad
 |u(y)-1/2|\ge.29\min(|y-\lambda_s|,.5).                      \tag{2}
\]
Indeed \(u\) differs from \(\Phi(c_s-y)\) by at most
\(f\delta_s/2\), since the excess and deficit each have
length \(\delta_s/2\). The derivative error is at most
\(\phi(1)\delta_s\). There is a root within .08 of \(c_s\),
and \(u\) decreases on the .7 neighborhood. Within .5 of
the root its negative derivative exceeds
\(\phi(.58)-.15\phi(1)>.29\). Beyond the .7 neighborhood use
\(.7\phi(.7)-.075 f>.145\). These estimates give (2)
and show \(u>1/2\) exactly on \(H_{\lambda_s}\).

In particular for **every** binary neighbor \(t\), with
\(X=|A_t\triangle H_{\lambda_s}|\),
\[
                  W(s,t)\ge.29\min(X^2,X).                    \tag{3}
\]
Replacing \(A_t\) by this halfline decreases \(D\) by
\(\int_{A_t\triangle H_{\lambda_s}}|1-2u(y)|dy\).
The remaining disagreement is at least \(2f\), by integrating
the absolute signed difference \(|c_s-\lambda_s+z|\) against
\(\phi(z)\). In (2) put the mismatch as near the root as
possible. This gives
\(W\ge8(.29)\int_0^{X/2}\min(v,.5)dv\), proving (3).

### Pinning and choosing the sections

Take a selection interval \([lH,uH]\), with 14 extra units
of binary sections on its left and all sections to the right
binary. Use lags through 11 for the mismatch. By the original
density inversion estimate of
[TSA3](THREE_CELL_TWO_SIDED_ANCHORS.md#selection-costs),
\(\int\min(\delta_s,1)^2ds\le3J\) here.
Require \(\delta_s\le\min(.15,12E)\). This loses at most
\((.021+134E^2)H\), and (2) gives
\(|\lambda_s-c_s|\le6.1E\).

For the center pin use the binary version of TSA1 (3)
with \(k_0(v)=2f\phi(v)\) and Mills ratio \(1/(2f)\).
The shift in the tangent is zero. Use the right average
from RTR2 with lag density for the derivative \(v k_0(v)/M_0\)
on \([0,3]\), \(M_0=\int_0^3 v^2k_0(v)dv>.38\).
Its square-root coefficient is \(1/\sqrt{M_0}\), and its
linear coefficient is at most \(3f/M_0<3.2\).
The average density, the tail integral of this weight,
is at most \(k_0(v)/M_0\) and integrates to one. Thus its
squared coefficient is below 2.7 and the linear one below
1.1. As in RTR2 exclude length \(.001H\) where the section
integral of the center slack exceeds \(1000J/H\).
Integrating from the right, where the center is zero beyond
\(Q\), gives \(|\lambda_s|\le C EH\) with
\[
 C=\sqrt{(q-l)/.38}+3.2E+\sqrt{2700}/H+1100E/H+6.1/H .         \tag{4}
\]

Use \(\lambda_s\) as the height of the line in
[TRF (8)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts).
When \(C/l<4\) the resulting common slope has magnitude
at most \(4E\). In (3) use \(X\le\sqrt{W/.29}+W/.29\),
then integrate in both lag directions over the retained
selection set. Its length is at least \(DH\), and the
unnormalized integral of \(\phi(t-s)W\) is at most \(2J\).
Hence there is a cut of averaged mismatch at most \(cE\),
where
\[
               D=u-l-.022-134E^2,\qquad
               c=\sqrt{7/D}+3.2+7E/D.                         \tag{5}
\]
Here \(2/.29<7\) and \(8f<3.2\) pays for the slope. This
estimate treats center displacement and sorting error together.
Only the chosen section needs a small sorting error.

### The first cut

The first splice need not be binary on the full sections.
Use the first right pin of ACA3,
\[
 C=4.68\sqrt{q-l}+17.3E+\sqrt{6250}/H+10000E/H .
\]
Keep the ACA3 half-unit cells, bad if on more than half
their length some outer error reaches four. Shorten the
excluded neighborhoods from 11 to five. Their total length
is at most \((1+4(5))14J=294J\).
For lags of magnitude at most five use the ACA3 estimate.
For the remaining lags the same capped and center terms still
apply. Charge the excess above twelve there directly.
Each outer error at positive forward coordinates is at most
\(4Q\), by comparison to the original step followed by
mass matching. The summed length where the errors exceed
four is at most \(7J\). By Fubini this tail costs at most
\(2\phi(5)(7)(4Q)J/5<J\). All forward coordinates used
are positive. Thus with \(C/l<7\) take
\[
 D=u-l-.001-294E^2,\qquad
 c=\sqrt{40/D}+\sqrt{21/D}+5.6+295E/D .                       \tag{6}
\]
Both (5) and (6) use bounds on the slope independent of the
other two choices. The product estimate on the three flat
cuts therefore gives \(4.04I'_+\le3.03c^2 E^2\).

### The comparison and sector tests

The [TSA1 area proof](THREE_CELL_TWO_SIDED_ANCHORS.md#moving-the-anchor-with-the-cut)
gives \(m\le A Q^{3/2}\sqrt J+B QJ\) with these constants.

| Minimum \(Q\) | \(A\) | \(B\) for all changes | \(B\) for \(J\le.0004Q\) |
| ---: | ---: | ---: | ---: |
| 1300 | 3.2 | 165 | 118 |
| 20000 | 2.98 | 165 | 110 |

In the anchor proof discard sections where either error reaches
four, of length at most \(7J\) by RSO3 (7a). On the remaining
sections the unchanged middle margin exceeds two, which is
enough since each half-error is below two. An outer gain above
the margin would itself force at least the margin as half-error.
The reverse estimate still uses the factor 1.01 since
\(\sqrt3(1.6)<.01(\sqrt3(.501)Q-4)\).
The previous anchor and integrated error bounds are therefore
valid. Check the same TSA1 increasing expression with mesh
.0001 through .1415 at the two minimum radii.

On the projected disk of radius \(4b\) the midpoint weight
lies between .99 and 1.01. In the proof of ACA3 (4) use
gradient coefficients \(6.4,.0015\) since
\((6.3+2bg)/(1-g^2/4)<6.31\) and \(4gb(1.01)<.0015\).
The Hessian bound, mass term and tails through 11 and 32
give the same inequality
\[
                 .99J\le5.75em+4.04I_++10^{-14}.              \tag{7}
\]

For each row below, \(w\) bounds sector error, \(v\) vertex
offset and \(t\) the radius of the test disk, all in units of
the current \(H\). Observation is through \(.96H\) about \(p\),
reduced to \(.91H\) in the final row so the test disks still
fit. The first two rows use the same initial splice. The
first offset estimate permits the second support bound.

| Row | \(Q\) | \(w\) | \(v\) | \(t\) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | \(1.26H\) | .096 | .111 | .023 |
| 1 | \(1.111H\) | .086 | .10 | .022 |
| 2 | \(.893H/.445\) | .117 | .136 | .023 |
| 3 | \(.864H/.44\) | .10 | .116 | .032 |
| 4 | \(.856H/.42\) | .10 | .116 | .04 |
| 5 | \(.846H/.42\) | .18 | .208 | .085 |

Keep the ACA3 negative projection test except that sections
with an outer error at least four cost length at most \(7J\).
The other errors cost at most four times their unit caps.
Use \(\alpha=.008\) for \(55<tH<80\) by
[RSO3](THREE_CELL_RADIAL_SORTING.md#rso3-refitting-on-shorter-disks),
and \(\alpha=(.51(1-62/(tH)))^2\) thereafter by SAH2.
The tests are
\[
 \begin{split}
 \frac{145E}{\sqrt qH}+\frac{1500E^2}{qH}
 +4.68\sqrt{.511q}\,E+17.3E^2+2.5\sqrt{.00008/H}+.0008
 &<w\sqrt3/2-t,\\
 2t(12500/H+7)E^2+4\sqrt{40t}\,E/H&<\alpha t^2 .
 \end{split}
\]
Below the anchor the threshold shifts on retained sections
are at most two and \((w\sqrt3/2-t)H>1\) suffices by the
factor two in the horizontal discrepancy of PSC3. Also
\(2t<w,\ 2w/\sqrt3<v\). This proves the sector and offset
bounds and puts all observed ties within \(2vH\) of \(p\).

### Geometry and simultaneous verification

Use the section limits \(l,u\), circular cap radius \(b_0\),
new agreement ratio \(\sigma\), motion bound \(d\) and next
binary cutoff \(k\) below. All lengths are in units of \(H\)
except that the next binary sections start at \(kH'\),
\(H'=\sigma H\).

| Row | \(l\) | \(u\) | \(b_0\) | \(\sigma\) | \(d\) | \(k\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .55 | .798 | .826 | .445 | .067 | .56 |
| 2 | .58 | .78 | .814 | .44 | .05 | .53 |
| 3 | .55 | .79 | .826 | .42 | .03 | .53 |
| 4 | .55 | .79 | .826 | .42 | .02 | .53 |

The [TSA3 intercept calculation](THREE_CELL_TWO_SIDED_ANCHORS.md#simultaneous-control-of-the-three-intercepts)
gives motion at most \(1.46CEH<dH\), using
\(2(1+(u-l)^2/(4l^2))<1.46^2\).
The new support radius is \((b_0+d)H\).
Writing \(z=7E\) in row 1 and \(z=4E\) thereafter, check
\[
 \begin{gathered}
 b_0+v+11/H<.96,\quad l-v>\sigma,\quad 2v<.91\sigma,\\
 \sqrt{(b_0-11/H)^2-u^2}>\max(w,d+z),\qquad
 k\sigma-d-z>w .
 \end{gathered}
\]
These are the TRF observation, containment, nesting,
circular crossing and binary continuation tests. On flat
crossings \(l-11/H\) exceeds both \(w\) and \(d+z\), so the
spectator is absent and the new lines are forward. The
selection intervals after the first cut have more than 14
units between their left endpoints and the previous binary
cutoff, as required for (5).

For reproducibility, partition \([a,b]\) into intervals
\([L,U]\) of length 100. Start with \(P=4.04(.20)\) and put
\[
 F_B(x)=(.99-5.75BgUq)x^2-5.75AgUq^{3/2}x,\qquad
 R=(P+10^{-14})/L .
\]
Use the area row valid at \(qL\). The test
\(F_{165}(\sqrt{.0004q})>R\) gives \(J<.0004Q\) by (7).
Use the positive root of \(F_B(x)=R\) with the smaller \(B\)
as the upper bound on \(E\) in the displayed tests. For
\(J=0\) use exact rigidity directly. After row 0 repeat
without changing \(P,L,U\). After rows 1 through 4 set
\(P=3.03c^2 E^2\) with the upper bound and multiply both
endpoints by \(\sigma\).

At the final row \(E\sqrt U<.058\), so even using .070 the
[MO3 inversion bound](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
\(2f\sqrt{14}(.070)^2/(1-g^2/4)^{3/2}\) is below .015.
The radius-five windows remain inside since \(2v+6/H<.91\).
The sector exclusion gives degree of absolute value one as
in ACA3, and the common orientation gives a single regular
tie. Uniqueness passes through the preceding disks by nesting.
Now \(.96a>20900\), proving DPC2.

## DPC3. Two projections for each of two labels

Use the tilt of [CSX1](THREE_CELL_CROSSING_STRIPS.md#csx1-exits-on-crossing-lines)
for any locally finite perimeter partition and any fixed regular
frame \(c_i\) of pair distance one. On interface \(il\) its
ordinary density is \(1-(c_i-c_l)\cdot\nu_{il}\) for the inward
normal to \(i\). For any unit direction \(u\) with
\((c_i-c_l)\cdot u\ge c>0\) for both other labels \(l\),
the length of the set of lines parallel to \(u\) with an exit
from \(i\) in a disk is at most the ordinary tilt there divided
by \(2c\). This follows by slicing as in CSX1.

Let \(p,q\) be centers distance \(d\) apart, with the area
condition of DPC3. Choose \(n=c_i-c_j\) nearest in angle to
\(q-p\), and the perpendicular \(v\) with
\(c_i\cdot v=c_j\cdot v>c_k\cdot v\).
By interchanging the centers and \(i,j\) together if necessary,
\(q-p=d(\cos\theta\,n+\sin\theta\,v)\) with
\(0\le\theta\le30^\circ\). Consider
\[
 u_i=\cos\alpha\,n+\sin\alpha\,v,\qquad
 u_j=-\cos\beta\,n+\sin\beta\,v,
\]
with \(\alpha\in\{52^\circ,66^\circ\}\),
\(\beta\in\{22^\circ,38^\circ\}\). For each candidate
the exit estimate holds with \(c=\cos66^\circ\) or better.

### Choosing directions independently

Put \(t=.18d\). Project the \(i\)-part of \(B_t(p)\) normally
to each candidate \(u_i\), retaining lines with sections of
positive length. The product of projection lengths is at least
\(.23t^2\sin14^\circ\), since the map to the two line offsets
has determinant of absolute value \(\sin14^\circ\), and by
Fubini almost every point lies on retained lines.
Use the larger projection. Do the same for \(j\) in \(B_t(q)\),
where the angle is \(16^\circ\). Each retained family thus
has length at least \(t\sqrt{.23\sin14^\circ}\).

For every combination of directions, the intersection of any
such two lines lies strictly forward of both starting sections.
Indeed the coefficients of \(u_i,-u_j\) in \(q-p\), multiplied
by \(\sin(\alpha+\beta)\), are \(d\sin(\beta+\theta)\)
and \(d\sin(\alpha-\theta)\). Both are at least
\(d\sin22^\circ>2t\), and changing the starting points
perturbs each numerator by at most \(2t\).

The intersections are in both radius-\(1.22d\) disks.
Relative to \(p\) an intersection has perpendicular coordinate
to \(u_i\) at most \(t\) in magnitude. Its coordinate along
\(u_i\) has magnitude at most
\[
 d\,\frac{\sin68^\circ+.18+.18\cos74^\circ}{\sin74^\circ}
\]
by projecting onto the perpendicular to \(u_j\).
The same bound works relative to \(q\), since
\(\sin(\alpha-\theta)\le\sin66^\circ\). The Euclidean
norm bound follows, including the intervening segments by
convexity of the disks.

If tilt in either one of these larger disks were below
\[
             .034d<2\cos66^\circ\,t\sqrt{.23\sin14^\circ},
\]
both families would keep positive length after removing exit
lines and exceptional slices. The intersections then form a
set of positive area. Almost every intersection belongs to
\(i\) by slicing along the first family and to \(j\) by slicing
along the second, a contradiction. This proves the local test.

### A packing estimate at all scales

For a finite set with spacing at least \(d_0\), let \(d_p\)
be the nearest-neighbor distance of \(p\), infinite if alone.
For any \(C>0\),
\[
 \sum_{\substack{d_p<\infty\\|x-p|\le C d_p}}\frac1{d_p}
                 \le \frac{15(C^2+1/8)}{d_0}.                  \tag{8}
\]
To take account of how much of a packing disk lies close
to \(x\), set \(B^2=(C^2+1/8)d_0^2\) and use the convex
decreasing function
\[
 \psi(z)=
 \begin{cases}
  5/2-3z/2,&0\le z\le1,\\
  z^{-3/2},&z>1 .
 \end{cases}
\]
On each counted open disk \(B_{d_p/2}(p)\), the mean of
\(|x-y|^2/B^2\) is at most \(d_p^2/d_0^2\).
Jensen therefore bounds the mean of \(\psi\) from below by
\((d_0/d_p)^3\). The disks are disjoint, and the full planar
integral is \(\pi B^2\int_0^\infty\psi=15\pi B^2/4\).
This gives (8). No uniqueness of a nearest partner is needed.

## DPC4. The two clippings

Use [ACA4](THREE_CELL_ANGULAR_CANCELLATION.md#aca4-two-clipping-radii-at-a-contact)
through \(e=5\cdot10^{-9}\). In the added band take an ordinary
balanced planar maximizer with fixed-partition derivative
\(S'_r(A)\le S'_r(T)\). Keep the notation of ACA4 for the
clipped perimeter \(P\), mass error \(m\), \(P_*=3f/2\),
junction weight \(W\) through the clipping radius plus \(16h\),
and maximum \(Y\) of linear regret and tilt. Clip at a generic
radius between \(s\) and \(s+.01\). The second row is used
only after exclusion of all adjusted triple ties outside
\(B_{.14}\).

| \(s\) | Rim allowance \(z\) | Base \(b_0\) | Slack | Upper bound on \(Y\) |
| ---: | ---: | ---: | ---: | ---: |
| 6.2 | \(4\cdot10^{-9}\) | \(3\cdot10^{-8}\) | \(10^{-9}\) | \(2.2\cdot10^{-6}\) |
| 8.9 | 0 | \(6.3\cdot10^{-13}\) | \(5\cdot10^{-15}\) | \(4.2\cdot10^{-11}\) |

### Charging the junctions

Put \(d_0=20900e\) and \(\tau=.52\sqrt{d_0}<.0076\).
The DPC2 spacing applies in both rows in the indicated order.
For centers of norm above 6.15, disjoint radius-\(d_0/2\)
disks beyond 6.14 in row one give \(hW_{\rm rim}<4\cdot10^{-9}\)
by \(4(1.001)\exp(-6.14^2/2)/(\pi(20900)^2(5\cdot10^{-9}))\).
For a remaining center \(p\) take its nearest partner in the
full counted set if \(d_p\le2\tau\), or if \(|p|\le.1\)
and \(d_p\le.2\). Use the [SAH4 winner formula](THREE_CELL_SECTOR_ANCHORS.md)
from 200 with the following parameters.

| Maximum radius | Minimum radius in noise units | Log coefficient | Factors | Area fraction |
| ---: | ---: | ---: | ---: | ---: |
| .00274 | 3700 | 6.4 | .982, 1.018 | .23 |
| .036 | 3700 | .4 | .985, 1.015 | .23 |
| .0076 | 23000 | 6.4 | .952, 1.051 | .20 |

The first two rows cover both radius-\(.18d_p\) disks in
the two cases. The disk \(B_{1.22d_p}(p)\) lies inside the
clip and has density at least \(.88\rho(p)\). Indeed
\(6.15+1.22(2\tau)<6.20\) and \(.1+1.22(.2)<.35\).
Integrate (8) against Gaussian tilt and use the local DPC3
test. The total density of paired centers is at most
\[
               \frac{15(1.22^2+1/8)}{.88(.034)}Y/d_0
                                      <810Y/d_0 .
\]
There is at most one unpaired center within .1. For the others
use disjoint radius-\(\tau\) disks and the third row, as in
ACA4. The coefficient is bounded by
\(1/((\sqrt3/20-.0076)(.20)(.95)(.52)^2)<260\). Thus
\[
                       W\le f^2+z/h+1070Y/d_0.                 \tag{9}
\]

### From a contact to the centered simplex

Use radius 10400 in noise units in the preliminary packing
of ACA4. Since \(2(10400+32)<20900\) and
\(.99(6f(10400)-661)>23900\), we have \(hW<.48/23900\).
The interior perimeter is below .61 as in
[STX3](THREE_CELL_SIGNED_TRANSFERS.md#stx3-interactions-at-every-separated-junction).
Keep its same-tag terms and six incident cross terms on the
arclength squares of side \(16h\). DPC2 and the continuations
of ACA4 give regularity and enough length, including at the
rim. With \(0<\kappa=(3f^3-C_*/h)/f^2<.49\) as there,
\[
 P-P_*+12m^2\le
 \epsilon=b_0+\kappa h(W-f^2)+1000h^2W .
\]
Indeed with \(u_s=\exp(-s^2/2)\), the seam, mass and multiplier
cost \((s+.01)u_s+24u_s^2+.61(10000g^2+10^{-55})\) fits
below \(b_0\) by the displayed slack, and \(h>4.99\cdot10^{-9}\).

With \(D,L,y\) the clipped Hermite deficit, regret and traceless
norm, [CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and ACA4 give
\(0\le D\le200\epsilon/11,\ L\le14D,\ D=(2P_*-L)L-y^2\).
Use the same translated support bound for \(ty<.08\),
\(L\ge(t-.09t^2)y^2-.08(2f)u_s\). In each of the tests below
the error divided by \(t-.09t^2\) is below \(.01\epsilon\),
using the slack in row two and \(b_0-.49gf^2\) in row one.
Use \(y^2\le2P_* L\) for the domain checks and
\(\epsilon\le b_0+(.49+1000g)(.48)/23900\).

| Input upper bound on \(L\) | \(t\) | Lower bound on \(D+.01\epsilon\) | Upper bound on \(Y\) |
| ---: | ---: | ---: | ---: |
| \(14D\) | 1.4 | \(.37L\) | \(51\epsilon\) |
| \(51\epsilon\) | 3.1 | \(.74L\) | \(26\epsilon\) |
| \(26\epsilon\) | 4.45 | \(.81L\) | \(24\epsilon\) |

Substituting (9) gives
\[
 (1-24(.49+1000g)1070/20900)Y
          \le24(b_0+1000g^2 f^2+(.49+1000g)z).
\]
The coefficient subtracted from one is below .61.
This proves the two bounds on \(Y\) when the rows are available.

In the first frame the actual regret is below \(2.23\cdot10^{-6}\)
by the ACA4 tail allowance \(3\cdot10^{-8}\). Thus the
[MR2 depth tests](THREE_CELL_RATIO_REGRET.md#from-the-first-regret-bound-to-three-proper-arms)
apply through their label omission conclusion since \(e\le10^{-8}\)
and regret is below \(4.2\cdot10^{-6}\). As in ACA4 this uses
maximality and the unconditional PRJ2 prices, without the
two-step hypothesis or the subsequent receiver count.
All adjusted triple ties therefore lie within .14, justifying
the second row.

In the second frame the weight aside from the possible survivor
is at most \(1070Y/(20900h)<\rho((.1,0))\). The ACA4 winner
tests at .03 and .04 still give the gaps .08 on \(B_1\) and
.136 on \(B_{4.51}\). The [STT2 covering](THREE_CELL_SEPARATED_TRIPLE_TIES.md)
gives existence inside \(B_{.1}\), and there is no further tie.
At radius \(10^{-6}\ge100e\) use the slope .51 from 62 for
area fraction above .036. Thus the projection length exceeds
\(.018\cdot10^{-6}>2Y/.14\) and
\(\sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.000059\).
As in ACA4 the [SRB5 strip](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip)
puts the junction within .00007. Hence
[FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) gives the centered simplex.

The [rightmost contact argument AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
and [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
exclude strict and equality failures outside the orbit in every
admissible dimension. Here \(g^2/2=5\cdot10^{-17}\).
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply with no uniform power width claimed up to one.

## Checks and limitations

Run with assertions enabled and python-flint installed

    python3 check_three_cell_double_projection.py
    python3 check_three_cell_signed_cut_moment.py
    python3 check_three_cell_angular_cancellation.py
    python3 check_three_cell_ratio_regret.py

The [directed arithmetic](check_three_cell_double_projection.py)
checks the scalar margins, all four recuts, the packing
coefficients and both clipping tests. These are internal checks.
The geometric and analytic arguments still require mathematical
review.

The [remaining unrestricted interval](THREE_CELL_COVERAGE.md)
is \((.9335,1-5\cdot10^{-17})\). Formula (3) controls flat
crossings once the spectator is absent. The first cut still
needs the full three-label estimates in (6), and the weighted
comparison (7) still charges changed area on the recuts.
Extending the circular cancellation to arbitrary compact
changes of a tripod remains open.
