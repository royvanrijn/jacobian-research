# Repeated circle selection and joint control of the recut motion

Let \(e=\sqrt{2(1-r)},\ h=\sqrt{1-r^2},\ f=\phi(0)\), with
\(\phi,\rho\) the standard scalar and planar Gaussian densities.
Set
\[
        g=2\cdot10^{-8},\qquad a=18100,\qquad b=32800.
\]

* **RCS1.** At any adjusted triple tie in \(B_{6.3}\) of an
  ordinary balanced planar three-cell maximizer, for \(0<e\le g\),
  there is a tripod fit with \(H\in[a,b]\) in noise units,
  vertex offset below \(.30H\) and positive mixed integral below
  .215.
* **RCS2.** All these ties are regular and separated by more
  than \(17300e\). No derivative or network hypothesis is needed.
* **RCS3.** For \(10^{-8}<e\le g\), a maximizer as above with
  fixed-partition derivative at most that of the tripod has
  exactly one adjusted triple tie. It lies within .00007 of
  the origin.
* **RCS4.** For every \(d\ge2\) and
  \[
                          1-2\cdot10^{-16}\le r<1
  \]
  the regular three-cell simplex cylinder uniquely maximizes
  balanced Gaussian noise stability over ordinary measurable
  partitions, up to orthogonal transformations, permutations
  and null sets. The balanced low-influence voting bound holds
  at every fixed rate in this interval.

Three changes are useful beyond the particular parameters.
A four-jump comparison pays for a new search with the **same**
jump limit, so an outer circle need not already allow a reduction
to three. In the recuts the intercepts responsible for rotation
cannot simultaneously give the worst transverse translation.
Finally the same-tag perimeter comparison can integrate the
squared arclength lag before estimating the loss in Gaussian
density. This last change reduces the coefficient of \(h^2\)
from 10000 to 22 in the two clippings.

## RCS1. Shortening the search with the same jump limit

Use the construction of [DPC1](THREE_CELL_DOUBLE_PROJECTION.md#dpc1-spend-the-confidence-loss-only-on-candidate-circles)
about the tie \(p\) in coordinates \(p+ex\), with \(R=14b+1000\).
Use \(K(q)\) for the ordered unit cut touching the radius-\(q\)
disk, \(M(q)\) for the smoothed circular energy normalized by
\(2f\), and \(\delta(q)=M(q)-3+300/q\). All posterior lower
bounds use the unconditional [PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region)
price span below \(.285h\), verified also below. A winning
label has probability above .331.

### Two ranges of comparison radii

Through \(7b+1000\) the DPC1 comparisons apply with the new
\(g\), since \(g(7b+1100)<.0062\). The proof of the lower cut
from [SAH2](THREE_CELL_SECTOR_ANCHORS.md#sah2-selecting-the-comparison-disk)
uses factors .993 and 1.007 at physical radii below .0004,
then .96 and 1.041. The [winner area argument](THREE_CELL_SECTOR_ESCAPE.md#a-density-estimate-from-radial-cuts)
uses the ratio of the Gaussian midpoint density to its value
at the center. For radii from \(7b\) through \(R\) take
.942 and 1.062 by the log bound \(6.4g(R+40)+.0001\), keeping
the factor \(\exp(.0001|z|)\) in the upper displacement tail.
The slope from 200 gives square root area greater than \(.48q\)
in noise units, and the same-label flux exceeds \(.19q\).
The competing estimate for mean length below \(.04q\) has
coefficient
\[
       .001+1.062(3(.04)+2\pi(1+20/(7b))(.009))<.19 .
\]
Thus the same mean length, circular energy and lower cut
bounds hold throughout. In particular
\[
 K(q)\ge6fq-660,\quad
 \delta(q)\ge0\ (q\ge b),\qquad
 \delta(q)\ge1-2\gamma
\]
in the last case for a trace with more than three runs at
clock confidence \(1-\gamma\).

For \(2900\le q\le R\) the relative weight error through
displacement 32 is below \(6.6eq<.061\). In the averaged
constant fills of [ACA2 (3)](THREE_CELL_ANGULAR_CANCELLATION.md#aca2-selecting-the-comparison-circle)
use \(\cosh(.061)<1.002\) and mass coefficient \(.65\).
The upper bound is
\[
 \frac{K(q)}q\le
 \frac{1.002(2f)(4\pi/3)+.65\pi gR-6.4g(3fR-660)+10^{-99}}
      {1-6.4g(R+16)}<3.505 .
\]
The bound increases with the scale and the radius by direct
differentiation. Through \(7b+1000\) retain 3.45 using
1.001 and .63. The tails beyond 20 and 32 still fit by
the DPC1 Rayleigh bounds.

As in DPC1 (1), use \(N(q)\) for the sum of the two exterior
errors before replacing the clocks on the circle by a trace.
The disk mismatch and variation coefficients are 8.5 and
4.4. Thus \(\int_b^L N\le5.3L\) through \(14b\), since
\(1.001^2(f(8.5)+4.4/4)<5.3\). On circles with \(M<5\)
the extra trace cost is at most \(1.001 f(1.2)(2f)5/\gamma\).
In particular use these simultaneous choices for the exterior
mismatch \(T\).

| Jump limit | \(\gamma\) | Limit on \(N\) | Limit on \(T\) |
| ---: | ---: | ---: | ---: |
| 4 | .0025 | 960 | 1750 |
| 3 | .02 | 550 | 650 |
| 3 | .15 | 118 | 132 |

### Repetition and descent

Put \(l=3.88b,\ m=7b,\ u=14b,\ w=1.26b\).
For a trace with at least five jumps the variation is at least
\(5(1-2(.0025))=4.975\). On \([l,u]\) we have
\[
   \int_l^u\delta \le1.4u+2000
                     <1.974(u-l-5.3u/960).
\]
Here use SAH2 (4) at the endpoints with \(K(u+40)/(2f)<4.4u\).
Some \(q\) passes the first row with \(\delta<1.974\).

The [PSC2 four-jump filling](THREE_CELL_PAIRED_SECTOR_CHANGES.md#finding-the-first-trace)
has length at most \(3.465q\), with unweighted cost bounded
by \(2f(3.465q+80)+3501<2.85q\). In ACA2 (3) the coefficient
of \(eq^2\) in the additional cut cost can be taken to be 35,
since
\[
 \frac{(6.6+6.4(1+16/l))2.85+.65\pi-6.4(3f-660/l)}
 {1-6.4g(R+16)}<35.
\]
Thus, for \(b\le t\le q-40\), SAH2 (6) gives
\[
 \int_t^{q-40}\delta\le
 C(q,t)=.465q+80+(3501+35gq^2)/(2f)+1600+300\log(q/t).
\]
The two tests are
\[
 \begin{array}{ll}
 C(q,l)<1.974(q-l-200-5.3q/960), &m\le q\le u,\\
 C(q,w)<.96(q-w-200-5.3q/550), &l\le q\le m .
 \end{array}                                                     \tag{1}
\]
The differences are convex by \(70g/(2f)>300/l^2\), so use
the endpoints. Whenever \(q>m\), the first test supplies
another first-row circle in \([l,q-50]\). Repeat. The radius
decreases by at least 50 and stays above \(l\), so this
terminates with \(q_1\le m\). The second test now gives a
second-row circle \(q_2\in[w,q_1-50]\) with \(\delta<.96\).
This use of the first row avoids extrapolating the second
test to the outer endpoint, where it fails.

Through \(m\) we can apply the proof of
[SCM2 (8)](THREE_CELL_SIGNED_CUT_MOMENT.md#integrate-before-bounding-the-jump-angles)
with \(g\) in the increasing upper bound. All its radii,
including the extra 60 units for smoothing, are in the inner
range with the 3.45 bound. The physical radius, the .041
Taylor estimate, the .038 average length starting at 4000,
the peak test \(127/4000<.05\), and the integrated mismatch
coefficient 74 still fit. Keep \(31g(4000)^2\) in its \(H(q)\).
Let \(B(q,T)\) denote that right side minus 830, as in DPC1.
Use
\[
 \begin{split}
 B(m,650)+1600+300\log(m/w)
                  &<.96(2b-w-200-5.3(2b)/550),\\
 B(2b+50,650)+1600+300\log((2b+50)/b)
                  &<.70(w-b-200-5.3w/118).
 \end{split}
\]
If \(q_2>2b+50\) replace it on \([w,2b]\) by the first
inequality. Use the second on \([b+100,w-60]\) to find
\(q_3\) with the last row. At every selection the strict
bound on \(\delta\) implies \(M<5\) before charging the trace.
Now \(K(q_3)/(2f)\le3q_3+B(w,132)<3q_3+635\).

### The fitted disk

Apply [SRB1](THREE_CELL_SHARED_RADIAL_BUDGET.md#srb1-two-radial-steps-in-one-angular-form)
and the two choices of marks of PSC2 as in DPC1. The checks are
\[
 \begin{split}
 K_0&=1.011(2f(635)+661+450\log((b+20)/(a-20))),\\
 M_0&=(1+40/a)^2(6f+K_0/(b-a)),\\
 D&=(1+106/(a-20))(2.003M_0-1.003(6f-2\cdot10^{-12}))
                  +10^{-27}-6f<.238.
 \end{split}
\]
Indeed \(1.011(1-187/(a-20))>1\), and deficient slices use
700 and 350 since \(.999(.04(a-20)-9)-8f>700,\ 4f/700<.003\).
The two-shell mismatch is below 1.47. In ACA2 retain \(D_0\)
with the present parameters, since \(2(1.26)(1.47)+1<8\).
Test the norm of the jump sum at .64, then the minimizing
vertex at .30. We have
\[
 D_0+1.5(6.31)gb(.64)<.64^2/6,\qquad
 D_0+6(6.31)gb(.30)<.75(.30)^2 .
\]
As \(1.64<2\cos(.60)\), the gaps exceed 1.20 and are below
\(\pi\), so the minimizing vertex is interior. The second marks
have available lengths above \(1.20a-240>21400\), giving local
mismatch below \(48(1.47)/21400<.0035\). The same mark charge
fits, and both vertex tests apply again. The shell sweeps
lie within seven units of their jumps. With
\(u_0=\sqrt{.238/1.4}\) and
\(d=1.005 f\sqrt{3/2}(.30)/\sqrt{1-.30^2}\), the derivative
test of [PSC2 (5)](THREE_CELL_PAIRED_SECTOR_CHANGES.md#the-two-shells)
gives \(I_+\le u_0^2/2+2u_0d+.0035^2+10^{-27}<.215\).
This proves RCS1.

## RCS2. Retaining the dependence of rotation on all three sections

### Entering the small-cut range

Use the signed estimate [SSP2 (4)](THREE_CELL_SIGNED_SPLICE.md#ssp2-separate-the-signed-drift-before-comparing-cuts)
for the current tripod splice. Its fitted vertex has physical
norm below \(6.3+2bg<6.31\), since the offset from \(p\)
at each stage is less than two initial radii. Write \(H\)
for agreement radius, \(Q=qH\) for support radius about the
fitted vertex, \(J\) for ordered relative cut and \(E=\sqrt{J/H}\).
Let \(P\) bound \(4.04I_+\) through displacement 11.

For \(1300\le Q\le50000\) we use a preliminary comparison
that only needs to hold if \(z=\sqrt{J/Q}\ge.02\):
\[
       (.99-BeQ)J\le P+10^{-14},\qquad
       B=1100\ \text{or }1040\text{ if }Q\ge20000.                  \tag{2}
\]
Indeed the anchor proof in [TSA1](THREE_CELL_TWO_SIDED_ANCHORS.md#moving-the-anchor-with-the-cut)
with the DPC2 margins works up to \(z^2=.02\).
In the SSP3 signed loss and gain argument take the minimum
of \(V_*\) and \(U_*\) since the positive part being integrated
is bounded by \(F\) itself. For the residual area term use the
unconditional coefficients \(3.2,165\). With \(N,P_1\) denoting
the SSP3 loss and gain bounds, check
\[
  5.05(.74P_1+.26N)+.60P_1+121/Q+.061(3.2+165z)< Bz .
\]
Compare right endpoints on the left with left endpoints on
the right, on mesh .0001 from .02 through .1415 at the two
minimum \(Q\)'s. For \(z^2\ge .02\) simply use area \(\pi Q^2\)
for both net and total change and unit score diameter:
\(5.72\pi/.02+121/(.14Q)<B\). Thus (2) also covers large
changes. This avoids assuming smallness in order to invoke
the sharper signed estimate.

### The pin and the cost of choosing a section

Keep the notation and geometry of [DPC2](THREE_CELL_DOUBLE_PROJECTION.md#geometry-and-simultaneous-verification).
For each of three ray frames choose a forward section between
\(lH,uH\). Put \(c_i\) for the corresponding line height divided
by \(H\) here, and \(s_i\) for its section divided by \(H\).
Use the smoothed half threshold of DPC2. Its slope in (2) of
that proof can be taken to be .30, by
\(\phi(.58)-.15\phi(1)>.30\) and \(.7\phi(.7)-.075f>.15\).
For a mismatch of length \(X\) the very same integral gives
\(W\ge .30X^2\) through one and \(W\ge.30(2X-1)\) thereafter.
Hence
\[
                 X\le\sqrt{W/.30}+W/.60.
\]
Use the two lag directions as there. If \(DH\) is the retained
length lower bound and \(k_0 E\) the slope limit, the averaged
mismatch on the selected cut can be taken below \(cE\), where
\[
     c=\sqrt{6.67/D}+c_0+3.34E/D,\qquad c_0\ge2f k_0 .              \tag{3}
\]
The case \(J=0\) uses exact rigidity.

On the first cut apply [BCW1–BCW2](THREE_CELL_BINARY_WINDOWS.md)
with window half-width \(3wH\), where \(w\) bounds sector error
in units of \(H\). The forward interval with 11 extra units
on both sides and this whole window are observed, as checked
below. Select the two full errors below \(50E<1\), losing
at most \(20H/50^2\), and the extended binary error below
\(\min(.15,24E)\) as in BCW2. The threshold error from the
full center is at most \((25+12.1)E<45E\). With the right pin
and its \(.001H\) exclusion this gives \(|c_i|\le CE\) and
\[
 \begin{split}
 C&=4.68\sqrt{q-l}+17.3E+(\sqrt{6250}+10000E+45)/H,\\
 D&=u-l-.0144-134E^2,\qquad (k_0,c_0)=(6.6,5.3).
 \end{split}
\]
For each subsequent cut use DPC2 (4)–(5) on the full binary
sections, with
\[
 \begin{split}
 C&=\sqrt{(q-l)/.38}+3.2E+(\sqrt{2700}+1100E+6.1)/H,\\
 D&=u-l-.022-134E^2,\qquad (k_0,c_0)=(3.75,3).
 \end{split}
\]
In each instance \(C/l<k_0\), so the three choices are
independent. Their flat crossing product gives
\(4.04I'_+\le3.03c^2 E^2\).

### A bound in the new forward direction

In units of \(H\) put \(o\) for the new vertex relative to
the old one. Write \(\tau_i,n_i\) for the old rays and
their quarter turns. As in [TRF (8)](THREE_CELL_TRANSVERSE_REFITTING.md#a-smaller-comparison-from-three-independent-cuts)
the slope is \(k=\sum c_i/\sum s_i\), and
\((n_i-k\tau_i)\cdot o=c_i-ks_i\).
The new rays \(\tau'_i=(\tau_i+kn_i)/\sqrt{1+k^2}\)
therefore satisfy
\[
 |\tau'_i\cdot o|\le
 (|c_j-c_m|+|k|(u-l))/\sqrt3,\qquad\{i,j,m\}=\{1,2,3\}.
\]
Indeed subtract the other two intercept equations. For a point
of norm at most the cap radius \(b_0\), its forward projection
changes by at most
\[
           CE\max\{R_0,\,2/\sqrt3+R_0/3\},\qquad
           R_0=\frac{b_0+(u-l)/\sqrt3}{l}.                      \tag{4}
\]
To see this, \(|\tau_i'-\tau_i|\le |k|\). The resulting bound
is \(|c_j-c_m|/\sqrt3+(R_0/3)|\sum c_i|\), convex on the
cube of heights. At a vertex where the two indicated signs
are opposite the sum has magnitude \(CE\), and where they
agree their difference vanishes. This proves (4) without
requiring the maximizing rotation and translation to occur
at the same heights.

### Simultaneous checks

Use the following rows. The last column is the observation
radius about \(p\) divided by \(H\). As in DPC2, \(v\) bounds
the vertex offset from \(p\) and \(t\) is the winner test
radius, both divided by \(H\).

| Row | \(q\) | \(w\) | \(v\) | \(t\) | Observation |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 1.30 | .155 | .18 | .036 | .96 |
| 1 | 1.18 | .121 | .14 | .026 | .96 |
| 2 | .883/.45 | .124 | .144 | .03 | .96 |
| 3 | .852/.45 | .10 | .116 | .032 | .96 |
| 4 | .856/.42 | .10 | .116 | .049 | .95 |
| 5 | .846/.42 | .19 | .22 | .09 | .91 |

The first two rows use the same splice, first with the RCS1
offset and then with row 0's improved offset. From row 1
onward take new agreement radius \(\sigma H\), vertex motion
at most \(dH\) and next binary sections from \(k_1\sigma H\).

| Row | \(l\) | \(u\) | \(b_0\) | \(\sigma\) | \(d\) | \(k_1\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | .594 | .725 | .777 | .45 | .106 | .56 |
| 2 | .60 | .77 | .802 | .45 | .05 | .53 |
| 3 | .55 | .79 | .826 | .42 | .03 | .53 |
| 4 | .55 | .79 | .826 | .42 | .02 | .53 |

Divide the original interval into 147 intervals \([L,U]\)
of length 100, starting at \(a\). Begin with \(P=4.04(.215)\).
At each row \(1300<qL\le qU<50000\). With \(B\) from (2) and
\(A=12.3\) or \(11.5\) for \(qL\ge20000\), check
\[
  (.99-BgUq)(.0004q)>(P+10^{-14})/L .
\]
By (2) this gives \(J<.0004Q\). Use the positive root in \(x\)
of
\[
   (.99-490gUq)x^2-AgUq^{3/2}x=(P+10^{-14})/L
\]
as the upper bound for \(E\) by SSP3. Use \(H=L\) in
denominators. The two negative projection tests of DPC2 with
these rows are unchanged:
\[
 \begin{split}
 \frac{145E}{\sqrt qL}+\frac{1500E^2}{qL}
 +4.68\sqrt{.511q}\,E+17.3E^2+2.5\sqrt{.00008/L}+.0008
 &<w\sqrt3/2-t,\\
 2t(12500/L+7)E^2+4\sqrt{40t}\,E/L&<\alpha t^2 .
 \end{split}
\]
Here \(tL>55\), with \(\alpha=.008\) below 80 and
\((.51(1-62/(tL)))^2\) thereafter. These winner radii
are below .0004 physically. Also
\((w\sqrt3/2-t)L>1,\ 2t<w,\ 2w/\sqrt3<v\).
Observation plus \(t\) is at most one. These are precisely
the conditions used in [PSC3](THREE_CELL_PAIRED_SECTOR_CHANGES.md#psc3-sector-exclusion-from-a-single-negative-projection)
with the DPC2 exceptional lengths. All observed ties lie
within \(2vH\) of \(p\).

On rows 1–4 the TSA3 motion estimate gives
\[
 \sqrt{2(1+(u-l)^2/(4l^2))}<1.46,\qquad 1.46CE<d.
\]
Check \(b_0+v+11/L\) below the observation radius,
\(l-v>\sigma,\ 2v<.91\sigma\), and
\[
 \min\{l-11/L,\sqrt{(b_0-11/L)^2-u^2}\}>
      \max\{w,d+k_0 E\},\qquad
 k_1\sigma>w+CE\max\{R_0,2/\sqrt3+R_0/3\}.
\]
The first set of inequalities ensures containment, nesting,
forward flat crossings and zero mismatch on circular crossings.
By (4) the last test makes every point of the retained actual
part on the new forward sections lie beyond the old spectator
sector by more than \(w\). Outside that part the new tripod
is already binary there. The next selection interval has at
least 14 units to spare on its left. For BCW1 in row 1 also
check \(\sqrt{(u+11/L)^2+(3w)^2}+v<.96\).
After each cut put \(P=3.03c^2 E^2\) and scale \(L,U\) by
\(\sigma\), using support radius \((b_0+d)H\).

The terminal bound is \(E\sqrt U<.070\). The observation
windows fit since \(2v+6/L<.91\) and the lowest linear label
is excluded on the boundary by \((.91-v)\sqrt3/2>w\).
At every adjusted tie the [MO3 inversion estimate](THREE_CELL_MOMENT_ORIENTATION.md#the-final-disk)
is bounded by \(2f\sqrt{14}(.070)^2/(1-g^2/4)^{3/2}<.015\).
The orientation is common and regular by MO1, so absolute
degree one gives exactly one tie. Nesting passes uniqueness
to the first observation disk. Since \(.96a>17300\), this
proves RCS2.

## RCS3. Integrating the arclength loss

Take \(10^{-8}<e\le g\) and a balanced planar maximizer with
\(S'_r(A)\le S'_r(T)\) for fixed partitions, \(T\) the centered
tripod. Use [DPC4](THREE_CELL_DOUBLE_PROJECTION.md#dpc4-the-two-clippings)
with the following parameters. Clip to one exterior label at
a generic radius in \((s,s+.01)\). Count genuine junctions
up to the clipping radius plus \(16h\), with total density
\(W\). Let \(P_0,P\) be the original interior and clipped
perimeters, \(P_*=3f/2\), \(m\) the Euclidean mass error and
\(Y\) the larger of the clipped linear regret and tilt in
its fitted frame.

| \(s\) | Rim \(z\) | Base \(b_0\) | Slack | Bound on \(Y\) |
| ---: | ---: | ---: | ---: | ---: |
| 6.2 | \(4\cdot10^{-9}\) | \(3\cdot10^{-8}\) | \(10^{-9}\) | \(3.7\cdot10^{-6}\) |
| 8.9 | 0 | \(1.5\cdot10^{-14}\) | \(2\cdot10^{-15}\) | \(10^{-11}\) |

As in DPC4, the second clipping is used **only after** the
first excludes all adjusted triple ties outside \(B_{.14}\).
The paths continue to generic radii in \((6.25,6.3)\) and
\((8.95,9)\) respectively. Spacing \(d_0=17300e\) and regularity
at all counted junctions follow from RCS2 in this order.

### The two kinds of surface terms

In [STT2 (2)](THREE_CELL_SEPARATED_TRIPLE_TIES.md#from-separation-to-a-single-junction-at-a-contact)
keep the same symmetric set of ordered same-tag pairs, at least
one point inside the clip and intrinsic distance \(h|t|\)
with \(|t|\le16\). Both endpoints have norm below nine.
The short-loop exclusion remains valid: the [PF1](THREE_CELL_PRINCIPAL_FACES.md#full-perimeter-including-cycles)
test with radius 16 gives length above \(3.21h/\sqrt r\) and
Bessel argument in \([.26,27]\) for a loop of length at most
\(32h\). Both endpoint values from [KC7](THREE_CELL_CURVATURE_SHORT_INTERFACE_EXCLUSION.md)
exceed \(1.0001>\exp(256(1-r)/(2(1+r)))\). A return to a
regular junction would repeat a tag. Thus the arclength rows
are available except for actual ends, and no artificial end
is reached from inside the clip.

In the normalization \(h/(2f)\), the [NI1 density](THREE_CELL_NETWORK_INTERACTIONS.md#a-row-estimate-using-both-incident-cells)
per pair of arclengths is
\[
 \frac f h\sqrt{\rho(x)\rho(y)}
 \exp\left(-\frac{r|x-y|^2}{2h^2}
       -\frac{h^2(|x|^2+|y|^2)}{4(1+r)^2}\right).
\]
The ratio of the arithmetic to geometric mean of the densities
is \(\cosh((|x|^2-|y|^2)/4)\le\exp(81h^2t^2/8)\).
Replacing the chord by arclength therefore gives a lower
bound with arithmetic mean and row density
\[
             \phi(t)\left(1-\frac{81h^2}{2(1+r)^2}
                                  -\frac{81h^2t^2}{8}\right).
\]
The factor is positive on the retained range. By symmetry use
the first density and keep the first points inside the clip.
The full second moment of \(\phi\) is one, so truncation
and integration cost at most \(10^{-55}+22h^2\). At an end
subtract at most the unmodified Gaussian tail. Integrating
over distance to the end as in [RTR4](THREE_CELL_RADIAL_TRACE.md#rtr4-charging-actual-ends-at-a-right-contact)
gives the lower bound
\[
         (1-22h^2-10^{-55})P_0-3fh\exp(256h)W .                   \tag{5}
\]
The nearest path to the endpoint is only used along the
given arclength parametrization. The argument allows arbitrary
additional components.

Keep also all six different-tag interactions on the squares
of side \(16h\) at each counted junction. These are disjoint
by spacing, and their lower bound in [STX3](THREE_CELL_SIGNED_TRANSFERS.md#stx3-interactions-at-every-separated-junction)
uses the same radius nine. In particular with the reference
cross term \(C_*\) there, \(0<\kappa=(3f^3-C_*/h)/f^2<.49\).
For a preliminary bound pack the disks of radius 8600 in
noise units: \(2(8600+32)<17300\) and
\(.99(6f(8600)-661)>19600\), giving \(hW<.48/19600\) from
the three-ray bound. Consequently \(P_0<.61\) by (5) and
[OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md#an-unoriented-surface-bound-from-stability).
With \(u_s=\exp(-s^2/2)\) the seam, mass and multiplier loss
\[
              (s+.01)u_s+24u_s^2+.61(22g^2+10^{-55})
\]
fits below \(b_0\) by the displayed slack. Thus
\[
 P-P_*+12m^2\le
 \epsilon=b_0+\kappa h(W-f^2)+1000h^2W .
\]
Indeed \(3f(256)\exp(256g)+300(C_*/h)/f^2<999\), and
\(h>9.99\cdot10^{-9}\) covers the STX3 reference tail.

### Packing and regret

Use [DPC3 (8)](THREE_CELL_DOUBLE_PROJECTION.md#a-packing-estimate-at-all-scales)
and the same division into nearest partners and unpaired
centers with \(\tau=.56\sqrt{d_0}<.0105\).
For centers outside 6.15 the first-row rim cost in \(hW\)
is bounded by \(4(1.002)\exp(-6.14^2/2)/(\pi(17300)^2\,10^{-8})\).
Use the following rows of the SAH4 winner area calculation
with the slope starting at 200.

| Radius at most | Minimum radius in noise units | Log coefficient | Factors | Area fraction |
| ---: | ---: | ---: | ---: | ---: |
| .0038 | 3100 | 6.4 | .975, 1.025 | .23 |
| .036 | 3100 | .4 | .985, 1.015 | .23 |
| .0105 | 16000 | 6.4 | .934, 1.070 | .21 |

For paired centers with nearest distance \(d\le2\tau\),
or norm at most .1 and \(d\le.2\), the two radius-\(.18d\)
disks are covered by the first two rows. The radius-\(1.22d\)
disk at the charged center lies inside the clip with density
ratio above .84. The paired coefficient is below
\(15(1.22^2+1/8)/(.84(.034))<850\). At most one unpaired
center has norm at most .1. For the other unpaired centers
the disjoint radius-\(\tau\) disks in row three give coefficient
at most \(1/((\sqrt3/20-.0105)(.20)(.93)(.56)^2)<228\).
Hence
\[
                        W\le f^2+z/h+1078Y/d_0 .
\]

With \(D,L,y\) the clipped Hermite deficit, regret and traceless
norm, [CN1](THREE_CELL_CONDITIONAL_NORMALS.md) and
[ACA4](THREE_CELL_ANGULAR_CANCELLATION.md#aca4-two-clipping-radii-at-a-contact)
give \(0\le D\le200\epsilon/11,\ L\le14D,\ Y\le L+\epsilon\)
and \(D=(2P_*-L)L-y^2\). Apply
\(L\ge(t-.09t^2)y^2-.08(2f)u_s\) successively as follows.

| Input bound on \(L\) | \(t\) | Lower bound on \(D+.01\epsilon\) | Bound on \(Y\) |
| ---: | ---: | ---: | ---: |
| \(14D\) | 1.17 | \(.23L\) | \(81\epsilon\) |
| \(81\epsilon\) | 2.2 | \(.61L\) | \(32\epsilon\) |
| \(32\epsilon\) | 3.5 | \(.77L\) | \(25\epsilon\) |
| \(25\epsilon\) | 4.15 | \(.80L\) | \(24\epsilon\) |

For \(ty<.08\) use \(y^2\le2P_* L\) and
\(\epsilon\le b_0+(.49+1000g)(.48)/19600\).
For the additive error divided by \(t-.09t^2\), use the
lower bound \(b_0-.49gf^2\) in the first clipping and the
slack in the second as in DPC4. Thus
\[
 (1-24(.49+1000g)1078/17300)Y
          \le24(b_0+1000g^2 f^2+(.49+1000g)z).
\]
The coefficient subtracted from one is below .74. This proves
the stated bounds whenever each clipping is available.

### Excluding exterior ties and locating the survivor

In the first frame the original regret is below \(4.1\cdot10^{-6}\)
after adding the tail \((6.2+1/6.2)\exp(-6.2^2/2)<3\cdot10^{-8}\).
Extend just the [MR2 depth argument](THREE_CELL_RATIO_REGRET.md#from-the-first-regret-bound-to-three-proper-arms)
through omission of a label. At winners of norm through 3.29
we already have area above 100 at radius 62 by the RCS1
small-radius calculation, hence also at 5000. The conditional
Gaussian exponent error \(10^{-6}\) through displacement five
and upper allowance \(.0001|z|\) still fit. For the deleted
initial interval of the radial integral use
\[
           1.36(5000g+.0000015(.2))<.00014 .
\]
In each of the ten MR2 rows \((R,b',d)\) put
\(w=(R+b'/2)b',\ q=1.5w\). The check is
\[
 \left(\frac{1.36b'(1-\exp(-q))/q-.00014
        -.3\sqrt\pi(b')^2\exp((w+.000001)/2)}{6(.411)}\right)^2
 (d-b')\rho((R,0))>4.1\cdot10^{-6}.
\]
The numerator is positive. Thus the original ten depth
ceilings hold. The pure radius-1.43 balls still propagate by
[AS (2)](THREE_CELL_AXIS_SEPARATION.md#pure-balls-on-three-directions),
since \(f(1.43-1/1.43)-6g^2-160g^3>.285\) and PRJ2 bounds
the price span by \(.285h\). Wedge deletion by
[ILC1](THREE_CELL_INTERNAL_CUT.md) applies exactly as in MR2:
\(3.29r-2>1\) and \(.14r-3h>.139\), with angular deviation
below .01. Each \(3h\) ball about \(rx\) for \(|x|\ge.14\)
omits a label. Its posterior is at most \(\exp(-9/2)\).
This excludes every adjusted triple tie there, without invoking
a two-step inequality. The second clipping is now justified.

In the second frame the weight apart from a possible survivor
is at most \(1078Y/(17300h)<\rho((.1,0))\). The winner tests
at radii .03 and .04 of DPC4 remain valid with area fraction
.10, yielding gaps below .08 on \(B_1\) and .136 on \(B_{4.51}\).
The first gap gives existence inside \(B_{.1}\) by the
[STT2 covering argument](THREE_CELL_SEPARATED_TRIPLE_TIES.md#existence-and-escape).
The pairing estimate leaves at most one there and the second
gap together with the first excludes any further tie out to
.14. For the survivor use radius \(2\cdot10^{-6}\ge100e\),
giving area fraction above .036 by the .51 slope from 62.
The projection length exceeds \(.036\cdot10^{-6}>2Y/.14\).
In the [SRB5 strip argument](THREE_CELL_SHARED_RADIAL_BUDGET.md#using-the-distribution-of-gaps-on-a-strip)
use length .000058, since
\[
  \sqrt{2Y}(\sqrt{8.01}+\sqrt{2.33})<.000058,\qquad
                 .000058+.000002<.0000605 .
\]
This excludes a gap of .0000605 at the junction, putting it
within \(2(.0000605)/\sqrt3<.00007\) of zero. This proves RCS3.

## RCS4. Unrestricted interval

By [FR2](THREE_CELL_FINITE_ARM_RIGIDITY.md) the contact
maximizer is the centered simplex. The rightmost contact
argument [AC6](THREE_CELL_CONTACT_CORRELATION_ANCHORS.md)
starts from [DPC4](THREE_CELL_DOUBLE_PROJECTION.md) through
\(e=10^{-8}\). RCS3 excludes both strict and equality failures
outside the orbit in the added band. For three cells in
dimension \(d\ge2\) and \(0<r<1\), [Heilman–Tarter, Theorem 1.9](https://arxiv.org/pdf/2011.05583)
reduces every maximizer to a planar one after rotation and
null changes. Since \(g^2/2=2\cdot10^{-16}\), this proves RCS4.
The [fixed-rate voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md)
and [compact real-power openness](REAL_POWER_TRIPOD_PHASES.md)
apply, with no power width uniform up to one asserted.

## Checks and limitations

Run with python-flint and assertions enabled.

    python3 check_three_cell_repeated_circle_search.py
    python3 check_three_cell_signed_splice.py
    python3 check_three_cell_binary_windows.py
    python3 check_three_cell_double_projection.py

The [directed arithmetic](check_three_cell_repeated_circle_search.py)
checks (1), the fit, the two ranges of relative cut, all
147 intervals through four recuts, the ten depth rows and
both clippings. It does not check the analytic reductions.
The [unrestricted gap](THREE_CELL_COVERAGE.md) remains
\((.9335,1-2\cdot10^{-16})\). The terminal inversion and
the large-cut exclusion (2) both lose room at higher noise.
In particular (2) still bounds each signed net transfer
independently at successive radii.
