# Carry buffers and complementary holes for Erdős #404

The depth-fourteen theorem covers a full three-digit primary
fibre by projected corrections. At depth fifteen the reused
primary is sparse, yet disjoint corrections still cover
the tested projected classes by moving between its rows.
A useful inductive target is a bound on the number of
remaining holes after these cross-row translations. A
short independent buffer can absorb an explicit number of
holes for the actual anchored target. A movable buffer
with a shared Taylor class gives more than quadratically
many projected carries in the lookback width, conditional
on the stated smaller covers.

## A reservoir of compatible carries

**Proposition (Distinct carries from a short nonterminal buffer).**
Fix \(p=257\), write \(J(n)=v_p(n!)\), and let \(v_p(N)=r\).
Take \(A=N-W\ge2\) and \(C=A+B<N\), with
\[
  W\equiv0\pmod{p^s},\qquad B=p^s-p,\qquad
  s\ge2,\qquad W\le p^r,\qquad 2W^{B-1}<p^r.
\]
Assume that every smaller jump of size \(j=2,\ldots,s-1\)
has a complete local covering window of width
\(W_j\le p^j\), a multiple of \(p\).
For \(D=J(C)-J(A)\) and \(F_C=J(N)-J(C)\), put
\[
 R=(p-9)\left(\frac Bp-
              \sum_{j=2}^{s-1} n_j\frac{W_j}{p}\right),
\]
where \(n_j\) counts the boundaries of exact size \(j\) in
\((A,C]\). For each target \(X\bmod p^{D+F_C}\) in units of
\(A!\), the buffer \(A,\ldots,C-1\) supplies at least \(2^R\)
distinct compatible targets modulo \(p^{F_C}\) in units of \(C!\).
In particular, fewer than \(2^R\) omitted classes in the
normalized terminal support \(C,\ldots,N-1\) suffice for a
complete local lift. For the anchored target, any previously
attained anchored prefix through precision \(J(A)\) can be used.

Reserve the smaller windows in the buffer and the nine ordinary
anchor offsets in each valuation layer untouched by those windows.
Every smaller window fits since its boundary and \(A\) are
congruent modulo \(p^j\), and there is no interior boundary of
depth at least \(s\). The terminating boundary \(C\) is ordinary.
The reserved sites cover modulo \(p^D\).
To verify this, use the usual predecessor induction inside
the buffer. An ordinary digit uses its nine anchors, or the
entire layer if that layer is inside a reserved window.
At a higher jump, take the already covered prefix strictly
before its reserved window, then use that window for the
remaining digits. Overlap between reservations does not affect
the legality of this choice. Their union takes at most
\(\sum_j n_j W_j/p\) layers, leaving at least \(R\) free sites.
Each free binary mask can be completed using reserved sites to
reach \(X\) modulo \(p^D\).

All buffer sums are distinct modulo \(p^r\) in units of \(A!\).
In fact the weights at \(N\) specialize modulo \(p^r\) to
signed products of integers in \([W-B+1,W-1]\).
Successive magnitudes increase at least by a factor two,
so in any nonzero signed difference the last term dominates
all earlier ones. Its absolute value is strictly less than
\(2W^{B-1}\), which rules out modular cancellation.
This is the short factorial window argument applied away from
the terminal pair. If \(S\) is a completed buffer sum, its
required terminal target is
\[
    \left(\frac{C!}{p^D A!}\right)^{-1}
                  \frac{X-S}{p^D}\pmod{p^{F_C}}.
\]
Two different free masks give distinct targets, because equality
would make their completed sums agree modulo \(p^{D+F_C}\)
and \(D+F_C\ge r\). This proves the claimed supply of carries.
For the anchored target, subtract its already chosen prefix
before dividing by \(A!\) in the \(p\)-adic normalization.

If \(W_j\le pj\), the bound \(n_j\le B/p^j+1\) suffices for
\(R=\Omega_p(B)\). More explicitly,
\(n_j\le p^{s-j}\) by alignment, hence
\[
  R\ \ge\ (p-9)\left(
     \frac{p^s}{p}\left(1-\frac{2p-1}{(p-1)^2}\right)-1
                \right).
\]
Choose \(p^s\) as the largest power of \(p\) up to
\(r\log p/(2\log(pr))\), and choose \(W\) on this grid with
\(2p^s\le W\le pr\). Then \(R=\Omega_p(r/\log r)\).
For a uniform induction the terminal support may therefore
miss \(2^{\Omega_p(r/\log r)}\) classes, with the explicit
threshold \(2^R-1\), provided the smaller widths through
depth \(s-1\) are available. These are only logarithmic
depths, and the known depth-fourteen bridge supplies this
part when \(s\le15\). A proof would still need an all-depth
estimate on the combined terminal holes in compatible
widths. The buffer makes no distribution assumption on
where its own attainable carries lie.

The buffer can also be fixed independently of \(r\).
With \(s=2\), no higher interior cover is needed, and
\(B=p^2-p=65{,}792\) gives \(R=63{,}488\).
For \(r\ge2^{18}\) and \(2p^2\le W\le pr\) divisible by \(p^2\),
the height inequality holds. At \(r=2^{18}\) it follows
from \(p<2^9\), \(p>2^8\), and
\(1+27(B-1)<8\cdot2^{18}\).
It persists since \(\log(pr)/r\) decreases.
Thus the verified ordinary anchors already give an
unconditional fixed hole budget \(2^{63{,}488}-1\)
at these depths. This statement supplies the buffer,
with the required terminal hole bound left open.

An aligned width schedule satisfying this terminal hole bound
at every sufficiently large exact jump, together with a finite
bridge, closes the induction. In the growing-buffer version,
the smaller widths used inside a new buffer are precisely the
ones already supplied by induction. At the new boundary its
buffer and terminal support then give complete local coverage
in the chosen width \(W_r\le pr\). The anchored prefix induction
and compactness give \(f(1,257)=\infty\).

This separates a multiplicity problem for compatible
carries from the arithmetic problem in the terminal group.
Bado's carry criterion in §5 specifies the survival of a
single anchored path. The buffer supplies multiple
compatible continuations before a designated jump.
[A p-adic Reduction for Subsums of Factorials](https://www.researchgate.net/publication/408593445_A_p-adic_Reduction_for_Subsums_of_Factorials)

## Movable buffers and an exponential supply

**Proposition (A uniform exclusion bound for signed factorial polynomials).**
Let \(p=257\), \(K=212\), and
\[
 P(X)=\sum_{j=0}^{d} e_j\prod_{i=1}^{j}(X+i),
 \qquad e_j\in\{-1,0,1\},\quad e_0\in\{-1,1\}.
\]
In each residue class of \(X\bmod p\), the congruence
\(P(X)\equiv0\bmod p^k\) meets at most \(K\) classes
modulo \(p^{\ell+1}\) whenever \(\ell\ge1\) and \(K\ell<k\).
The bound is independent of \(d\).

Choose the representative \(-m\) of the residue with
\(3\le m\le p+2\). The constant \(P(-m)\) is nonzero
since it is \(e_0\bmod m-1\). Its absolute value is
less than \(3(m-1)!\le3\cdot258!<257^{213}\).
The coefficient of \(t^j\) in \(P(-m+pt)\) is divisible
by \(p^j\). If there are \(K+1\) witnesses \(t_i\) in
distinct classes modulo \(p^\ell\), divide by the monic
polynomial \(\prod_i(t-t_i)\) over the integers. The
remainder has degree at most \(K\). Its constant term
is \(P(-m)\bmod p^{K+1}\), since the discarded degrees
have coefficients divisible by \(p^{K+1}\) and monic
reduction uses integral coefficients. But Lagrange
interpolation of the remainder at the witnesses gives
every coefficient valuation at least
\(k-K(\ell-1)>K\). This contradicts the constant term.

**Proposition (Movable factorial buffers with exponentially many compatible carries).**
Let \(v_p(N)=r\) and \(2^{20}\le t\le r\). Set
\[
 B=p\left\lfloor\frac{t}{200p}\right\rfloor,\qquad
 p^s=\min\{p^a:p^a>B\},\qquad
 D=J(B),\qquad
 \ell=\left\lfloor\frac{t-J(B-1)-1}{212}\right\rfloor .
\]
There is a distance \(W\in[2p^s,p^{t/500}]\) on the
\(p^s\)-grid for which the \(B\) normalized factorial
weights at \(A=N-W\) give distinct sums for all binary
masks modulo \(p^t\). If all smaller jumps \(2\le j<s\)
have complete covering windows of widths \(W_j\)
that are multiples of \(p\) and satisfy
\[
          W_j\le p^j,\qquad
          \sum_{j=2}^{s-1}W_j/p^j\le 1/100,
\]
then this same buffer supplies more than \(2^{t/240}\)
compatible terminal targets with distinct projections
modulo \(p^{t-D}\), for each prescribed lower residue
and incoming carry. At \(C=A+B\), a sufficient terminal
estimate is that fewer than \(2^{t/240}\) projected
rows modulo \(p^{t-D}\) contain any hole in the full
terminal sumset, formed from \(C!,\ldots,(N-1)!\) in units
of \(C!\).

To prove the injection, take any nonzero signed mask
difference on the \(B\) sites. After factoring out its
earliest weight at \(A+j_0\), it has the form
\(P(A+j_0)\) from the exclusion bound. The factor has
valuation \(J(j_0)\le J(B-1)\) since \(A\equiv0\bmod p^s\).
A collision therefore requires the polynomial to vanish
modulo \(p^{t-J(B-1)}\). For each sign vector there are
at most \(212\) excluded aligned classes of \(A\) modulo
\(p^{\ell+1}\). Put \(U=212\cdot 3^B\) and
\(T=p^{\ell+1-s}\). In any interval of \(L\) successive
aligned starts at most \(U(\lfloor L/T\rfloor+1)\)
can be excluded. In particular every \(U+1\) consecutive
aligned starts contains a good start since \(U<T\).
The estimates
\[
 3^B<p^{t/1000},\quad
 \ell\ge t/213-2,\quad p^s\le pB,\quad
 (U+2)p^s\le p^{t/500}
\]
hold in the stated range. For the second use
\(J(B-1)\le B/256\); for the first use \(3^5<257\).
For the last use \(212+2<p\) and
\(2+\log_p(t/200)<t/1000\), also giving \(U<T\)
with the stated lower bound on \(\ell\).
Thus the first \(U+1\) aligned distances starting at
\(2p^s\) suffice. In particular \(A\ge2\) and \(C<N\).
The same count bounds the density of excluded starts
in longer ranges of aligned choices.

The buffer ends at a multiple of \(p\) and
\(J(C)-J(A)=D\). Within \((A,C]\), the count of exact
size-\(j\) jumps is at most \(\lfloor B/p^j\rfloor\).
Reserve their windows and use the nine ordinary anchors
in each untouched layer, as in the short-buffer proof.
At least
\[
 R\ \ge\ \frac{p-9}{p}\,B
             \left(1-\sum_{j=2}^{s-1}W_j/p^j\right)>t/240
\]
sites are free. The strict comparison uses \(B\ge t/220\).
Choose an arbitrary mask on those sites and complete its
prescribed low residue with the reserved sites. The
resulting sums \(S\) are distinct modulo \(p^t\).
Consequently the terminal targets
\((C!/(p^D A!))^{-1}(X-S)/p^D\) are distinct modulo
\(p^{t-D}\). This quotient is available since
\(F_C=J(N)-J(C)\ge r\). If fewer than \(2^{t/240}\)
projected rows contain a hole, at least one of the
compatible targets lies in a wholly covered row.
This suffices for the actual anchored lift, and
applies to arbitrary local targets as well.

The larger widths are compatible with strong induction
on jump size. For example, the common width envelope
\(\max(pj,p^{j/500})\) at depth \(j\ge2\) is at most
\(p^j\), and the sum of those envelopes divided by
\(p^j\) is less than \(1/100\). This follows by adding
\((2p-1)/(p-1)^2\) and the geometric sum of
\(p^{-499j/500}\) over \(j\ge2\).
A separate estimate on terminal holes and a finite
bridge are still required. In particular the terminal
exponent is \(F_C=r+J(W-B-1)\), which can be much larger
than \(r\). Counting projected bad rows avoids charging
for every missing higher lift in a bad row, but it does
require some rows to be complete.

**Proposition (Joint mask separation in a linear lookback).**
In the same range of \(t\), take any 213 distinct aligned
starts in one period modulo \(p^{\ell+1}\). The map from
a single \(B\)-site binary mask to the vector of its
213 evaluations modulo \(p^t\) is injective. In
particular, among the first 213 aligned distances
starting at \(2p^s\), at least one buffer has at least
\(2^{B/213}\) distinct normalized subset sums modulo
\(p^t\). All these distances are \(O_p(t)\).

Indeed each nonzero signed difference excludes at most
212 starts in the list. The product of the 213 image
sizes is therefore at least \(2^B\). The conclusion
concerns the unconditioned support. Completion of a
fixed lower residue can use different reserve masks
at different starts, so joint separation does not
give the same lower bound in a prescribed fibre
at linear lookback.


**Proposition (Shared Taylor classes give a narrower exponential buffer).**
Under the same assumptions, take instead
\(B=p\lfloor8t/p\rfloor\), \(D=J(B)\), and let \(p^s\)
be the least power strictly above \(B\). Assume the
smaller covering windows through \(s-1\) satisfy the
same \(1/100\) reservation bound. Some aligned distance
\(W\le p^{t/1000}\) then gives more than \(2^{t/62}\)
compatible terminal targets with distinct projections
modulo \(p^{t-D}\). This supply exceeds \(W^2\), so at most \(W^2\)
projected rows containing any omitted terminal lift
would suffice.

Set \(u=\max(s,\lceil D/32\rceil)\), and use the 213
distances \((i+2)p^u\) for \(0\le i\le212\).
Let \(A_0\) be the start at the first distance. All
starts are \(0\bmod p^s\), so the smaller boundaries,
reservation widths and ordinary anchor offsets
can be placed at the same relative sites. The free
site count is \(R>0.955B\). The distances exceed \(B\)
and are at most \(214p^u<p^{t/1000}\), since
\(D\le t/32\) and \(u\le t/1024+1\) in the stated range.
They give distinct residues at the exclusion precision:
with \(\ell=\lfloor(t-J(B-1)-1)/212\rfloor\) one has
\(\ell\ge t/220-2>u\), so their scaled coordinates
\((A_i+j_0+m)/p\) are distinct modulo \(p^\ell\)
for every \(j_0,m\) as in the exclusion proof.
The map evaluating one free mask at all 213 starts
is therefore injective modulo \(p^t\) jointly.

For a free mask, expand its factorial polynomial at
\(A_0\). Retain the coefficient of degree \(k\)
modulo \(p^{D-ku}\) when \(ku<D\). Two masks with
these coefficients equal have equal lower sums
modulo \(p^D\) at each of the 213 starts. The number
of retained coefficient classes is at most \(p^E\)
with
\[
  E=\sum_{k\ge0}(D-ku)_+ \le 16.5D .
\]
Choose a common class of at least \(2^R/p^E\) masks.
Their 213 evaluations have joint image size at least
that large, so at one start the image modulo \(p^t\)
has size at least \(2^{(R-E\log_2 p)/213}>2^{t/62}\).
For the strict comparison, use
\(D\le B/256\), \(B\ge7.99t\) and
\(\log_2 p<8.01\), giving \(E\log_2 p<0.517B\).
Also \(2\log_2 W<2(8.01)(t/1024+2)<t/62\).
Within this class all lower sums agree at the selected
start. The reserved sites can therefore use one
common lower correction for all these masks, whatever
the incoming target. The compatible terminal projections
are distinct by division by \(p^D\) as before.

The width and projected carry differences can be fixed
for all boundaries divisible by \(p^r\). At each
candidate width the normalized buffer polynomials agree
modulo \(p^t\) at all such boundaries. The Taylor
coefficients retained for the shared class also agree
at their required precisions. The unit \(C!/(p^D A!)\)
is fixed modulo \(p^{t-D}\) because its numerator after
normalizing by \(A!\) is a polynomial in \(N\) fixed
modulo \(p^t\). Changes in the common lower correction
or incoming target therefore only translate one fixed
projected carry set. It suffices that the projected
terminal holes contain no translate of this set, even
if the hole count exceeds the size of the set.

There is a limitation to a shared-mask construction
with much smaller spacing. At 213 aligned cuts spaced
by \(p^u\), suppose two masks agree modulo \(p^D\)
at every cut and first differ at \(j_0\). The scaled
coordinates already differ modulo \(p^u\), so the
polynomial exclusion bound gives \(D-J(j_0)\le212u\).
Since \(D-J(j_0)\ge\lfloor(B-j_0)/p\rfloor\), any common
lower class fixes the prefix outside the last
\(p(212u+1)\) sites. Thus these common classes have
only polynomial size when the spacing is polynomial
in \(t\). This limitation allows large conditional
classes at a single cut or with adaptive anchor masks.


## Fourier contraction through adaptive anchors

**Proposition (Single-anchor Fourier transfer).**
Use a fixed final group \(\mathbb Z/M\mathbb Z\).
At a stage with \(s\) coarse digits remaining, let \(\mu\)
be a carry law modulo \(p^sM\). For \(t\bmod M\), define
\[
 c_{\mu,t}(x)=\sum_{y\bmod M}\mu(x+p^s y)\,e^{2\pi i ty/M},
 \qquad
 F_t(\mu)=\sum_{0\le x<p^s}|c_{\mu,t}(x)|.
\]
Independent addition satisfies \(F_t(\mu*\nu)\le
F_t(\mu)F_t(\nu)\). If a disjoint anchor reservoir
can fill the next \(g\le s\) digits, choosing one
anchor witness as a function of the current coarse
label and dividing out those digits cannot increase
\(F_t\), with the final group \(M\) kept fixed.

For independent addition, a pair of coarse labels
\(x,w\) contributes at coarse label \(x+w\bmod p^s\)
through \(c_{\mu,t}(x)c_{\nu,t}(w)\) multiplied by
the phase of the coarse carry. Sum absolute values
and apply the triangle inequality. For an anchor
step, let \(d\bmod p^g\) be the next target digits.
For a fixed coarse label \(x\), choose an available
anchor sum \(a(x)\) with \(x+a(x)\equiv d\bmod p^g\).
For a carry \(x+p^s y\), the map is
\[
  x+p^s y\longmapsto
  (x+a(x)-d)/p^g+p^{s-g}y .
\]
Thus all mass at \(x\) moves to one new coarse label
with its high coordinate translated by a common
amount. The loss of \(F_t\) is exactly the sum,
over new labels \(x'\), of
\[
   \sum_{x\mapsto x'}|c_{\mu,t}(x)|
   -\left|\sum_{x\mapsto x'} c_{\mu,t}(x)
             e^{2\pi i t\gamma(x)/M}\right|,
\]
where \(\gamma(x)\) is the high-coordinate translation.
This can be strictly positive when paths with
different phases land at the same new label.

Starting from a fixed carry, these estimates bound
the final Fourier magnitude by the product of the
mixer factors and any bounds for the anchor losses.
At \(s=0\) the norm is the magnitude of the ordinary
high Fourier coefficient. Thus a bound below one
on the sum of nonprincipal magnitudes ensures every
high target is attained. The mixer estimates may
also use
\[
 F_t(\mu)^2\ \le\
 \sum_{a\bmod p^s}|\widehat\mu(t+Ma)|^2
\]
by Cauchy–Schwarz and Parseval applied to the coarse
labels; the alias sum equals \(p^s\sum_x|c_{\mu,t}(x)|^2\).
A single chosen anchor witness per coarse label
suffices. A mixer whose masks have distinct coarse
labels has \(F_t=1\) for every \(t\), and its strict
contraction can only come from a later merger or
from adding other independent laws.

**Proposition (Two successive anchor mergers at prime 257).**
At \(N=p^2\), normalize the \(2p\)-term window by
\((N-2p)!\) and work modulo \(p^3\). Use independent
fair bits on offsets 37 and 257, respectively.
The disjoint anchor pools \([0,36]\) and \([385,421]\)
cover the two coarse digits in their respective
normalizations. At coarse target zero, the anchor
choices can make the contribution of the first
bit \(128p^2\bmod p^3\) and that of the second bit
\(128p\bmod p^2\) after dividing by \(p\). Hence the
final high law is uniform on the four outcomes
\(0,128,128,256\bmod p\) with repetitions retained.
Its Fourier magnitude at \(t=1\) is
\(\sin^2(\pi/514)<1/25600\).

Both bits have distinct coarse labels at the stage
where they are added, so their mixer-only bounds
are one. For each bit take the empty anchor mask
when it is off and the mask in the
[exact replay](verify_erdos404_anchor_mergers.py)
when it is on. The first pair of paths agrees on
the remaining coarse label after eliminating the
first digit, since \(128p^2/p\) is divisible by \(p\).
Both contractions are therefore strict at every
nonprincipal frequency. The replay verifies the
two digit covers, mixer valuations and carry
outcomes using integer arithmetic. Run
`python3 research/factorial/verify_erdos404_anchor_mergers.py`
from the repository root with CPython 3.12.3.
This is a fixed-boundary test at two coarse digits.
For growing depths a useful bound must control the
merger losses at the remaining high conductors.


**Proposition (Resilient two-digit covers in translated layers at prime 257).**
In every \(p\)-term layer starting at any multiple
\(n\) of \(p=257\), there are eleven fixed, disjoint
21-site templates each covering modulo \(p^2\) in
units of \(n!\). They avoid the nine ordinary anchor
offsets \(4,9,43,115,143,165,199,211,234\).
In particular, after excluding any ten sites,
one template remains available.

List the 248 nonanchor offsets in increasing order.
For \(i=0,\ldots,10\), use entries with zero-based
indices \(i+11k\) for \(0\le k<21\). The exact replay
checks all 2,827 template and boundary pairs. Its
weights satisfy \(w_0=1\),
\(w_j=(pb+j)w_{j-1}\bmod p^2\), for \(b=n/p\bmod p\).
A cyclic bitmap implements inclusion or omission of
each site and checks all \(p^2\) output residues.
This is the second check in the
[anchor replay](verify_erdos404_anchor_mergers.py).

Inside a carry buffer, depth-two boundaries can
therefore reserve a 21-site template in the last
layer instead of all \(p\) sites. In the free-site
count this costs at most 12 additional sites over
the ordinary nine-anchor allocation in that layer.
If \(n_j\) is the number of depth-\(j\) boundaries,
the bound becomes
\[
 R\ \ge\ (p-9)\left(\frac Bp-\sum_{j\ge3} n_j\frac{W_j}{p}\right)
                 -12n_2 .
\]
This covers two missing digits at a depth-two
boundary. It supplies no growing-depth terminal
coverage.


## Counting complementary holes as the boundary varies

**Proposition (Sparse incidence of translated slope holes).**
Fix a high group \(\mathbb Z/p^m\mathbb Z\) and
\(1\le h\le m\). Suppose the primary support is fixed
through a family of boundary parameters \(v\bmod p^h\).
For each chosen slope \(\beta_i\), suppose its base
correction shifts all translate by
\(p^{m-h}\beta_i v\) as the parameter changes.
For a lower label \(x\bmod p^{m-h}\), let
\(H_i(x)\subseteq\mathbb Z/p^h\mathbb Z\) be the fibre of
holes left by the slope-\(i\) menu at the base parameter.
If \(\beta_1-\beta_2\) is a unit, the number of surviving
parameter–target pairs after using these two menus is exactly
\[
                  \sum_x |H_1(x)|\,|H_2(x)|.
\]
For more slopes, first enumerate these pairs of base holes.
For \(z_i\in H_i(x)\), \(i=1,2\), the unique candidate is
\[
    v=(z_2-z_1)/(\beta_1-\beta_2),\qquad z=z_1+\beta_1v.
\]
It survives each additional menu \(j\) precisely if
\(z_1+(\beta_1-\beta_j)v\in H_j(x)\).

Indeed a missing pair \((v,z)\) in row \(x\) requires
\(z-\beta_i v\in H_i(x)\) for every \(i\). For the first two
slopes this map is invertible, giving the count and the
candidate enumeration. The test visits only holes with
matching lower labels, with no factor \(p^h\) multiplying
the first enumeration. The same count is an upper bound
if more slopes are available. Summing it across projected
target classes bounds the total omitted parameter–target
pairs. If that total is less than the carry supply in the
buffer proposition, then no parameter can exhaust the
available compatible carries. Here the carry test tolerates
exceptions in the terminal support. Neither a per-row full
fibre nor uniform absolute Fourier mixing is needed at
this step.

**Proposition (Cross-row repair with reused depth-fifteen reservoirs at 257).**
Reuse the three-layer primary and two outer correction site
allocations from the
[depth-fourteen construction](ERDOS_404_DENSE_PRIMARY_FIBRES.md#one-layer-tests-at-other-primes).
At \(N=p^{15}\), the primary in the zero projected class modulo
\(p^3\) has \(438{,}549{,}008\) residues in its high group
of order \(p^4=4{,}362{,}470{,}401\).
Every fibre modulo \(p^3\) in that group has between 5 and 55
top digits. For the three outer projected classes
\(0,1,p^3-1\), the compatible correction shifts have at most
two values in any one low \(p^3\) class. Thus any one fixed
complementary pair of low labels supplies at most
\(55\cdot2=110\) top digits, fewer than \(p\).
Using shifts across labels gives complete high coverage
in each of the three tested projected classes.

For outer projection zero, the same masks also give complete
high coverage for every \(N=p^{15}(1+p^3 v)\), \(v\bmod p\).
The \(771\)-term core modulo \(p^{17}\) is unchanged because
the boundary change is divisible by \(p^{18}\). In the
five-layer normalization, above the anchor cutoff \(p^{12}\),
the late correction changes by a multiple of \(p^7\)
because its embedded derivative is divisible by \(p\).
An early correction with derivative \(b\bmod p\) changes by
\(p^6vb\) in this upper normalization. Its projection modulo
\(p^3\) stays fixed. On dividing out the projection and
rescaling by the fixed embedding unit, its shift is
\(p^3 v\beta_b\), where \(\beta_b\) is \(b\) multiplied by
the inverse embedding unit modulo \(p\).
Consequently each slope class has a translated hole set
and distinct slopes remain distinct modulo \(p\).

The audit uses exact signed and unsigned integer operations.
The two-slope join groups the two smallest hole sets by their
low three digits and evaluates each compatible pair at its
unique parameter. It then tests the remaining slope classes
only at the surviving coordinates.

| Early slopes used | Omitted parameter–target pairs at projection zero |
|---|---:|
| \(57\) | \(1{,}029{,}849{,}115\) |
| \(57,88\) | \(1{,}446{,}886\) |
| \(57,88,227\) | \(2{,}811\) |
| \(57,88,227,222\) | \(6\) |
| \(57,88,227,222,78\) | \(0\) |

The two-slope count agrees with direct checking of all 257
parameter translations. The six remaining pairs after
four slopes provide a negative control.
The calibration covers only the specified outer projections
and parameter classes. It establishes the role of cross-row
mixing, while a bound on total holes over all projections at
growing depths remains open.

The [shared middle](generate_erdos404_prime257_width771_depth14_middle_projected.cpp)
and [early](generate_erdos404_prime257_width771_depth14_affine_rows.cpp)
generators have an extra-digit build for this test. Their
default builds reproduce all depth-fourteen rows byte for
byte. The extra-digit early generator stores the unchanged
three-digit projection and fills the four-digit support as
a \(545{,}308{,}808\)-byte bitset. It processes
462,190,388 compatible pairs before reducing duplicates.
The [sample audit](verify_erdos404_prime257_depth15_samples.py)
checks reconstructed physical masks and exact coefficient
arithmetic. The [palette decoder](verify_erdos404_prime257_depth15_palette_points.py)
checks the masks at the actual boundary.
The [projected replay](verify_erdos404_prime257_depth15_palette_targets.cpp)
uses all legal shifts in each of the three outer projected
classes. Prefixes of 225, 218 and 235 shifts already cover
the respective high groups. Using only slope \(219\)
leaves \(21{,}832{,}461\), \(19{,}634{,}552\) and
\(7{,}564{,}516\) holes in those three groups.
The [sparse slope replay](verify_erdos404_prime257_depth15_slope_incidence.cpp)
checks the incidence table using the two base-hole sets.

Use the generated raw palettes from the depth-fourteen
replay, GCC 13.3.0 with OpenMP and CPython 3.12.3.

~~~sh
src=research/factorial
work=.scratch/p257-depth15
outer=.scratch/p257-depth14
mkdir -p "$work"
for task in generate_erdos404_prime257_width771_depth14_middle_projected \
            generate_erdos404_prime257_width771_depth14_affine_rows; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    -DERDOS404_PROJECTED_EXTRA_DIGIT=1 "$src/$task.cpp" -o "$work/$task"
done
"$work/generate_erdos404_prime257_width771_depth14_middle_projected" \
  17000000 1 > "$work/middle.bin" 2> "$work/middle.log"
"$work/generate_erdos404_prime257_width771_depth14_affine_rows" \
  "$work/middle.bin" "$work/primary.bin" 1 2> "$work/early.log"
python3 "$src/verify_erdos404_prime257_depth15_samples.py" \
  "$work/early.log" "$work/middle.log" "$work/middle.bin"
python3 "$src/verify_erdos404_prime257_depth15_palette_points.py" \
  "$outer/palette_early.txt" "$outer/palette_late.txt" "$work/palette"
inverse=$(cat "$work/palette_unit.txt")
for task in verify_erdos404_prime257_depth15_palette_targets \
            verify_erdos404_prime257_depth15_slope_incidence; do
  g++ -std=c++20 -O3 -march=native -Wall -Wextra -fopenmp \
    "$src/$task.cpp" -o "$work/$task"
done
"$work/verify_erdos404_prime257_depth15_palette_targets" "$work/primary.bin" \
  "$work/palette_low.bin" "$work/palette_late.bin" "$inverse" 0 1 16974592
"$work/verify_erdos404_prime257_depth15_slope_incidence" "$work/primary.bin" \
  "$work/palette_low.bin" "$work/palette_late.bin" "$inverse"
~~~

| Input | SHA-256 |
|---|---|
| Middle stream | b1f7245fba8243380385431781823c5199599285de010f2236fb44dd122ea94a |
| Primary bitset | 765858d9676878c79b9c171765d40cd195c83350c1c377d23618f81cb5462b2f |
| Early palette coefficients | c61bf3dd5b6b2bd1a719e6dadce363349c05909945d1e9b8139d06c79e691908 |
| Late palette coefficients | dbb40a8caa2b9fe3c6f67b6718b41a20ba1b759709de7fdee274879b4480a7a2 |

## Why the anchored target still needs exact high digits

**Proposition (A prescribed-target obstruction for truncated factorial units).**
Let \(p=257\), \(N=p^r\), \(T=J(N-1)\) and \(F=T+r\).
For sufficiently large \(r\), suppose an anchored witness
exists modulo \(p^{T-1}\).
There are positive surrogate weights on \(2,\ldots,N-1\)
that preserve their factorial valuations, their first \(r-1\)
unit digits, and their global residues modulo \(p^{T-1}\).
They obey the factorial recurrence at all those precisions.
They admit an anchored witness modulo \(p^{F-1}\) and
exclude the target modulo \(p^F\).

Take the least positive representatives modulo \(p^{c_i}\),
\(c_i=\max(J(i)+r-1,T-1)\). For each valuation below \(T\)
there are at most \(p\) terms, so their total is less than
\(p^F/(p-1)+Np^{T-1}\).
In the last layer, pair the final \(p-1\) terms by successive
distances \(2j,2j-1\) from \(N\).
After scaling by \(p^T\), the residues modulo \(p^{r-1}\)
in the pair are \(x,-(2j-1)x\). Their least positive
representatives sum to at most
\((2-1/(2j-1))p^{r-1}\). Indeed, for \(0<t<1\) with
\(dt\notin\mathbb Z\),
\(t+\{-dt\}\le2-1/d\).
With \(H=\sum_{j=1}^{(p-1)/2}(2j-1)^{-1}\), the complete
surrogate height is therefore strictly below
\[
        \bigl(p-H+p/(p-1)+1\bigr)p^{F-1}.
\]
Here \(H\ge 1+\tfrac12\log(257/3)>p/(p-1)+2\),
by integral comparison.

The genuine anchored witness modulo \(p^{T-1}\) uses a
term \(i\in[2,p-1]\). The same witness with surrogate
weights agrees at that precision. Add to its surrogate
weight the residue needed to cancel this witness modulo
\(p^{F-1}\), chosen in \([0,p^{F-1})\).
This adjustment is a multiple of \(p^{T-1}=p^{c_i}\)
for large \(r\). All the stated congruences persist.
In particular \(c_i+v_p(i+1)\ge c_{i+1}\) transfers
the recurrence to the surrogates. After the adjustment,
the height remains below \(p^F-1\) for large \(r\),
so no subset of the positive surrogate weights is
\(-1\bmod p^F\). This is an obstruction for those
truncated inputs even at the anchored target. It concerns
the surrogates and does not give a failed actual lift.

The same obstruction applies to the projected-hole
test for the movable Taylor buffer. Take \(t=r-1\)
and assume the smaller covers required by that
buffer. Its aligned distances satisfy
\(W\ge 2p^u\) with \(u\ge J(B)/32\), so
\(T-J(A)=J(W-1)\ge r\) for the stated large
range. Thus \(J(A)+t\le T-1\). Every normalized
buffer weight agrees with its surrogate modulo
\(p^t\) in units of \(A!\). Truncating the genuine
anchored witness to sites before \(A\) supplies a
valid incoming anchored prefix through precision
\(J(A)\) for the surrogates as well. Choose the
Taylor buffer's common lower correction for this
surrogate prefix. The distinct carry projections are
then a translate of the same projected set as for
the genuine buffer. Every such carry must be a hole
in the surrogate terminal sumset at full precision,
since the surrogates exclude the anchored target.
Their projected holes therefore contain that
translate and number more than \(W^2\). The exact
terminal digits must enter any proof of the new
projected estimate.

## Collision bounds for mixed Taylor buffers

**Proposition (Large compatible carry supports from movable mixed Taylor buffers).**
Let \(p=257\), \(r\ge1024\), and \(p^r\mid N>0\). Put
\[
 a=\lfloor9r/10\rfloor,\qquad
 b=\left\lfloor\frac{(p-1)a}{2p}\right\rfloor,\qquad
 B=pb,\qquad D=J_p(B).
\]
Let \(p^s\) be the least power strictly above \(B\).
Suppose the exact size-\(j\) jumps for \(2\le j<s\)
have uniform covers in windows of widths \(W_j\)
that are multiples of \(p\) and satisfy
\[
 W_j\le p^j,\qquad \sum_{j=2}^{s-1}W_j/p^j\le1/100 .
\]
For at least half of the distances
\(W=p^s,2p^s,\ldots,p^a\), the \(B\)-site buffer
starting at \(A=N-W\) supplies, for every target,
at least \(p^{2r/5}\) compatible carries at \(C=A+B\)
with distinct projections modulo \(p^{r-D}\) in units
of \(C!\). The good distances and the shape of the
projected carry set up to translation are independent
of \(N\) among the positive multiples of \(p^r\).

Here a carry is compatible if a buffer mask has first
matched the target modulo \(p^D\) in units of \(A!\),
so the remaining target can be passed to \(C\).
The construction uses a linear-size buffer at an
exponentially varying distance from the boundary.

### A collision has a simple root in the start variable

Use the same relative reservation of all smaller carry
windows and untouched ordinary anchors as above. Write
\(l\) for the number of unprotected ordinary layers and
\(G=D-l\). The protected layers occupy at most
\(b\sum W_j/p^j\) blocks of \(p\) sites. The extra valuation
increments beyond one per layer total at most \(b/(p-1)\).
Thus \(G\le D/64\). The reserved sites supply every
residue modulo \(p^D\). Each untouched layer ends in an
ordinary carry and has a free
[mixed Taylor template](ERDOS_404_BOUNDARY_AVERAGING.md#two-taylor-labels-on-an-ordinary-layer)
disjoint from the ordinary anchors.

For the free mask law, independently in each unprotected
layer choose uniform labels \(x,d\bmod p\) and take one
witness with value \(x\bmod p^2\) and derivative \(d\bmod p\)
at the relative layer start when \(A=0\). Thus the second
value digit is fixed at zero. These labels remain valid at
every \(A\equiv0\bmod p^s\). Protected layers contribute
nothing to this law. The reservation and the physical
choices of witnesses use the same relative sites at all
candidate distances.

Take two independently chosen free masks. Suppose their
difference vanishes modulo \(p^r\) at some candidate start.
If their label vectors differ, let \(j\) be the first
unprotected layer at which they differ, numbering those
layers from zero. Let \(e_j\) be the valuation at the
start of that layer. Factor out the polynomial product
up to its start. At each candidate the removed factor has
valuation \(e_j\). Write \(P(X)\in\mathbb Z[X]\) for the
remaining signed polynomial at variable start \(X\).

Since \(P(A)\equiv0\bmod p^{r-e_j}\) and \(r-e_j\ge2\),
the two \(x\) digits at layer \(j\) agree. Their local
value difference is a multiple of \(p^2\) and their
derivative digits differ. The next physical layer starts
one valuation higher. Its local values must also agree
modulo \(p\), by the vanishing modulo \(p^2\) of \(P(A)\).
An absent next layer contributes zero. In \(P'(0)\) its
contribution therefore vanishes modulo \(p\), even after
the multiplier is differentiated. Every farther layer
has a multiplier containing at least two factors
divisible by \(p\) at zero, so both the multiplier and
its derivative vanish there modulo \(p\). Consequently
\(P'(0)\) is a unit.

If a fixed mask pair never collides, its collision
probability on the grid is zero. Otherwise the preceding
argument shows \(P'(0)\) is a unit for that pair. For any
distinct \(X,Y\in p\mathbb Z_p\), the difference quotient
of an integer polynomial \(P\) is \(P'(0)\bmod p\).
Thus \(P(X)-P(Y)\) has exactly the valuation of \(X-Y\).
The roots of \(P\bmod p^{r-e_j}\) in this start class
occupy at most one class modulo \(p^{r-e_j}\).
Among the aligned candidates the fraction of these
roots is at most \(p^{s-\min(a,r-e_j)}\).

### From averaged collisions to compatible carries

Let \(C_W(k)\) count collisions as a probability for
two independent choices from the free law modulo \(p^k\).
The diagonal pairs have probability \(p^{-2l}\).
For a distinct pair that can collide with first difference
at layer \(j\), the first \(j\) label pairs agree, then
\(x\) agrees and \(d\) differs. Their probability is at
most \(p^{-2j-1}(1-1/p)\). Moreover \(e_j\le j+G\)
and \(r-G\ge a\), so
\(\min(a,r-e_j)\ge a-j\). Summing the root bound gives
\[
 \mathbb E_W C_W(r)
 \le p^{-2l}+\frac{p-1}{p^2}\sum_{j=0}^{l-1}
            p^{-2j+s-\min(a,r-e_j)}
 \le p^{-2l}+p^{s-1-a}.
\]
Since \(2l\le2D\le a\), at least half the widths have
\(C_W(r)\le4p^{s-2l}\).

Fix one such width. The ratio \(C_W(r)/C_W(D)\) is an
average of the conditional collision probabilities in
the classes modulo \(p^D\), with weights proportional
to the squares of their probabilities. Since
\(C_W(D)\ge p^{-D}\), one common lower class has at least
\[
                  \tfrac14 p^{2l-D-s}
\]
distinct residues modulo \(p^r\), by Cauchy–Schwarz.
These masks stay in the same class. Use a single reserved
mask to correct that class to the desired lower residue.
For the resulting sums \(S\) and target \(X_0\) in units of
\(A!\), the terminal targets are
\[
 \left(\frac{C!}{p^D A!}\right)^{-1}
           \frac{X_0-S}{p^D}\pmod{p^{r-D}} .
\]
They are distinct because the \(S\) are distinct
modulo \(p^r\). Legendre's formula gives
\(D\ge a/2-2-s\), and \(s\le2+\log_p r\). Using
\(G\le D/64\) and \(a=\lfloor9r/10\rfloor\) gives
\(2l-D-s-\log_p4\ge2r/5\) for \(r\ge1024\), using \(\log_p r\le r/100\)
in that range.
The buffer polynomials modulo \(p^r\) and the displayed
unit modulo \(p^{r-D}\) depend only on \(W\) for the
claimed boundaries. This proves the uniformity of the
good distances and the carry shape.

### What the terminal estimate must supply

For any of these good widths, a sufficient estimate is
that fewer than \(p^{2r/5}\) rows under projection
modulo \(p^{r-D}\) contain a hole in the terminal support
of \(C!,\ldots,(N-1)!\) modulo \(p^{J(N)-J(C)}\),
in units of \(C!\). Then some compatible carry lies
in a wholly filled row. It also suffices to exclude a
translate of the particular projected carry set from
the bad rows. The larger lookback can give this terminal
modulus a much longer valuation span than \(r\).

The smaller-window assumption can be made compatible
with a large-width induction. For depths through 15
one can use the existing width bounds \(W_j\le pj\).
For \(j\ge16\), allowing widths up to
\(\max(pj,p^{\lfloor9j/10\rfloor})\) still gives a total
reservation budget below \(1/100\), since
\[
 \sum_{j\ge2}pj/p^j+\sum_{j\ge16}p^{-j/10}
   =\frac{2p-1}{(p-1)^2}
       +\frac{p^{-16/10}}{1-p^{-1/10}}<\frac1{100}.
\]
The final inequality follows from \(p^{-1/10}<3/5\).
A finite bridge and the stated terminal estimate
remain necessary.
