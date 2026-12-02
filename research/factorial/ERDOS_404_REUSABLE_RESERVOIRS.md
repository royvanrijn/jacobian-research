# Reusable reservoirs for prime-41 factorial subsums

This develops a shallow-anchor alternative to the whole-terminal
reservation in the [one-digit induction](ERDOS_404_ONE_DIGIT_LIFT.md).
The known valuation bound and the scope of the size-twelve
certificate are unchanged. The large reservoir is assigned the
coverage work. Small reservoirs are used only against its residual
holes, and their sites can be kept fixed relative to the boundary.

## Projected holes and disjoint correction menus

Work at a boundary \(N\) with target precision \(D+r\) in units of
the first factorial in the window. An independent anchor covers
modulo \(p^L\), where \(L=D+s\). A *menu* is a family of alternative
subsets on one reservoir. Its masks have one common lower class
modulo \(p^L\) at the actual boundary. Subtracting a reference mask
and dividing by \(p^L\) gives its upper support in
\(G=\mathbb Z/p^{r-s}\mathbb Z\). The anchor absorbs the sum of the
fixed lower classes. Choices from different menus can be added when
their reservoirs are disjoint. Choosing more alternatives within
one menu gives more translates, with only one alternative used.

**Proposition (Projected-hole recurrence for disjoint reservoirs).**
Let \(S\subseteq G\) be the primary support, and let \(E=\pi(G\setminus S)\)
for the reduction \(\pi:G\to Q=\mathbb Z/p^h\mathbb Z\). Adding a
disjoint correction menu with upper support \(C\) gives
\[
       \pi\bigl(G\setminus(S+C)\bigr)
       \subseteq\bigcap_{c\in\pi C}(E+c).                         \tag{1}
\]
In particular \(|\pi C|>|E|\) suffices for full coverage. At a fixed
boundary this bound can be iterated over disjoint corrections.
For \(Q=\mathbb F_p\) and \(E\ne Q\), one addition reduces the
projected hole count to at most \(\max(0,|E|-|\pi C|+1)\). The same
bound holds in \(\mathbb Z/p^h\mathbb Z\) if \(\pi C\) can be
translated to zero and units.

The exact missing set before projecting is
\(\bigcap_{c\in C}((G\setminus S)+c)\), which proves (1). A member of
the projected intersection would require \(x-\pi C\subseteq E\).
Its complement is \((Q\setminus E)+\pi C\). Cauchy–Davenport gives
the prime case. In the prime-power case translate the palette so
it contains zero and its remaining elements are units. If the
complementary sumset is proper, its stabilizer \(K\) is proper.
The unit shifts give \(|\pi C+K|\ge|K|+|\pi C|-1\), because they
are outside the coset containing zero. Kneser gives the claimed
lower bound for the complementary sumset. This only uses the
translation-invariant cardinalities and thus allows a nonzero
reference shift.

A bound for arbitrary prime-power palettes uses their images in
all coarser quotients. Put \(T=\pi C\). When \(E\) is proper,
the new projected hole count is at most
\[
 \max_{0\le e<h} p^e\left(\left\lfloor\frac{|E|}{p^e}\right\rfloor
                     -|T\bmod p^{h-e}|+1\right)_+ .               \tag{2}
\]
Indeed if \(F=\bigcap_{t\in T}(E+t)\) is nonempty then \(F-T\subseteq E\).
Its stabilizer has order \(p^e\) for some \(e<h\). The cardinality
of \(F-T\) is at most \(p^e\lfloor|E|/p^e\rfloor\), and Kneser gives
at least \(|F|+p^e(|T\bmod p^{h-e}|-1)\). This proves (2).

If the fibres of \(\pi\) have size \(d\), the primary support
has at least \(|Q|-b\) complete fibres exactly when \(|E|\le b\).
In particular \(|E|\ge |Q|-\lfloor |S|/d\rfloor\). This is a
necessary density budget for a correction based solely on
\(|T|>|E|\). It also explains why a small relative number of
unprojected holes can still require a large palette.

A refinement from projection modulo \(p^h\) to \(p^{h+1}\) at the
*same upper precision* multiplies the current hole bound by at most
\(p\). This is a genuine recursion over corrections and projections
of a fixed missing set. Passing to the next *upper precision* also
requires control of the new lifts. For instance, the intervals
\([0,p^m)\) and \([0,p^h)\) in \(\mathbb Z/p^{m+1}\mathbb Z\) can be
the lifts of a full old primary support modulo \(p^m\) and a
palette covering modulo \(p^h\). For \(m>h\) their sumset at the new
precision has holes projecting to every class modulo \(p^h\).
Even a full old primary support gives no projected deficit bound
from this information alone.

There is an exact refinement rule for the unrepaired primary.
Let \(\rho:G'\to G\) forget the final upper digit and let \(S'\) be
the new primary support. Put \(S=\rho(S')\), \(E=\pi(G\setminus S)\),
and
\[
       U=\{x\in S:|S'\cap\rho^{-1}(x)|<p\}.
\]
The new projected hole set is exactly \(E\cup\pi(U)\). An absent
coarse residue contributes its entire fibre of holes. A present
coarse residue contributes a hole precisely when it belongs to
\(U\). If the new menu merely contains the old coarse support on
projection, the old projected hole set still bounds the absent
coarse contribution. Thus an inductive bound can use
\(b_{r+1}\le b_r+|\pi(U)|\) at the same projection, after aligning
the normalization. The old primary is used here before applying
its separate correction palette, so a corrected zero deficit
cannot be substituted for \(b_r\) while keeping those sites reserved.

There is a second way to use (1) with a large catalogue of admissible
mask alternatives on one correction reservoir. At a finite set of
boundaries \(u\), let \(E_u\) be the holes projected after any fixed
baseline choices. For \(x\in E_u\) let \(\theta_u(x)\) be the fraction
of catalogue masks whose shift \(b_u\) satisfies \(x-b_u\in E_u\).
Include the baseline among the menu options and draw \(k\) further
masks from the catalogue. The expected number of survivors in the
projected intersections is
\(\sum_u\sum_{x\in E_u}\theta_u(x)^k\). When it is below one,
conditional expectation chooses a single successful menu of at
most \(k+1\) options. This is the restricted-catalogue version of
the averaging step in [Bollobás–Janson–Riordan, Theorem 3.1](https://www2.math.uu.se/~svantejs/papers/sj240.pdf).
It concerns the available mask shifts and can be verified using their
actual values at each boundary.

## A linear reusable layout

**Proposition (Shallow anchors with reusable primary masks).**
Set \(p=41\) and \(s=6\). Use the known local covering widths through
size eleven, padding the size-eleven width to \(13p\), and for
\(r\ge12\) put
\[
 a=\lfloor\log_p(24r)\rfloor,\qquad
 W_r=\max\{13p,\lfloor24r/p^a\rfloor p^a\}.
\]
Assume the smaller sizes have full local covers with these widths.
At a multiple \(N\) of \(p^r\), reserve only the smaller interior
windows, the ordinary digit anchors and the final \(p\)-term
six-digit cover. Their support covers modulo \(p^{D+6}\).
They leave a positive fraction of the window free and the free
sites in the two layers before the final layer are available for
a fixed terminal correction. The primary masks on the remaining
sites can be retained when moving to a larger jump.

The widths are monotone, are linear in \(r\) up to constants, and
are of the form \(b p^a\) with \(1\le b<p\), where the maximum
with \(13p\) can instead use \(a=1,b=13\). The cut \(A=N-W_r\)
aligns to all interior boundaries, since their sizes \(j\) are at
most \(a\). At a size-\(j\) interior boundary \(B\), its assumed
width \(W_j\le p^j\) fits because \(B-A\ge p^j\). At size one
use the ordinary six anchors. Choose the lower digits through
successive interior boundaries, restarting the preceding choice
at the start of the corresponding smaller window when necessary.
Every preceding choice then uses indices strictly before that
window. This works using the union of the reserved intervals.
They occupy a fraction at most \(\sum_{j\ge2}W_j/p^j<1/35\).
Away from these intervals there are 35 sites per ordinary layer
after choosing the six anchors. The final block lifts the low
cover from \(D\) to \(D+6\). No size-two or larger boundary occurs
within the last \(3p\) sites.

For reuse, let the old width be \(W'\le W_r\). Relative to the
boundary, the valuations of the old offsets stay the same because
\(v_p(N-d)=v_p(d)\) for \(0<d<W_r<p^r\). The newly exposed
interior reservations end at or before the old start. Use the same
correction sites in both windows. Embed the primary masks on
their old relative sites. Their weight polynomials are multiplied
by the ratio of the two normalization factorials, of valuation
\(D-D'\) where \(D'=J(W'-1)\). Thus an old common lower class
modulo \(p^{D'+6}\) embeds as a common lower class modulo
\(p^{D+6}\) at the actual boundary, whenever the old equality holds
there. For \(r\ge18\) the new lower cutoff has \(D+6\le r\), so
the lower-class equalities for that layout can be tested at zero.
The correction options remain independent of the embedded primary
menu. Each new depth can enlarge the primary menu within its sites.
For growing correction windows, permanently assign eight of the
35 free offsets in each ordinary layer to correction. The primary
uses the remaining 27. This preserves reuse when later corrections
extend farther back. The available primary bits are at least
\((27/p)(1-1/35)W_r-O(1)\). Since \(W_r\ge12r\) and \(D\le W_r/40\),
this exceeds \((D+r)\log_2 p\) by a positive linear margin. This
count places no condition on how the sums are distributed.

This gives an all-depth implication with an explicit remaining
input. Supply the finite smaller covers in these widths, and at
every larger boundary find primary masks in one common lower
class with \(|\pi H|<|\pi C|\) for the chosen terminal correction.
The anchors and (1) then give the full local lift. The boundary
induction and compactness give \(f(1,41)=\infty\). The implication
requires a bound on the actual primary holes at the new precision.

## Bounds for underfilled fibres

**Proposition (A primitive collision bound for newly underfilled fibres).**
Let \(G'=\mathbb Z/p^{m+1}\mathbb Z\) and let \(\rho:G'\to G=\mathbb
Z/p^m\mathbb Z\) forget the final digit. Give the primary menu a
probability law \(\mu\) with positive mass on every supported residue
and put \(\alpha=\rho_*\mu\). Write \(E=\pi(\{x:\alpha(x)=0\})\) for
the projected absent coarse residues. Define
\[
 D_{\rm top}=p\sum_{y\in G'}\mu(y)^2-\sum_{x\in G}\alpha(x)^2
           =p^{-m}\sum_{p\nmid \xi}|\widehat\mu(\xi)|^2,
 \qquad \widehat\mu(\xi)=\sum_y\mu(y)e^{2\pi i\xi y/p^{m+1}}.
\]
For each projected class \(q\notin E\), put
\(\beta_q=\min_{\pi(x)=q}\alpha(x)\). Then
\[
       \sum_{q\in\pi(U)\setminus E}\beta_q^2\le(p-1)D_{\rm top}.       \tag{3}
\]
In particular, if \(\beta_q\ge\lambda/p^m\) off \(E\), there are at
most \((p-1)p^{2m}D_{\rm top}/\lambda^2\) new projected holes outside
\(E\). Without a pointwise lower mass hypothesis, put
\(A_{\rm coarse}=\sum_x(\alpha(x)-p^{-m})^2\). Then
\[
 |E\cup\pi(U)|\le
 p^{2m}\left(\sqrt{A_{\rm coarse}}+
                  \sqrt{(p-1)D_{\rm top}}\right)^2 .              \tag{4}
\]

The row contribution
\(d_x=p\sum_{\rho(y)=x}\mu(y)^2-\alpha(x)^2\)
is always nonnegative. At a present but underfilled coarse residue,
at most \(p-1\) entries of that row have positive mass. Cauchy–Schwarz
gives \(d_x\ge\alpha(x)^2/(p-1)\). Choosing one witness row from
each new projected hole gives (3). For (4), choose a witness row
for every class of \(E\cup\pi(U)\), allowing an absent row with
\(\alpha(x)=d_x=0\). For each witness,
\(p^{-m}\le|\alpha(x)-p^{-m}|+\sqrt{(p-1)d_x}\). The triangle
inequality in the Euclidean norm gives (4). In Parseval, frequencies
divisible by \(p\) are exactly those that factor through \(\rho\).
Their squared coefficients give the coarse collision term.

For representation counts, write \(n_{x,j}\) for the multiplicity
of lift \(j\) of \(x\), \(n_x=\sum_jn_{x,j}\), and for \(n_x>0\)
define the normalized imbalance
\[
 B(x)=p\sum_j(n_{x,j}/n_x)^2-1 .
\]
Under the mask-count law this is \(d_x/\alpha(x)^2\). It is also
the sum of the squares of the \(p-1\) nontrivial Fourier
coefficients of the conditional digit law, by Parseval on
\(\mathbb F_p\). Any underfilled row has \(B(x)\ge1/(p-1)\).
Choosing one row per projecting class gives
\[
 |\pi(U)|\le(p-1)\sum_{q\in Q}
        \max_{\pi(x)=q,\ n_x>0} B(x),
\]
with empty maxima set to zero. This also bounds the count using
the sum of \(B(x)\) over all present rows in place of the sum
of maxima. To certify one complete projected fibre, choose
\(q\notin E\) and require \(\max_{\pi(x)=q} B(x)<1/(p-1)\).
The same threshold on the sum inside that fibre suffices,
and is stronger than the maximum condition.

An integer version subtracts the contribution of the most
balanced count profile. Let
\(F_k(n)=k a^2+b(2a+1)\), where \(n=ka+b\) with \(0\le b<k\).
This is the minimum square sum of \(k\) nonnegative integer
counts of total \(n\), attained by counts differing by at most
one. Rows with \(n_x<p\) are incomplete. For \(n_x\ge p\), put
\[
 R_x=\sum_j n_{x,j}^2-F_p(n_x),\qquad
 \delta_x=F_{p-1}(n_x)-F_p(n_x)>0.
\]
If a lift is missing, \(R_x\ge\delta_x\), since the counts fit
in at most \(p-1\) bins. The strict gap follows because every
minimizer for \(p\) bins is positive when \(n_x\ge p\).
Thus one may replace the normalized imbalance test by
\(R_x/\delta_x<1\) on every row in the chosen projected fibre,
provided they all have \(n_x\ge p\).

The bound can use a lower class selected by averaging. Let \(C_k\)
be the two-mask collision probability of the unconditioned primary
law modulo \(p^{L+k}\) in the window units, where \(L\) is the
anchor cutoff. For a common lower class \(b\) of probability
\(w_b>0\), condition on that class and apply (4) to the resulting
upper law. Averaging over \(b\) with weights \(w_b^2/C_0\) gives
\[
 \overline{A}_{\rm coarse}=C_m/C_0-p^{-m},\qquad
 \overline{D}_{\rm top}=(pC_{m+1}-C_m)/C_0.
\]
The averages follow by grouping collisions by their lower class.
Cauchy–Schwarz in the cross term of (4) shows there is a lower
class whose projected hole count obeys (4) with these averaged
quantities. At an actual boundary this is sufficient when the
right side is strictly smaller than the disjoint correction
support. The factorial estimate is on the difference of adjacent
collision probabilities, with the old coarse spread kept explicit.

**Proposition (Affine boundary averaging of the primitive collision term).**
Let \(N=p^r u\) and use a window with \(D\le r\).
Every mask sum in window units at precision \(p^{r+D}\) has the
form \(a+p^ru b\), where \(a,b\) are its integer constant and
linear Taylor coefficients at zero. Fix a distribution on masks
independently of \(u\). This may be a law conditioned on a fixed
lower class when \(L\le r\), since that class is independent of
\(u\). Put \(M=p^{r+D}\), let \(A,B\) be the constant and linear
coefficient differences of two independent draws, and write
\(C_M(u)\) and \(C_{M/p}(u)\) for the corresponding collision
probabilities at the actual boundary.

For \(0\le j\le D\), average over \(u\bmod p^D\) in the class
\(u_0\bmod p^j\). With \(A_0=A+p^r u_0 B\), the exact average is
\[
 \overline{pC_M-C_{M/p}}
  =p\Pr(A_0\equiv0\pmod M,\ B\equiv0\pmod{p^{D-j}})
   -\Pr(A_0\equiv0\pmod{M/p},\ B\equiv0\pmod{p^{D-j}}).
                                                                    \tag{5}
\]
Indeed write \(u=u_0+p^j v\). If \(v_p(B)<D-j\), the difference
\(A_0+p^{r+j}v B\) is uniform on a coset of a nonzero subgroup
of \(\mathbb Z/M\mathbb Z\). This subgroup contains the subgroup
of order \(p\), so either both collisions are infeasible or the
coarse collision is exactly \(p\) times as probable as the fine
one. These pairs cancel in (5). For \(B\equiv0\pmod{p^{D-j}}\)
the difference is fixed and its contribution is as displayed.
The expansion is exact because \(2r\ge r+D\).
For a fixed lower-class law the left side is precisely the
average of \(D_{\rm top}\) at upper precision \(r+D-L\), when
\(0\le L<r+D\).

The maximum of the nonnegative collision term on a class of
\(p^{D-j}\) boundary parameters is at most \(p^{D-j}\) times (5).
This can lose the entire factor. When \(D-j=1\), consider one
coarse row with equally likely top digit lines \(z=v b\), one
for each \(b\in\mathbb F_p\). At \(v=0\) the row has one
supported digit. At every other parameter it has all \(p\) digits
and zero primitive collision term. A uniform estimate from
averaging therefore needs a sufficiently small mean or a
separate bound on exceptional boundary classes.

The boundary dependence also has an exact expansion by levels.
For \(1\le k\le D\), let \(w_k(z)\) be the probability of pairs with
\(v_p(B)=D-k\), \(p^{r+D-k}\mid A\), and
\[
 z=-\frac{A/p^{r+D-k}}{B/p^{D-k}}\pmod{p^k}.
\]
Such a pair contributes a fine collision in the single class
\(z\bmod p^k\), and a coarse collision in its parent class modulo
\(p^{k-1}\). Consequently the deviation of
\(pC_M(u)-C_{M/p}(u)\) from the full mean is
\[
  \sum_{k=1}^D\left(
       p w_k(u\bmod p^k)-\sum_{z\equiv u\bmod p^{k-1}}w_k(z)
                \right).                                           \tag{6}
\]
A uniform bound is the mean plus the sum of the maximal sibling
imbalances at each level.

The factorial recurrence limits which sites affect those
imbalances at each refinement. For the site of offset \(i\),
write \(P_i(X)=\prod_{j=1}^i(X-W+j)\). The derivative \(P'_i(0)\)
is a sum of products with one factor removed. At least
\(\lfloor i/p\rfloor-1\) of the remaining factors are multiples
of \(p\) in every term. Thus \(P'_i(0)\equiv0\pmod{p^t}\) for
\(i\ge p(t+1)\). Varying the last \(t\) boundary digits
\(u=u_0+p^{D-t}v\) therefore changes the mask values modulo
\(p^{r+D}\) only through their first \(p(t+1)\) sites. The
remaining sites affect the baseline residue at \(u_0\) and
their counts enter (6). The derivative observation does not
give a bound on the distribution of those baseline residues.

**Proposition (Short fresh prefixes cannot supply an independent correction).**
Suppose the window grows from width \(W-m\) to \(W\) at a
boundary divisible by \(p^r\). Let \(L=J(W-1)+6\le r\),
\(1\le m<W-1\), and suppose \(2W^{m-1}<p^L\). The subset
sums on the \(m\) newly exposed earlier sites are all distinct
modulo \(p^L\) in the new window units. An independent menu
restricted to those sites and using a common lower class
therefore has at most one option.

At zero the weights on these sites are the signed products
\((-1)^j(W-1)\cdots(W-j)\) for \(0\le j<m\), with the empty
product equal to one. In increasing order their magnitudes
grow by factors at least \(W-m+1>2\). A nonzero difference
of two masks has a largest summand that dominates all earlier
ones. Its absolute value is less than \(2W^{m-1}\), so the
difference is nonzero modulo \(p^L\). Since \(p^r\mid N\) and
\(r\ge L\), specialization at zero preserves those residues.
This proof even allows the full freshly exposed prefix, before
removing any newly reserved anchor sites.

For any monotone \(W_r=\Theta(r)\) schedule with \(L\le r\),
only \(O(\log R)\) depths in \([R,2R]\) can offer a nontrivial
independent menu on fresh sites alone. A violation of
\(2W^{m-1}<p^L\) requires \(m=\Omega(R/\log R)\) because
\(L=\Theta(R)\), and the cumulative increase in widths is \(O(R)\).
At the other depths, including those with no width increase,
translation by a singleton cannot shrink the projected hole
count. This limits an induction that keeps the old lower class
fixed and tries to resolve each new lift through a fresh prefix.

Fresh prefixes can still combine with different old lower
classes. If the normalization change is \(g=p^\Delta v\)
with \(v\) a unit, fix a new lower class \(\ell\bmod p^L\).
Each prefix sum \(t\equiv\ell\pmod{p^\Delta}\) selects the old
class \(a_t=v^{-1}((\ell-t)/p^\Delta)\bmod p^{L-\Delta}\).
Use an integer representative for \(a_t\). Writing an old
mask as \(a_t+p^{L-\Delta}x\), this prefix contributes
the translate \((t+g a_t-\ell)/p^L+v x\).
The new upper support is the union of these translates over
the prefix choices, with the old upper supports evaluated at
the new precision. Its projected missing set is bounded by the
intersection of the shifted projected hole sets from the selected
old classes. This permits growth even when no two fresh prefix
sums share a lower class.

**Proposition (Changing the last digit requires a long interval of edits).**
Suppose \(p^r\mid N\) and two masks in a window of width \(W\ge2\)
agree modulo \(p^{T+r-1}\) but differ modulo \(p^{T+r}\), where
\(T=J(N-1)\). The difference between the largest and smallest
indices on which they differ satisfies
\[
 d>\frac{(r-1)\log p-\log 3}{\log W}.
\]
Normalize their difference by the earliest changed factorial
\((N-w)!\) to obtain the value of an integer polynomial \(Q\).
Its terms are rising factorial products of lengths at most
\(d\), with coefficients in \(\{-1,0,1\}\). The coarse
congruence implies \(Q(N)\equiv0\pmod{p^{r-1}}\), since
\(J(N-w)\le T\), and hence \(p^{r-1}\mid Q(0)\).

The magnitudes at zero grow by factors at least two until
the final pair, whose magnitudes coincide. Every other
largest term dominates the sum of its predecessors. The
final pair may cancel at zero, and if earlier terms remain
the same dominance applies to them. Thus the only nonempty
signed mask difference with \(Q(0)=0\) combines precisely
the two final factorials with the same sign. That difference
has magnitude \(N(N-2)!\) and is already zero modulo
\(p^{T+r}\), since \(v_p(N-1)=0\). Otherwise
\(0<|Q(0)|<3W^d\) by the same geometric bound. This proves
the stated lower bound. In particular, if edges in a coarse
fibre join masks differing within shorter intervals, the
top digit is constant on each connected component. A complete
coarse fibre requires at least \(p\) such components.

## Deterministic short correction reservoirs

**Proposition (Short terminal menus with growing projected support).**
In the shallow-anchor layout, for sufficiently large \(h\) with
\(h\le r/2\), a terminal reserve using \(O(h/\log h)\) sites has a
fixed menu whose projected support modulo \(p^h\) has cardinality
at least \(2^{c h/\log h}\) for some \(c>0\). It uses no sites in
the final anchor layer and leaves the other free sites for the
primary. The menu depends on \(h\) and the reserved site pattern.
For a fixed such pattern and \(h\), the menu is reusable at every
sufficiently large boundary.

Choose a multiple \(V\) of \(p\) just below
\((\log p)h/(2\log h)\), and use eight free sites per untouched
ordinary layer in the last \(V\) terms, excluding the final layer.
The same interior-reservation count costs at most
\(V\sum_{j\ge2}W_j/p^j<V/35\): a protected interval meeting this
piece must end within it, and there are at most \(V/p^j\) such
endpoints of size \(j\). Thus the number \(n\) of sites is at least
\((8/p)(1-1/35)V-O(1)\). Normalize by \((N-V)!\) and put
\(d=J(V-1)\). At zero the weights are signed descending products.
Their absolute values strictly more than double between successive
chosen offsets, so two masks have distinct integer sums there.
Any difference has magnitude less than \(2(V-1)!<p^h\) for all
sufficiently large \(h\). This proves injectivity modulo
\(p^{d+6+h}\) at zero. Since \(d+6+h\le r\), the same residues
are obtained at the actual boundary.

By pigeonhole a common lower class modulo \(p^{d+6}\) contains at
least \(2^n/p^{d+6}=2^{\Omega(h/\log h)}\) masks, using
\(d\le V/(p-1)\) and \((8/p)(1-1/35)>\log_2(p)/(p-1)\).
Their projected upper residues are distinct. Multiplying by the
normalization ratio carries the common lower class to precision
\(D+6\) and acts by a unit on the projected shifts modulo \(p^h\).
The menu can be constructed by grouping the exact mask sums at
zero. This gives correction supply against an upper bound on
projected holes that grows more slowly than the menu size.

### Fixed palettes on 50 or 57 sites

**Proposition (Exact fixed palettes for one and two projected digits).**
In the terminal \(3p\)-term window, 50 free sites supply all 41
projected shifts modulo \(p\), and a separate allocation of 57
free sites supplies all \(41^2\) projected shifts modulo \(p^2\).
Both allocations preserve the lower cutoff \(D+6\) after embedding.
They work at every boundary with \(p^9\mid N\) and \(p^{10}\mid N\),
respectively. They are alternative reserves for the primary family.
Three smaller alternatives have one, two or three independent
binary switches on 11, 26 or 41 sites and give respectively
2, 4 or 8 distinct projected shifts modulo \(p\).

In units of \((N-3p)!\), the cutoff is \(2+6=8\).
The masks only use free sites in the first two layers, omitting
the six ordinary anchors in each and leaving the last layer to
its six-digit cover. Their sums at zero vanish modulo \(p^8\).
After division by \(p^8\) the projected residues are exact, and
specialization transfers modulo \(p^{8+h}\) whenever \(r\ge8+h\).
The local-to-global ratio is \(p^{D-2}\) times a unit. Thus a
full projected palette stays full at every actual boundary.
The corresponding large-family condition is that at least one
complete projected fibre survives at the full upper precision.
The original nine-digit mask archive also gives all \(p^3\)
projected shifts on at most 70 sites by the same transfer at
\(r\ge11\).
For the binary cases each signed difference vanishes modulo
\(p^8\). Use the union of the negative alternatives as a
reference mask. The differences then compose additively and
the low class stays fixed because the switch sites are disjoint.
The three binary cases tolerate up to 1, 3 or 7 projected holes.
The [witness file](erdos404_reusable_palettes.txt) and
[replay](verify_erdos404_reusable_palettes.py) check the fixed
footprints, anchor disjointness and projected counts.

~~~sh
python3 research/factorial/verify_erdos404_reusable_palettes.py
~~~

**Proposition (A 142-option fixed terminal menu).**
An alternative 50-site allocation has 142 options sharing the
zero class modulo \(p^8\) in the same terminal units. Their
projected support sizes modulo \(p,p^2,p^3\) are \(40,135,142\),
respectively. These give sufficient projected hole bounds
\(39,134,141\) at the corresponding scales by (1).

The [142 masks](erdos404_reusable_terminal_masks.txt) use the first
25 non-anchor offsets of each of the two layers before the final
anchor. The [exact replay](verify_erdos404_reusable_terminal_masks.py)
computes the integer negative-boundary weights and checks each
projected size. As in the preceding proof this palette transfers
uniformly whenever \(r\ge8+h\).

~~~sh
python3 research/factorial/verify_erdos404_reusable_terminal_masks.py
~~~

## Asymmetric allocation at depth twelve

**Proposition (Projected repair in the first size-twelve window).**
At \(N=p^{12}\) retain the 533-term window and the disjoint anchor,
early, middle and late site assignments of the
[first size-twelve certificate](ERDOS_404_ONE_DIGIT_LIFT.md#the-first-size-twelve-boundary).
Enlarge the middle menu and keep the late menu unchanged. With
160,000 middle masks the primary support leaves 45 holes in
\(\mathbb Z/p^6\mathbb Z\). They project to 45 classes modulo \(p^2\).
The empty mask and a single nonzero option from the disjoint
early menu cover them, since that shift separates the projected
hole set from its translate. With 170,000 middle masks the projected
hole count is 19, below the 37 projected options in the full early
menu. These are exact checks at the same boundary and precision.

The middle generator preserves the 18 anchor digits after
transport to the 533-term units. It searches in the original
328-term normalization with constant divisible by \(p^{13}\)
and derivative divisible by \(p^4\). At \(N=p^{12}\) that is
enough to preserve the local lower class. No trailing anchor
or old late site is used in the enlarged middle masks. The
retained old and new primary masks can be combined with the early
menu because all three sets of sites are disjoint.

The primary reaches every residue modulo \(p^5\) at every tested
pool size. Thus \(E=\varnothing\), and its entire projected hole
set comes from \(U\). At the baseline all \(p^5\) coarse fibres
are underfilled. The checker reads the 41 lifts of each coarse
residue and counts the fibres with at least one but fewer than
41 hits. From 140,000 middle residues onward, every underfilled
fibre is missing exactly one lift.

| Middle masks | Full holes | Underfilled fibres | Projected modulo \(p\) | Projected modulo \(p^2\) |
|---:|---:|---:|---:|---:|
| 7,269 | 2,045,853,257 | 115,856,201 | 41 | 1,681 |
| 50,000 | 14,460,763 | 13,614,328 | 41 | 1,681 |
| 100,000 | 44,268 | 44,260 | 41 | 1,681 |
| 140,000 | 432 | 432 | 41 | 377 |
| 150,000 | 126 | 126 | 39 | 122 |
| 160,000 | 45 | 45 | 26 | 45 |
| 170,000 | 19 | 19 | 16 | 19 |
| 180,000 | 8 | 8 | 7 | 8 |

The early menu has 37 distinct projected shifts modulo \(p^2\).
The table counts distinct middle residues with one eligible mask
per residue. The replay keeps the old residues and ranks the new
ones in a fixed order.
At 160,000 the exact check uses the nonzero shift \(749499367\)
in the upper group. At 170,000 inequality (1) suffices by
cardinality alone. The low projection remains saturated across
the first three allocations even as the full hole count drops
from over two billion to 44,268.

For the law uniform on pairs of distinct middle and late
residues at the 160,000 stage, the exact replay certifies
\(\sum_{\pi(x)=q} B(x)>3621\) in **every** class \(q\) modulo
\(p^2\), including the 1,636 complete projected fibres. Each
class contains \(p^3=68{,}921\) coarse rows, so every class also
has a row with \(B(x)>3621/68{,}921>1/40\). Both conditional
imbalance tests therefore fail for these weights, despite
the complete fibres. The checker uses exact integer counts
and rounds each normalized term down to a multiple of
\(2^{-32}\) before summing.

The collision bound (4) cannot certify this repair with uniform
sampling of mask pairs. At the 160,000 stage give each of the
\(K=160000\cdot550455\) pairs equal probability, keeping all
late masks when sampling. Put \(n=p^5\), \(M=pn\), and
\(t=K\bmod M\). The right side in (4) is at least
\[
 n^2(A_{\rm coarse}+D_{\rm top})
  = n^2p\sum_{y\in G'}(\mu(y)-1/M)^2
 \ \ge\ \frac{n\,t(M-t)}{K^2}>83{,}679.
\]
For the last inequality, multiply each \(\mu(y)\) by \(K\).
The integer squared deviations from \(K/M\) are minimized
when the counts differ by at most one, with \(t\) counts rounded
up. Any two counts differing by at least two can be brought
closer and would strictly reduce the squared deviation. Thus
even the best integer count profile at this sample size misses
the threshold \(p^2=1{,}681\). This obstruction is for (4) with
uniform mask pairs. It leaves bounds based on the actual
low-multiplicity tail or a different law available.

The fixed terminal palettes above compete with the late menu
in this example. Filtering the old nine-digit mask file to
avoid the 11-site switch leaves 260 masks. Filtering for any
of the 26-, 41-, 50- or 57-site footprints in the fixed-palette
checker leaves only the empty mask. Even multiplying their
remaining counts by the original middle and early menu sizes
and the respective palette size gives fewer than \(p^6\) upper
choices with a fixed anchor fill. This exact compatibility test
shows that a primary menu for those fixed palettes has to be
built on the complementary sites.

The [middle-mask generator](generate_erdos404_prime41_size12_middle.cpp)
and the [size-twelve checker](verify_erdos404_prime41_size12_first_boundary.cpp)
replay the table without depositing a separate enlarged mask file.
The checker verifies the lower classes at the literal boundary.
The generator uses two levels of nested-lattice matching in each
half, followed by a final join. Replay from the repository root
with GCC 13.3.0 and `xz` 5.4.5.

~~~sh
mkdir -p .scratch
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/generate_erdos404_prime41_size12_middle.cpp -o .scratch/generate_size12_middle
g++ -std=c++20 -O3 -march=native -fopenmp -Wall -Wextra \
  research/factorial/verify_erdos404_prime41_size12_first_boundary.cpp -o .scratch/verify_size12
for seed in 40412401 40412402 40412403; do
  .scratch/generate_size12_middle "$seed" > ".scratch/size12_middle_${seed}.txt"
done
LC_ALL=C sort -u research/factorial/erdos404_prime41_size11_witnesses.txt \
  .scratch/size12_middle_4041240[123].txt > .scratch/size12_middle_enlarged.txt
set -o pipefail
xz -dc research/factorial/erdos404_prime41_size9_witnesses.txt.xz \
  | OMP_NUM_THREADS=7 .scratch/verify_size12 --projected-calibration \
      research/factorial/erdos404_prime41_size12_first_boundary.txt \
      research/factorial/erdos404_prime41_size11_witnesses.txt \
      .scratch/size12_middle_enlarged.txt
~~~

## The permanent 57-site allocation at depth twelve

**Proposition (A complete projected fibre with the permanent 57-site allocation).**
At \(N=p^{12}\), in the 533-term window, primary masks avoiding
all 57 permanent palette sites achieve every residue
\(p^{20}z\bmod p^{24}\), \(0\le z<p^4\), in units of
\((N-533)!\). Thus the primary contains the complete zero
fibre for reduction modulo \(p^2\) in the upper group.
It preserves the 18 anchor digits. Each of the 1,681 fixed
terminal options translates this fibre into a distinct
projected class. The ordinary anchors and the final 41-term
anchor layer then give full coverage modulo \(p^{24}\).

The primary uses the 363 sites that remain after removing the
12 six-site ordinary anchor sets, the final 41-term layer,
and the 57 palette sites. The [mask generator](generate_erdos404_prime41_size12_permanent_fibre.cpp)
orders the free sites within each ordinary layer using the seed.
It enumerates the masks of short consecutive ranges and joins
disjoint child ranges at increasing low precisions. The final
join retains only masks that vanish modulo \(p^{20}\). The
five seeds supply 2,754,429, 69,805, 1,497, 29 and 1 new upper
residues, respectively. After reconstruction it emits one
46-byte packed mask per residue. Bit indices refer to the free
sites in increasing order and the unused high bits are zero.
An independent arithmetic path in the
[exact replay](verify_erdos404_prime41_size12_permanent_fibre.cpp)
recomputes the actual residues from the masks, validates the
ordinary anchors and fixed palette, and checks all \(p^4\)
representatives of the complete fibre. The final anchor
uses the [existing six-digit cover](verify_erdos404_prime41_packets.cpp),
whose final-block weights transfer modulo \(p^6\) since
\(p^6\mid N\). This verifies the actual boundary \(N=p^{12}\).
The one-witness-per-residue law has \(B(x)=0\) on this fibre.

Replay using GCC 13.3.0. The witnesses are streamed directly
to the checker.

~~~sh
mkdir -p .scratch
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/generate_erdos404_prime41_size12_permanent_fibre.cpp -o .scratch/generate_size12_fibre
g++ -std=c++20 -O3 -march=native -Wall -Wextra \
  research/factorial/verify_erdos404_prime41_size12_permanent_fibre.cpp -o .scratch/verify_size12_fibre
set -o pipefail
.scratch/generate_size12_fibre research/factorial/erdos404_reusable_palettes.txt \
  40412002 40412003 40412004 40412005 40412006 \
  | .scratch/verify_size12_fibre research/factorial/erdos404_reusable_palettes.txt
~~~

The [dense-fibre construction](ERDOS_404_DENSE_PRIMARY_FIBRES.md)
gives a separate disjoint two-family calibration and permanent
lifts on two depth-twelve boundary progressions.
