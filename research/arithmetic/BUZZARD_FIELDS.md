# Unbounded local coefficient degrees in level one

At weight **4158** the slope-30 factor of \(T_2\) has six roots. Divide
them by \(2^{30}\). Four reduce to the primitive fifth roots of unity
in characteristic two. They give a single unramified quartic orbit.
The other two are rational over \(\mathbb Q_2\). At weight **2097268**
the ten roots of slope 57 give six rational roots and a quartic with
ramification index two and residue degree two.

There is also a mechanism for degree doubling. At the exact depth of
a merger the scaled block retains a copy of the previous block in
one corner of a reversal matrix. On characteristic polynomials this
implements the substitution \(X+X^{-1}\). Iterating gives unramified
coefficient fields of degree \(2^n\) for every \(n\ge1\).

These are negative answers to [Buzzard, *Questions about slopes of
modular forms*, Questions 4.3 and 4.4, p. 12](https://www.numdam.org/item/AST_2005__298__1_0.pdf#page=13),
in the latter case already at \((N,p)=(1,2)\). The
[weight-4158 certificate](#a-standalone-quartic-certificate) needs only
classical Fourier expansions. The [unbounded family](#an-iterated-merger)
uses the internal theorem [BC1](BUZZARD_CALEGARI.md), including the
proof of its block bounds. The two arguments have separate dependencies.

[Buzzard–Calegari, Corollaries 1 and 2](https://arxiv.org/pdf/math/0311364#page=3)
deduce rationality over \(\mathbb Q_2\) for normalized finite-slope
overconvergent eigenforms in tame level one and weight zero from
distinct slopes. In positive classical weight, several eigenvalues
can have the same slope. The argument below separates them by the
residues of their unit parts.

## Eigenvalues and fields

Work with \(v=v_2,\ v(2)=1\) and a fixed embedding in
\(\overline{\mathbb Q}_2\). Set \(k=4K+2e\ge12,\ e=0,1\),
\(d=\lfloor(K-e)/3\rfloor\), and take the classical cusp space of level
one. Its standard triangular basis is
\[
 h_j=\Delta^j E_4^{K-3j-e} E_6^e,\qquad 1\le j\le d.
\]
Use the usual level-one ring theorem and \(\Delta=(E_4^3-E_6^2)/1728\).
The Hecke matrices are rational, commute and admit a simultaneous
eigenbasis by Petersson self-adjointness over \(\mathbb C\), then
algebraic base change. On an eigenvector the \(n\)-th coefficient is
the first coefficient times the \(T_n\)-eigenvalue, by the Fourier
formula for \(T_n\). Hence we can normalize, and distinct normalized
eigenforms have distinct systems of eigenvalues.

Every local conjugate of such a form has the same \(v(a_2)\). Its
local field degree is therefore at most the multiplicity of that slope.
In particular BC1 (14a) gives the bound
\(1+\lfloor\frac12\log_2(K-2)\rfloor\) when the space is nonempty.
Indeed a nonsingleton of span \(r=b-a\) satisfies
\(2r\le E_a(a+b)\le v(K-a-b)\), with \(2\le a+b<K\).

For a **simple** \(T_2\)-eigenvalue \(\alpha\) the eigenspace is a
line over \(\mathbb Q_2(\alpha)\). All other Hecke operators preserve
it, so this field is the full local coefficient field. In particular
a simple degree-\(m\) factor gives an orbit of exactly \(m\) forms.
A local factor refers throughout to an irreducible factor over
\(\mathbb Q_2\), with no claim about the global Galois group.

## A standalone quartic certificate

**Theorem QF1 (A counterexample in weight 4158).**
There is a normalized level-one form of weight \(4158\) with
\(v(a_2)=30\) whose local coefficient field is the unramified quartic.

*Proof.* Write
\[
 \det(1-ZT_2)=\sum_{j=0}^d c_j Z^j,\qquad
 F_s(X)=\sum_{j=0}^d 2^{-sj-y}c_j X^{d-j},\quad
 y=\min_j(v(c_j)-sj).
 \tag{1}
\]
The roots of \(F_s\) are the eigenvalues divided by \(2^s\). Its
reduction has a power of \(X\) for the roots of positive valuation,
with the remaining nonzero roots recording the units. This also follows
directly by factoring over a splitting field and making each linear
factor primitive. The factors for negative valuations then reduce to
constants. In particular any simple residue root lifts uniquely in
the unramified extension with that residue field by Hensel's lemma.
Its residue degree forces equality of the field degrees.

Here \(K=1039,\ e=1,\ d=346\). The [full matrix
check](audit_buzzard_quartic.py) works modulo \(2^{2768}\).
It expands \(\Delta=q\prod_{j\ge1}(1-q^j)^{24}\) and the standard
divisor sums for \(E_4,E_6\) through \(q^{692}\). Starting at
\(E_4^{1038}E_6\), multiply successively by \(\Delta/E_4^3\)
to get the columns \(h_j\). With \(B_{ij}=[q^i]h_j\) and
\(H_{ij}=[q^{2i}]h_j\), solve and check \(BT=H\) on the full square.
The correction \(2^{4157}h_j(q^2)\) vanishes at this precision.
The unit lower triangular \(B\) makes the solution unique.

The entry check gives
\[
 v(T_{ij})\ge 8i-4j-1.
 \tag{2}
\]
Every positive exponent here is below 2768. In the basis \(16^j h_j\)
row \(i\) consequently costs at least \(4i-1\) in valuation.
For \(s=30\) a principal minor of size \(j\) involving an index
above 14 contributes to \(2^{-30j}c_j\) with valuation at least
\[
 2j^2-29j+4(15-j)=2j^2-33j+60\ \ge -76.
\]
Use the sum of the first \(j\) row costs and replace the last
index by at least 15 if \(j<15\). Diagonal changes of basis leave
principal minors unchanged.

For the leading square of size 14, the valuations after subtracting
\(30j\), starting with \(j=0\), are
\[
 0,-24,-48,-64,-80,-80,-79,-79,-79,-80,-80,-63,-46,-21,4 .
\]
All are determined at the stated precision. Thus \(y=-80\) and
\[
 \overline F_{30}=X^{336}(X^6+X^5+X+1)
 =X^{336}(X+1)^2\underbrace{(X^4+X^3+X^2+X+1)}_{\Phi_5}.
 \tag{3}
\]
The order of 2 modulo 5 is four, so \(\Phi_5\) is irreducible over
\(\mathbb F_2\). Its four simple roots lift as claimed. This uses
neither a conjectural polygon nor a simplicity assumption. \(\square\)

## Isolating the actual slope polynomial

We explain the higher precision calculation, including the interactions
with other slopes. Let \(G_s\) be the monic polynomial of the unit roots
of (1), with multiplicities. All numerical factorizations below are in
the variable \(X=a_2/2^s\). To recover the corresponding monic factor
for \(T_2\) replace a degree-\(m\) polynomial \(g\) by
\(2^{ms}g(X/2^s)\).

For general \(k\) the same bound (2) follows from just the coordinate
calculation in [BC1, (2) and the classical basis change](BUZZARD_CALEGARI.md).
In the \(64^j h_j\) basis the even-coefficient part is \(V_0^{-1}CV\).
The entries of \(C\) have valuation at least \(2i+2j-1\).
The lower triangular \(V,V_0^{-1}\) have valuation at least \(2(i-j)\)
where supported, by the binomial formula for the basis columns and
unit triangular inversion. Hence the product still has the bound
\(2i+2j-1\). The classical correction has valuation at least
\(k-1+6j-6i\), since the unscaled triangular Fourier inverse is integral.
This suffices as \(k\ge12d\). Undo the scaling to get (2).

Let \(N\le d\). Compute the leading \(N\)-square of \(T_2\) using only
the first \(N\) basis forms through \(q^{2N}\). The first \(N\)
coordinates are determined by these rows by triangularity. For a
nonnegative integer slope \(s\) and precision \(P\), the correction
can be omitted when \(k-1\ge sN+P\). The leading determinant has
constant coefficient one in \(Z\), so its normalized minimum \(y_N\)
is at most zero. The omitted correction thus costs at least \(P\)
after normalization. The same row argument as above bounds every
omitted principal minor after slope scaling from below by
\[
 b_s(N)=4(N+1)+\min_{j\ge1}\{2j^2-(s+3)j\}.
 \tag{4}
\]
Use \(N=d\) or increase \(N\) until \(b_s(N)\ge y_N+P\).
Then \(y=y_N\) and (1) agrees modulo \(2^P\) with its leading-square
version multiplied by \(X^{d-N}\).

Let \(l,r\) be the first and last minimizing indices. Reduce the
normalized degree-\(N\) polynomial \(f\) modulo two as
\(\bar g\bar h\) where \(\bar h=X^{N-r}\), \(\bar g(0)=1\),
\(\deg\bar g=r-l\). Lift \(g\) monic of this degree. Given a product
correct modulo \(2^j\), solve over \(\mathbb F_2\)
\[
 E=(f-gh)/2^j,\qquad
 \delta g=E\bar h^{-1}\bmod\bar g,\qquad
 \delta h=(E-\delta g\,\bar h)/\bar g.
\]
Add \(2^j\) times the corrections. The remainder condition gives
uniqueness even when the degree of the cofactor drops on reduction.
Its degree stays at most \(N-\deg g\). For the full polynomial the
same lifted product works modulo \(2^P\) on multiplying the cofactor by
\(X^{d-N}\). Uniqueness and passage to the limit give \(g=G_s\bmod
2^P\), since the limiting cofactor cannot vanish at units and all
roots of \(g\) are units. This procedure never identifies a diagonal
submatrix with a characteristic factor.

The [factor checker](check_buzzard_fields.py) uses \(P=96\).
It searches for linear roots by successive binary substitutions and
removal of common powers of two. For each distinct reported residue
\(a\bmod 2^{48}\) it verifies on the original lift that
\[
 w=v(g'(a))<48,\qquad v(g(a))\ge48+w.
\]
These inequalities persist for \(G_s\) and give a simple root in
that residue class by Hensel's lemma. Dividing by the product of the
monic linear factors gives the remaining monic polynomial \(q\)
modulo \(2^{48}\). Its irreducibility accounts for the entire degree,
independently of the search strategy.

* For U2 and U4, \(q\) reduces to \(\Phi_3=X^2+X+1\) and \(\Phi_5\),
  respectively, giving an unramified extension.
* For R4 the answer modulo four in both cases is
  \(X^4+2X^3+X^2+2X+1\). Modulo two it is \(\Phi_3^2\), while
  \(q\bmod\Phi_3=2X+2\bmod4\). For any root \(\alpha\), its residue
  generates \(\mathbb F_4\) over \(\mathbb F_2\). In
  \(q=\Phi_3^2+2A\) we have \(A(\alpha)\) a unit by the remainder
  test. Thus \(v(\Phi_3(\alpha))=1/2\). The residue degree and
  ramification index are both at least two, forcing degree four and
  equality in both bounds. This is a simple irreducible factor in
  characteristic zero even though the residual quadratic repeats.

## The first merged blocks

**Proposition QF2 (First weights and local factors).**
The table gives the least weight for each multiplicity from two through
ten. The two additional rows use \(e=0\) instead of \(e=1\) for the
quartic examples. Indices start at one.
The column \(L\) counts simple linear factors. In each row there is
exactly one further irreducible factor, of the type shown.

| Multiplicity | Weight | Indices | Slope | \(N\) | \(y\) | \(L\) | Further factor |
|---:|---:|:---:|---:|---:|---:|---:|:---|
| 2 | 30 | 1–2 | 6 | 2 | 0 | 0 | U2 |
| 3 | 154 | 2–4 | 12 | 12 | −8 | 1 | U2 |
| 4 | 1062 | 3–6 | 18 | 31 | −23 | 2 | U2 |
| 5 | 4146 | 4–8 | 24 | 34 | −47 | 3 | U2 |
| 6 | 4158 | 5–10 | 30 | 37 | −80 | 2 | U4 |
| 6 | 4164 (additional) | 6–11 | 33 | 36 | −110 | 2 | U4 |
| 7 | 131146 | 6–12 | 36 | 41 | −119 | 5 | U2 |
| 8 | 524374 | 7–14 | 42 | 45 | −166 | 6 | U2 |
| 9 | 2097250 | 8–16 | 48 | 49 | −222 | 7 | U2 |
| 10 | 2097262 | 9–18 | 54 | 53 | −287 | 6 | R4 |
| 10 | 2097268 (additional) | 10–19 | 57 | 51 | −341 | 6 | R4 |

*Proof.* The calculations just described certify occurrence and
factorization. For minimality use [BC1 (7), (14) and (14a)](BUZZARD_CALEGARI.md).
A block of span \(r\ge1\) has left endpoint \(a>d_t\) and
\(t=2a+r\), so \(a\ge r+1-e\) and \(t\ge3r+2-2e\).
Also \(K>t\), and writing \(p=v(K-t)\) gives
\[
 p\ge E_a(t)\ge C(r):=r+v((3r)!)-v(r!)-v((r-1)!).
\]
The last inequality uses \(3r\) consecutive integers. For \(r=1,\ldots,9\)
these bounds are \(2,5,8,10,10,15,17,19,18\).

At span nine we also have \(2p\ge E_a(t)+E_{a+1}(t)\). At the
formation depth this follows from the first two indices' initial-sum
condition and (14), and \(p\) is at least that depth. If \(E_a=18\),
the 27 integers of \(Q_a\) begin at \(1\) or \(5\bmod32\).
Indeed the valuation of their product is \(v(27!)\) precisely
when adding 27 to the preceding integer has no binary carries, by
the factorial digit formula. Removing three integers from each end
gives \(E_{a+1}=20\) in both cases. Thus \(p\ge19\) in all cases.
The checker also tests these inequalities on all 32 starting residues,
capping the valuations at five.

With these lower bounds \(p_r\), the smallest possible weight is at
least \(4(3r+2^{p_r})+2\), using \(e=1\). The table attains every
bound. Larger spans beyond nine require \(p\ge2r\). Thus the first
weights also work for the corresponding “at least” thresholds.
This minimality is for multiplicity, without excluding every smaller
weight as a counterexample to Question 4.3. \(\square\)

## An iterated merger

**Theorem QF3 (Unbounded unramified degrees).**
Put
\[
 r_1=1,\qquad r_{n+1}=r_n+2^{2r_n}.
\]
For \(r=r_n\), either \(e=0,1\), and every positive odd \(u\), take
\[
 t=3r+2-2e,\qquad K=t+2^{2r}u,\qquad k=4K+2e .
 \tag{5}
\]
There is a normalized level-one form of weight \(k\) with
\(v(a_2)=6r+3-3e\) whose full local coefficient field is unramified
of degree \(2^n\). In fact \(a_2\) is a simple eigenvalue.
The entire slope has multiplicity \(r+1\).

For \(e=1,u=1\) the first three weights are \(30,4158,2^{2060}+12350\).
The degree-eight assertion in the third case will follow from the
induction, without a characteristic polynomial computation at that weight.

### Block facts used from BC1

Use the notation of [BC1](BUZZARD_CALEGARI.md). The parameter of its
matrix \(C=LDR\) is \(Z\), and \(w_s\) is the Gauss valuation at
depth \(s\) about an indicated integer center. The hull groups the
pivots of valuations \(\lambda_i=w_s(D_i)\) into blocks of strictly
increasing means. For an integer \(t\ge1\) put \(d_t=\lfloor(t-e)/3\rfloor\). For
\(i<t/2\) write \(R=t-2i\), \(Q_i(t)=[3i+e-t,2t-3i+e)\cap\mathbb Z\)
and \(E_i(t)=R+\sum_{j\in Q_i(t)}v(j)-v(R!)-v((R-1)!)\), as in
BC1 (7). For a consecutive interval \(A\), write
\[
 B_A=L_{AA}D_A R_{AA},\qquad H_A=B_A/D_{\min A}.
\]
Thus \(B_A\) includes elimination of all earlier indices. Write \(J_m\)
for reversal of size \(m\).

We use three properties with their proof locations.

1. In BC1 (11)–(14b), blocks only merge as \(s\) increases. A
   nonsingleton \([a,b]\), \(t=a+b\), has
   \(2(b-a)\le E_a(t)\le\min(s,v(K-t))\). Its first pivot exceeds
   its mean by \(\min(s,v(K-t))-E_a(t)\), allowing equality.
   Here \(K\) denotes the Gauss center. A merger at a step ending at
   integer depth \(p\) has endpoint sum congruent to \(K\bmod 2^p\).
   In the interval at a close \(t\), the hull is reflected and each
   left pivot differs from the common midpoint by \(s-E_i(t)\).
2. BC1 (12) gives \(w_s(B_A)\ge\mu_A\) for each block of mean
   \(\mu_A\). On a union of consecutive hull blocks the matrix \(B\)
   factors as their block diagonal between unit block triangular
   matrices whose off-diagonal blocks have strictly positive valuation.
   Indeed these entries are the \(P^N\) of (12) restricted to the union.
3. By BC1 (9)–(10), for \(A=[a,t-a]\), \(d_t<a<t/2\),
   \(B_A\) is regular at \(t\) with value a signed
   \(2^{2t-1+e}J_{|A|}\). The pivot \(D_a\) has a simple zero there
   and \(v(D_a'(t))=2t-1+e-E_a(t)\).
   Hence \(H_A\) has a simple pole, with residue a scalar of valuation
   \(E_a(t)\) times \(J_{|A|}\). Its only possible poles at integral
   arguments are in \([2a,2(t-a)]\), by the triangular factors
   (5) of BC1 and the **denominator** lists of its consecutive pivot
   ratios (13). These formulas have only linear denominator factors,
   with all nonintegral poles outside the integral disc.

### Geometry with translated indices

Take \(r=r_n,\ p=2r\). Allow an arbitrary nonnegative multiple \(h\)
of \(2^p\) and set
\[
 a=r+1-e+h,\quad b=a+r,\quad t=a+b,\quad A=[a,b].
\]
The translation is needed because the smaller block sits far from
the start of the next one. We claim that at depth \(p\) about \(t\)
the interval \(A\) is one hull block. Immediately before depth \(p\)
its leftmost block is
\[
 I=[a,a+r_{n-1}]\quad(n>1),\qquad I=\{a\}\quad(n=1),
 \tag{6}
\]
and its mean equals \(\lambda_a\).

Indeed \(Q_a(t)=[h+1,h+3r]\cap\mathbb Z\) and \(3r<2^p\), so
\(A\) lies in the interval at \(t\) for the step ending at \(p\),
and \(a>d_t\). In particular
\[
 E_a(t)=C(r)=2r.
 \tag{7}
\]
For the last identity, \(C(1)=2\). If \(r=b_0+D\) with
\(b_0=r_{n-1}, D=2^{2b_0}\), then \(3b_0<D\).
Using \(v(j!)=j-\sigma(j)\) for binary digit sum \(\sigma\),
the factorial valuations at \(b_0,b_0-1,3b_0\) increase respectively
by \(D-1,D-1,3D-2\) on passing to \(r,r-1,3r\).
Thus \(C(r)=C(b_0)+2D\).

At \(n=1\) the two singleton pivots meet at depth two by reflection,
and no larger block is possible there. For the inductive step, write
\(p_0=2b_0\). The sum of the endpoints of \(I\) is
\(t_0=t-D\), with translation \(h+D\) at the preceding scale.
The two Gauss discs centered at \(t_0,t\) agree through depth \(p_0\).
Thus \(I\) is a block at \(p_0\) by induction.

No merger can absorb \(I\) at a depth \(p_0<s<p\).
At its formation the new endpoint sum \(t'\) would satisfy
\(t'\equiv t\bmod 2^{p_0+1}\), hence
\(|t'-t_0|\ge D\). Enlarging an interval to contain it while
changing the endpoint sum by this amount requires span at least
\(b_0+D=r\). This contradicts the span bound at \(s<p\).
Moreover \(v(t-t_0)=p_0=E_a(t_0)\), so (14a) of BC1 gives
\(\lambda_a=\mu_I\) until the merger.

In the last step, \(I\) and its reflection are therefore the end
blocks of \(A\) just before depth \(p\). This follows from the
symmetry on the interval at \(t\), which contains \(A\).
Their means differ from the midpoint by \(s-p\) and \(p-s\) by
(7) and BC1 (14). All intervening means are trapped between these
two. At \(p\) all meet, and the span bound excludes a larger block.
Equivalently, take the limit of the initial-sum inequalities and join
collinear pieces. This proves the claim for every translation.

### Which entries survive the merger?

For any integer \(z\) with \(v(z-t)=p\), the reduction of \(H_A(z)\)
is independent of the translation and of the odd part of \(z-t\).
More precisely, define \(M_0=(1)\), and let \(M_n\) have size \(r_n+1\).
Then
\[
 \overline{H_A(z)}=M_n=J_{r_n+1}+
    \begin{pmatrix}M_{n-1}&0\\0&0\end{pmatrix},
 \tag{8}
\]
where the displayed corner occupies \(I\times I\).

To prove this choose \(s<p\) sufficiently close to \(p\) in the last
step, with center \(t\). The factorization in property 2 and
\(\mu_I=\lambda_a\) imply \(w_s(H_A)\ge0\), with **strict**
inequality in every entry outside \(I\times I\). In fact each
other diagonal block has strictly greater mean, and a contribution
from \(I\) outside that corner uses a strictly positive off-diagonal
entry. This is the point where the interactions with the smaller
blocks must be controlled.

Write \(H_A=\gamma J_{r+1}/(Z-t)+R\) using property 3, so
\(v(\gamma)=p\). All other possible integral poles differ from \(t\)
by a nonzero integer of absolute value at most \(r<2^p\).
Consequently \(R\) has no pole on the open disc of depth \(s>p-1\).
The polar term has Gauss valuation \(p-s>0\). The strict estimate
outside the corner thus holds for \(R\) and persists on evaluation
at \(z\), by the Gauss estimate of BC1 preceding (11). The polar
term there reduces to \(J_{r+1}\).
Inside the corner \(H_A\) agrees identically with \(H_I\) by
triangularity. The reversal does not meet this corner because
\(2|I|\le r+1\). For \(n>1\) we have \(v(z-t_0)=p_0\), so induction
gives \(M_{n-1}\) there. For the initial singleton \(H_I=1\).
This proves (8).

### Passage to eigenvalues

Now take \(h=0\) and \(K\) as in (5). We have \(b\le d\), since
\(3b+e-t=3r+1\le2^p\). Center \(K\) gives the same block through depth
\(p\). It cannot later be absorbed. In fact a later merger would
have center \(t'\equiv K\bmod 2^{p+1}\), so \(|t'-t|\ge2^p\).
But its left endpoint \(a'\le a\) must satisfy \(3a'+e>t'\)
and its right endpoint is at least \(b\), giving
\(b<t'\le3a+e-1=t\). This is impossible since \(t-b=a<2^p\).

By the first-pivot identity the final mean is \(v(D_a(K))\).
The only argument in the valuation lists of BC1 (11) for \(a\)
congruent to \(t\bmod2^p\) is \(t\) itself, occurring once in the
numerator. Indeed that list ends at \(3a+e-1=t\) and both lists
lie within distance \(2^p-1\) of \(t\). Thus by BC1 (10) the mean is
\[
 v(D_a'(t))+p=2t-1+e=6r+3-3e=:s_* .
\]
The reduction of \(2^{-s_*}B_A(K)\) is (8) since \(2^{-s_*}D_a(K)\)
is a unit.

For clarity, the last conjugation in [BC1](BUZZARD_CALEGARI.md#returning-to-the-classical-space)
gives the block diagonal multiplied on the left by a matrix congruent
to the identity modulo two. In (1) at \(s_*\), the principal minors
of lowest possible valuation must take every earlier column, no later
one and an arbitrary subset of \(A\). After extracting column powers
of two, the earlier blocks contribute determinant one modulo two.
The remaining sums of principal minors are exactly the characteristic
coefficients of \(M_n\). Hence
\[
 \overline F_{s_*}=X^{d-b}P_n(X),\qquad P_n(X)=\det(X-M_n).
 \tag{9}
\]
Only this reduction uses the block diagonal alone.

### Doubling a simple factor

Set \(P_0=X+1\) and let \(m\) be the size of \(M_{n-1}\).
The middle reversal in (8) has characteristic polynomial
\((X+1)^{r_n+1-2m}\) in characteristic two. Reverse the order of
the last \(m\) coordinates. On the two outer parts the matrix is
\(\left(\begin{smallmatrix}M_{n-1}&I_m\\I_m&0\end{smallmatrix}\right)\)
with identity off-diagonal blocks. Taking the Schur complement over
\(\mathbb F_2(X)\) gives
\[
 P_n=(X+1)^{r_n+1-2m} \mathcal Q(P_{n-1}),\qquad
 \mathcal Q(f)=X^{\deg f}f(X+X^{-1}).
 \tag{10}
\]
In particular \(P_1=\Phi_3\) and \(P_2=(X+1)^2\Phi_5\).
For \(n=3\) this gives the concrete prediction
\[
 P_3=(X+1)^{1018}\Phi_3^2
 (X^8+X^7+X^6+X^4+X^2+X+1).
\]

For the classical irreducibility criterion see
[Meyn–Götz, *Self-reciprocal Polynomials Over Finite Fields*, Theorem 5, pp. 5–6](https://www.mat.univie.ac.at/~slc/s/s21meyn.pdf#page=5),
attributed there to Varshamov and Garakov. Here is the full argument
needed for iteration. If \(\beta\ne0\) has degree \(m\) and
\(\operatorname{Tr}_{\mathbb F_{2^m}/\mathbb F_2}(\beta^{-1})=1\),
then \(x^2+\beta x+1=0\) is irreducible over \(\mathbb F_{2^m}\).
After dividing by \(\beta^2\), the left side of the resulting
Artin–Schreier equation has trace zero, its right side trace one.
Either root \(\alpha\) then has degree \(2m\) since
\(\beta=\alpha+\alpha^{-1}\). The relative traces of both
\(\alpha,\alpha^{-1}\) equal \(\beta\). Starting at \(\beta=1\),
both absolute traces thus stay one at every step.

Consequently \(\mathcal Q^n(X+1)\) is irreducible of degree \(2^n\).
It occurs exactly once in (10). Indeed \(\mathcal Q\) is multiplicative,
coprime monic polynomials have coprime transforms by evaluation at
\(x+x^{-1}\) for nonzero \(x\), and the new irreducible factor has
degree at least two. The simple residue roots in (9) now lift exactly
as in (3). The simple-eigenvalue argument identifies the entire
coefficient field. This proves QF3. \(\square\)

## Replay and scope

From the repository root, using CPython 3.12.3 and python-flint 0.9.0,
run the following two deterministic checks.

~~~sh
.venv/bin/python -B research/arithmetic/audit_buzzard_quartic.py
.venv/bin/python -B research/arithmetic/check_buzzard_fields.py
~~~

Both passed internally. The first checks all \(346^2\) entries and
rejects a damaged last row. The second prints every linear root and
remaining factor modulo \(2^{48}\) for the eleven rows. It rejects
\(\Phi_3^2\) as a ramified quartic. At 4158 and 2097268 it repeats the
isolation with \(P=112\), agreeing through 96 bits. For these two
weights the trace from the principal submatrix on the listed indices,
after slope scaling, differs from the actual slope trace by valuation
3 and 1, respectively.

For both \(e\) at \(r_3=1029,u=1\) the second check also evaluates
the 1030 pivot increments on \(A\) from BC1 (1) by factorial digit
sums and verifies the nonnegative prefix sums relative to the predicted
mean and all equality positions. It computes the translated leading
six-by-six \(H_I(K)\) by rational triangular products using consecutive
ratios from BC1 (4). In both orientations its reduction is \(J_6\)
plus \(M_1\) in the first two positions. These controls do not
compute the full third characteristic factor. The unrestricted
conclusion rests on the written block argument.

For Question 4.4 alone, the [three-page proof](formal/buzzard/question-4-4.pdf)
uses the case \(e=u=1\) and only a degree lower bound. The
[Lean proof](formal/buzzard/README.md) checks that bound over
\(\mathbb Q_2\) from the residual block identity (8)–(9) after permuting
coordinates. The Hecke reduction, the passage to eigenforms and the exact
unramified degree in QF3 remain written proofs. No independent replay,
external review or priority claim is recorded.
