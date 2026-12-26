# Four circular monomials in three Gaussian variables

**Theorem FT.** In a circular frame \(W,Z,T\), every pure polynomial
with at most four monomials is safe, in every degree. More precisely,
in degree at least five the only pure examples are strict one-sided
supports and, up to reflection and nonzero scaling,
\[
                 Z+bW^pT-\tfrac12 b^2 W^{2p+1},
                       \qquad b\ne0,\quad p\ge2.              \tag{1}
\]
The support restriction concerns the displayed frame. The statement
is over \(\mathbb C\), or any characteristic-zero field with the
same contraction rule. For descent one can embed the field generated
by the coefficients into \(\mathbb C\) and test safety on individual
monomial markers.

Here \(E[W^iZ^jT^k]=[i=j]i!E[T^k]\) with \(T\) standard Gaussian.
Purity means \(E[P^m]=0\) for all \(m>0\). Safety means eventual
vanishing of \(E[QP^m]\) for each fixed polynomial \(Q\).
[The bounded sparse theorem](THREE_REAL_GMC_MINIMAL_FAILURES.md#2-bounded-sparse-exclusion)
settles degree at most four. The [invariant-core criterion](../../moments/vanishing/GAUSSIAN_INVARIANT_CORE_SCALAR_CLASSIFICATION.md)
settles all supports with at most one strict charge sign. Purity
forces the neutral part to vanish. We can thus assume both signs
and degree at least five.

The proof bounds the squared complex volume where the phase and the
Gaussian quadratic form are both bounded. The only possible obstruction
above height two for four distinct charges is a triple root. That
root fixes coefficient ratios, while the first two relevant Wick
equations force incompatible ratios. A repeated charge can instead
hide a factor of the quadratic form, which requires separate treatment.

## Angular estimates

Put \(h=2WZ+T^2\), \(x=W\), \(t=T\). This \(h\) is twice the \(H\)
of [Theorem JV](GAUSSIAN_JOINT_VOLUME_OBSTRUCTION.md).
Off \(x=0\) the volume density in (1) of JV is a constant times
\(d^2x\,d^2t\,d^2h/|x|^2\). Write \(q=i-j,\ e=i+j+k\).
The literal phase is a Laurent polynomial in \(x\), with terms
\[
           c\,2^{-j} x^q (h-t^2)^j t^k .
\]
There are \(d\) distinct charges. With only two charges \(q,-r\),
write \(P=A+B\) in its charge parts. For \(g=\gcd(q,r)\)
the moments of orders \((q+r)m/g\) are nonzero binomial multiples
of \(E[(A^{r/g}B^{q/g})^m]\). The invariant polynomial in parentheses
is nonzero, contradicting purity by IC. So \(d=3,4\).

For each charge let \(e_q\) be the largest total degree there.
If two terms at the same charge and degree cancel at leading
order after \(Z=(h-t^2)/(2x)\), reduce \(e_q\) by two. Indeed
their sum before substitution is
\[
     C W^i Z^j T^k \left((WZ)^l-(-T^2/2)^l\right),\quad l>0,
                                                               \tag{2}
\]
whose new leading coefficient is a nonzero constant times \(h\).
This loss must be counted even for a repeated neutral charge.
In this section use the reduced degrees. Always \(e_q\ge |q|\).
Define the height
\[
 n=\min_{\lambda\in\mathbb R}\max_q(e_q-\lambda q).
\]
Equivalently this is the maximum of the neutral degree if present
and \((r e_q+q e_{-r})/(q+r)\) for \(q,r>0\) in the support,
by intersecting the linear inequalities in \(\lambda\).

**Lemma FA.** If the phase is pure and \(n>2\), there must be
four distinct charges, all \(e_q=n+\lambda q\), with \(2<n\le3\).
The Laurent polynomial
\[
                       Q(z)=\sum c_q(-1/2)^{j_q}z^q
\]
must have a nonzero triple root \(z_0\). If \(n>7/3\), the four
values \(j_q\) are a polynomial of degree at most two in \(q\).

**Proof.** Fix a bound \(M\ge1\) on \(|h|\) and \(|P|\).
For fixed \(t,h\) write the angular coefficients as \(A_q\).
On \(R\le |x|\le2R\), normalize by \(B=\max|A_q|R^q\).
If all limit polynomials after normalization have nonzero roots
of multiplicity at most \(k_*\) on the closed unit annulus
\(1\le |x/R|\le2\), the logarithmic area of the bounded phase
there is \(O_M(\min(1,B^{-2/k_*}))\) uniformly in that family.
Indeed near a limit root, factor out the roots in a small disk.
Rouché's theorem fixes their count for nearby coefficients. The
remaining unit is uniformly bounded below by the boundary minimum
principle applied to its reciprocal. The sublevel set is covered
by disks of radius \(O_M(B^{-1/k_*})\) around those roots.
Use compactness away from the disks and a finite cover of coefficient
limits. With \(l\) nonzero terms the multiplicity is at most \(l-1\)
by the Vandermonde matrix of the first \(l\) Euler derivatives.

On bounded \(t,h\) the sum over dyadic annuli is locally integrable.
Indeed \(B\) grows geometrically at both ends using just the extreme
coefficients. The count before that bound exceeds one costs
\(O(1+\sum_{\rm extremes}\log^-(|A_q|))\), where \(\log^- u=\max(0,-\log u)\). The tails are geometric. These logs
are locally integrable for nonzero polynomials, as follows also by
factoring in one variable and integrating the logarithms of linear
factors, with the leading coefficient treated in the other variable.
We may ignore the null sets where a coefficient vanishes.

For \(L=|t|\) large, each \(|A_q|\) is comparable to \(L^{e_q-q}\)
uniformly for \(|h|\le M\), with the additional factor \(|h|\)
in (2). The latter estimate follows by factoring out \(h\)
exactly. Thus \(B\gg_M L^n\eta\) for every \(R\), with
\(\eta=\min(1,|h|)\) in the cancellation case and one otherwise.
Here we used \(R/L=L^{-\lambda'}\) for some real \(\lambda'\).
There are at most \(O_M(1+\log L+|\log\eta|)\) dyadic annuli
before the two extreme estimates separately exceed a fixed multiple
of \(L^n\) on their respective tails. Beyond them sum geometrically.

For three charges take \(k_*=2\). Even the factor
\((1+|\log\eta|)/\eta\) is integrable in complex \(h\). For four
charges take \(k_*=3\) if \(n>3\). Otherwise \(k_*=2\) works unless
the asserted line and triple root occur. In fact a limit with
all four coefficients nonzero forces the differences of
\(e_q\log L+q\log(R/L)\) to stay bounded. Thus all points lie
on one line, and \(R/L^{1-\lambda}\) stays bounded above and
below. Substitution \(x=t^{1-\lambda}z\) then gives \(Q\) in
the limit up to a nonzero scalar and dilation, using any consistent
determination of the powers. In all cases with \(n>k_*\) the
angular estimate is integrable in \(t\), contradicting JV.

Finally in the line case the exact scaled phase is
\[
 t^{-n} P=\sum c_q(-1/2)^{j_q} z^q(1-h/t^2)^{j_q}.
\]
Near a triple root, the coefficient of \(-h/t^2\) is nonzero
at the root unless \(\sum j_q c_q(-1/2)^{j_q}z_0^q=0\).
The three vanishing Euler derivatives show that this last equality
is equivalent to quadratic interpolation of the \(j_q\), by the
rank-three Vandermonde matrix. If interpolation fails, it fails at
every triple root. There the sublevel condition forces
\(|z-z_0|=O_M(L^{-2/3})\). For fixed such \(z\) the map in \(h\)
has linear coefficient of size \(\gg L^{-2}\) and remainder with
derivative \(O_M(L^{-4})\). Hence allowable \(h\) have diameter
\(O_M(L^{2-n})\). The joint area is \(O_M(L^{8/3-2n})\), integrable
in \(t\) for \(n>7/3\). The rest uses the preceding double-root
estimate, proving FA.

## Height at most two

**Lemma FL.** When \(n\le2\) a pure mixed-sign phase in the stated
range must be (1), up to reflection and scaling.

There is a term of degree at least five, so even after a possible
loss of two there is a charge of degree at least three. Reflect so
it is \(q>0\). For any opposite charge \(-r\),
\(r(e_q-2)\le q(2-e_{-r})\). Hence the only negative charge is
\(-1\), of reduced degree one. All other degrees satisfy
\(e_q\le q+2\).

Without cancellation (2) this gives
\[
             P=Z h_0(W)+v(W)T^2+b(W)T+k(W),\quad h_0(0)\ne0.
\]
Use the [affine isotropic chart](../../moments/vanishing/GAUSSIAN_AFFINE_ISOTROPIC_CHART.md).
Its rational-period branch already requires two \(Z\)-terms and three
\(T^2\)-terms. The shear branch has \(h_0\) constant and
\(k=-Wb^2/(2h_0)\), with \(v=0\). If \(b\) has at least two
monomials its square has at least three, by the two extremes
and the term next to the lowest. Thus we get exactly (1).
The chart proves safety including a fixed-marker degree bound.

In (2) there are three distinct charges. Set \(S=WZ\).
At \(-1\) the term is \(Zh^p\) up to a scalar with \(p=0,1\).
At nonnegative charge \(q\) the factor after \(W^q\) is one of
\(1,T,S,T^2\) for a singleton. For the double group it is one of
\[
                   h,\ Th,\ Sh,\ T^2h,\ S^2-T^4/4.
\]
Indeed the unreduced degree is at most \(q+4\), so \(l\le2\).
Exactly one of the three groups is double.

Write the two nonnegative charges as \(a-1,b-1\), \(1\le a<b\).
Balanced words use lengths \(a,b\), one block for each occurrence
of a nonnegative charge with its required negative terms. At
length \(a\) the unique contribution is nonzero unless the first
factor is odd in \(T\). Even \(S^2-T^4/4\) gives the nonzero
factor \(a(a+1)-3/4\) after removing \((a-1)!\).
Two first blocks have nonzero expectation. Hence \(b=2a\) and
the second factor is even, since otherwise length \(2a\) has
no cancelling contribution.

Normalize the negative coefficient to one. The other coefficients
enter only by the ratio of the second to the square of the first,
denoted by \(\rho\). Write the first factor as \(Th^u\) and the
second as \(S^j T^{2k}h^v\), or as \(S^2-T^4/4\).
The ordinary cases have \(p+u+v=1,\ j+k\le1\). In the difference
case put \(p=u=v=0,\ j=2,\ k=0\).

Here are the exact polynomials used in the
[finite arithmetic](verify_gaussian_four_terms.py). Put
\(L=2,4\), \(z_*=L(a-1)\) and let \(b'\) count second blocks
in a word of length \(La\). There are \(x=L-2b'\) first blocks
and \(z=z_*+b'\) negative terms. Write \(\ell=j+k\),
\(B=2z_*+L+3\), \([w]_d=\prod_{i=0}^{d-1}(w+2i)\).
Since \(h\) is the sum of three Gaussian squares,
\[
 E[S^sT^m h^l]=s!(m-1)!![2s+m+3]_l
\]
for even \(m\), by radial integration. Divide the moment by
\((La)!\), the first coefficient to power \(L\) and
\([B]_{p z_*}\). Multiply by \([B]_{\ell L/2}\).
The coefficient of \(\rho^{b'}\) is
\[
 \frac{[B+2p z_*]_{\ell b'+p b'+u x+v b'}
           [B+2\ell b']_{\ell(L/2-b')}}{x!\,b'!}
 \sum_i {b'\choose i}(-1/4)^i
       \frac{(z+jb'-2i)!}{z!}\,(x+2kb'+4i-1)!! .
\]
Use just \(i=0\) except in the difference case, where \(0\le i\le b'\).
These formulas include \(a=1\) and \((-1)!!=1\).

Write the two equations as \(A+B_1\rho=0\) and
\(C+D\rho+E_1\rho^2=0\). Their necessary eliminant
\(CB_1^2-DAB_1+E_1A^2\) is a polynomial in \(a\) of degree
at most 28. Indeed the three variable-length products have lengths
at most \(3L/2,L,L\), respectively. For each of the ten cases
the checker takes forward differences at \(a=1\) through order 28.
The initial value is nonzero and every difference has its sign
or is zero. Newton expansion in \(\binom{a-1}{i}\) therefore
excludes every integer \(a\ge1\). This proves FL.

## Height above two

**Lemma FC.** The line and triple root in FA are incompatible with
purity in degree at least five.

Let the extreme charges be \(-r,s\), with \(s\ge r\) by reflection.
Then \(3\ge n\ge2rs/(r+s)\). If \(r\ge3\), equality forces
\(r=s=3\) and degrees three throughout. For \(r=1,2\), degree
at least five must occur at \(s\). Indeed if \(e_{-r}\ge5\)
then \(n\ge s(5+r)/(s+r)>3\), since four distinct charges
require \(s\ge2\). Hence \(e_{-r}<3\). For \(r=2\),
\(e_{-2}=2\) and \(0<\lambda=(n-2)/2\le1/2\).
In fact \(e_s\ge5\) implies \(4\le s\le6\), and
\(e_s\le3+s/2\) leaves only \((s,e_s)=(4,5),(5,5),(6,6)\).
The middle choice has slope \(3/7\) and no integral interior point.
The others have slope \(1/2\). Thus in every case the only negative
charge is \(-r\), its term is \(Z^r T^{e_{-r}-r}\), and all other
charges are nonnegative multiples of \(r\).

### The possible block lengths

For a nonnegative charge \(q\), one occurrence and \(q/r\) negative
terms form a block of length \(1+q/r\). The three lengths in
increasing order are \(a,b,d\). Every balanced word has even
\(T\)-degree exactly when its length times \(n\) is even, since
its total degree is that product. Each of \(na,nb,nd\) is integral.
A length with a unique representation by blocks and even total
degree violates purity.

Write \(N=na\). Thus \(N\) is odd, and \(2a\) must be a length
besides \(a+a\), so either \(b\) or \(d\) equals \(2a\).
If \(b<2a=d\), then \(nb\) is odd and \(a+b\) has even total
degree and unique representation, impossible. Hence \(b=2a\).
If \(d\) is not divisible by \(a\), either \(d\) or \(a+d\)
gives the same contradiction according as \(nd\) is even or odd.
We have
\[
              a,\quad 2a,\quad ca,\qquad c\ge3,\qquad 2a<N\le3a.
\]

Index the negative term and these three terms by \(0,1,2,c\).
Let \(j_i\) be their \(Z\)-exponents, \(j_0=r\). Define
\[
 u_i=r(ia-1)+j_i\quad (i=1,2,c),\qquad
 U=2u_1,\quad L=N-U,\quad t=u_2-U=r+j_2-2j_1 .
\]
Here \(t\) is an integer shift, no longer a coordinate.
The first block has \(T\)-degree \(L\), positive and odd.
We have \(U\ge2a-2,\ U+t\ge2a-1,\ L-t\ge0\).
At the triple root write \(w_i\) for the corresponding term of
\(Q(z_0)\), including its coefficient. Euler derivatives through
order two vanish. As the charges are affine in the index, the vector
is proportional to
\[
 \left(-\frac1{2c},\ \frac1{c-1},\
             -\frac1{2(c-2)},\ \frac1{c(c-1)(c-2)}\right).
\]
In particular
\[
     R=\frac{w_0w_2}{w_1^2}=\frac{(c-1)^2}{4c(c-2)}
                    \in(1/4,1/3].                              \tag{3}
\]

### The first ratio

For any balanced word the coefficient product is the product of
its \(w_i\)'s times \((-2)^J\), where \(J\) is the total
\(Z\)-exponent. The \(z_0\)-powers cancel. Divide moments by
the factorial of the length to use reciprocal count factorials.
At length \(2a\), replacing two first blocks by a second block
changes \(J\) from \(U\) to \(U+t\) and the negative count from
\(2a-2\) to \(2a-1\). Thus
\[
 1+\frac{2R}{2a-1}(-2)^t\frac{(U+t)!}{U!}
            \frac{(2L-2t-1)!!}{(2L-1)!!}=0.                  \tag{4}
\]
The sign forces \(t\) odd. If \(t=-k<0\), this gives
\[
 R=\frac{2a-1}{2}\prod_{i=1}^k\frac{U-i+1}{L+i-1/2}.
\]
Each factor exceeds one since \(U-k\ge2a-1\) and
\(L+k\le a+1\), contradicting (3). For \(t>0\) put
\[
 F=\prod_{i=1}^t\frac{U+i}{L-i+1/2},\qquad
                R=(2a-1)/(2F),\qquad F<4a .                 \tag{5}
\]
If \(t=1\), \(4R=(2a-1)(2L-1)/(U+1)\) is below one for
\(L=1\), and exceeds \(4/3\) for \(L\ge3\), since then
\(U+1\le3a-2\). Thus \(t\ge3\). Write
\(\sigma=\nu_2((U+t)!/U!)\). Comparing 2-adic orders in
(3) and (5) gives
\[
 c\ \text{even},\qquad \nu_2(c(c-2))=t+\sigma-1,\qquad
                   c\ge 2^{t+\sigma-2}.                       \tag{6}
\]
Indeed an odd \(c\) gives nonnegative order for \(R\), whereas
(5) gives \(-1-t-\sigma\). One of the two consecutive even
numbers has order one.

### Bounds for the next ratio

We claim that any surviving parameters satisfy
\[
                     U+1\ge3t^2,\qquad L\ge2t^2.              \tag{7}
\]
For \(t=3,\ 1\le a<64\), the [exact checker](verify_gaussian_four_terms.py)
loops over the 11440 triples with \(2a<N\le3a\) odd and
\(2a-2\le U\le N-3\) even. In no case does (5) yield
\(R>1/4\) with \(1+1/(4R-1)=(c-1)^2\) an integer square.

For \(t\ge5\) we have \(a\ge4t^2\), as follows.

* If \(n\le7/3\), then \(t\le L\le a/3+2\), so \(a\ge9\).
  Consequently
  \[
       4a>F\ge\left(\frac{2a-1}{a/3+3/2}\right)^t
                         \ge(15/4)^t>16t^2 .
  \]
* If \(n>7/3\), FA gives
  \(j_c=(1-c)r+c j_1+t c(c-1)/2\).
  Also \(2j_c\le cN-(e_{-r}+r)(ca-1)\le ca+2\).
  Hence \(a\ge t(c-1)-4\). By (6),
  \(\sigma\ge\lfloor t/2\rfloor\) and
  \(c\ge2^{t+\lfloor t/2\rfloor-2}\), more than sufficient
  for \(a\ge4t^2\) starting at \(t=5\).

Now \(U+1\ge2a-1\), and (5) gives
\(L\ge(2a-1)/(4a)^{1/t}\), increasing in \(a\).
At \(t=3,\ a=64\) these imply (7). For \(t\ge5\) evaluate
at \(a=4t^2\), using \((16t^2)^{1/t}<7/2\) by the value
at five and monotonicity.

### The second moment equation in block units

At length \(4a\), divide by the nonzero term from four first
blocks. The sum without the last block is
\[
  S_4=1-\frac{12R}{4a-3}V_1+
          \frac{12R^2}{(4a-3)(4a-2)}V_2
     =1-\frac{3(2a-1)}{2(4a-3)}(4y-z),                         \tag{8}
\]
where
\[
 V_j=\prod_{i=1}^{jt}\frac{2U+i}{2L-i+1/2},\qquad
                 y=V_1/F,\qquad z=V_2/F^2.
\]
Indeed \(j\) second blocks leave \(4-2j\) first blocks and
\(4a-4+j\) negative terms. This gives (8) by the same count
as (4), with \(t\) odd.

In the product for \(y\) each factor is
\((1-i/(2(U+i)))(1-(i-1/2)/(2L-i+1/2))\). By (7)
\[
 y\ge1-\frac{t(t+1)}{4(U+1)}-\frac{t^2}{2(2L-t+1/2)}
      \ge1-\frac19-\frac3{22}>\frac34 .
\]
Pairing successive factors in \(V_2\) gives
\[
 z=\prod_{i=1}^t
     \frac{1-1/(2(U+i))}{1-1/(16(L-i+1/2)^2)}
    \le\left(1-\frac{t}{16(L-t+1/2)^2}\right)^{-1}<\frac32 .
\]
Thus \(S_4<0\), since the prefactor of \(4y-z\) exceeds \(3/4\).

The last block can intervene only if \(c=4\), by (6).
In this case \(t=3,\ \sigma=1,\ 4\mid U\). Both nonconstant
terms of the first expression in (8) have 2-adic order one.
Indeed \(\nu_2(R)=-5\), \(\nu_2(V_1)=4\) and
\(\nu_2(V_2)=10\), using \(8\mid 2U\). Thus \(\nu_2(S_4)=0\).
Write \(D=u_4-2U\). The additional term equals
\[
 \frac{w_4w_0^3}{w_1^4}
 \frac{24}{(4a-3)(4a-2)(4a-1)}
 (-2)^D\frac{(2U+D)!}{(2U)!}
       \frac{(4L-2D-1)!!}{(4L-1)!!}.
\]
The first ratio is \(-27/4096\). Cancellation would require
\(D+\nu_2((2U+D)!/(2U)!)=10\). The left side increases
strictly with integral \(D\) and equals ten at \(D=6\).
But then the extra term is negative as well. This proves FC.

## Consequences and evidence

FA, FL and FC prove FT in the remaining mixed-sign range, including
supports smaller than four. Hence five terms are necessary in a
circular frame for failure in any degree, and sufficient by
[Long's example](https://arxiv.org/abs/2607.18186) as verified in the
[rank-one classification](THREE_REAL_GMC_MINIMAL_FAILURES.md#1-scope-and-the-first-classified-island).
This does not classify higher-degree five-term failures or denser
quartics.

The accompanying Python 3.12.3 calculation uses exact integers and
fractions. Run it with no arguments. It checks the finite parameter
range in FC and the ten forward difference certificates in FL.
The degree bounds, support reductions, filtered volume argument and
all other unbounded steps require the written proofs. Independent
mathematical review is pending, including the use of the exponential
connection at the boundary, the triple-root reduction and the
coefficient normalizations.
