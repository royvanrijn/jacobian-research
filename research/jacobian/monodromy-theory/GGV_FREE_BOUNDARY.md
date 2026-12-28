# Transport with a free boundary value in the cubic and quadratic chart

In the ruled family this calculation applies to \(P,Q\) of degrees
\(3,2\) in \(y\), hence to family parameter **one** in the [ruled chart](OREVKOV_TWENTY_ONE_RULINGS.md#the-branch-at-infinity). Here \(a\)
always means half the cubic coefficient in **minus** the Jacobian.
Use the [free boundary equations (R)](GGV_DIFFERENTIAL.md#free-boundary-values-and-the-triple-component)
with \(d=j+1\ge2\) and characteristic zero. In particular
\[
 -J=xy^4+2ay^3+ny^2+\ell y+k,\qquad
 b=u(0),\qquad \delta=b-a.
\]
The following restrictions apply to a solution with \(k\ne0\).

* [Descending from infinity](#descending-from-the-leading-coefficient)
  determines \(A\) for each \(u\) and leading root. For \(d\ge10\),
  the [largest index](#a-bound-from-the-largest-intermediate-index)
  \(m<d\) present in \(u\) satisfies
  [\(5m\ge2d+2\)](#excluding-the-two-extremal-indices) by comparing
  the Laurent tails of two polynomials with their boundary values.
  If \(a=n=0\) then \(m/d\ge3/7\). The second cancellation has a
  [limit at every derivative order](#why-more-derivatives-alone-do-not-continue-the-second-step)
  for general boundary values.
* At 3, for \(3\mid j\), a nonzero constant requires \(a\ne0\)
  and \(b\) close to **\(2a\)**. This also holds for \(j\equiv1\bmod3\)
  if \(n=0\).
* At 2, the odd coefficient identity and the outer transition test
  extend to arbitrary \(\delta\). With the two scaled boundary
  values small as in (51), [full degree through balance](#reaching-full-degree-with-two-small-boundary-values)
  is impossible. The congruence \(d\equiv80\bmod96\) survives the
  first reductions, but the next even equation rules out that path.

These results leave eventual vanishing open. The local residue
and arbitrarily many Taylor equations alone admit \(k\delta\ne0\)
in arbitrarily high degrees. Compare the [test (S)](GGV_DIFFERENTIAL.md#a-finite-scalar-test-at-all-four-offsets)
for fixed \(Q\). The [primary Abel equation and boundary comparison](GGV_DIFFERENTIAL.md#comparison-with-the-abel-equation)
explains the difference from Theorem 2 of Valqui, Guccione and Guccione.
Their §3.2 uses a square in the case \(a=n=\ell=k=0\).
Here the prescribed terms remain in the coefficient comparisons.

## One equation and its local limitations

Write \(D=x\,d/dx,\ v=u_2,\ w=u_3,\ r=A_2\), with subscripts for
coefficients. The equation, including the independent boundary value, is
\[
 \mathcal E=2A DA-3(A-u^2)(A-u^2+2au)
       +nx(A-3u^2)+3\ell x^2u-3kx^3=0.                         \tag{40}
\]
Here \(\deg A=2d,\ \deg u=d,\ u_1=0,\ A_0=b(b-2a),\ A_1=n\), and
\[
 \ell=4a\delta v+\tfrac23(a-2b)r,\qquad
 k=nr/3-2\delta\{b(2aw-A_3)-nv\}.                              \tag{41}
\]
These are exactly (3) after eliminating \(K\), with (R). The
necessary polynomial conditions follow directly from the split
differential. In the ruled chart, coprime leading faces suffice for
the pure endpoints by the order argument after (7) there. In detail,
a vanishing constant of either face would require the sum of the
two orders at zero to be five, forcing a common root. Thus no extra
nonvanishing at the endpoints is being assumed.

For a direct control take the [index-two pair](GGV_DIFFERENTIAL.md#the-boundary-conditions-in-a-ruled-chart).
It has
\[
 a=11,\quad b=3,\quad n=r=\ell=0,\quad
 u=3+x^3,\quad A=-57-2x^3+x^6/3,\quad k=1152.                    \tag{42}
\]
In particular \(nr/3\) misses the entire constant. The same jets
through degree three work for **any** \(u=3+x^3+O(x^4)\). Given
these jets, solve (40) successively for \(A_m,\ m\ge4\). Its multiplier
is
\[
 2b\{(b-2a)m+3a\}=6(33-19m)\ne0.
\]
This follows by varying \(A\) by \(x^m\) and retaining degree \(m\).
Thus the formal solution exists to all orders. For any \(d>3\) take
\(u=3+x^3+x^d\), retain \(A\) through \(2d-1\), and prescribe
\(A_{2d}=\alpha\) with \(3(\alpha-1)^2=4d\alpha^2\).
This gives actual polynomials satisfying (41), all rows below \(2d\)
and the top row \(4d\). The intervening rows are essential. This
construction makes no claim that they vanish.

At either prime work over an algebraic closure of the local field
with \(|p|=1/p\). A characteristic-zero existence problem with
algebraic equations and nonvanishings over the rationals admits
reduction to a number field by adjoining inverses and applying the
weak Nullstellensatz. The restrictions involving norms are placewise.
Use Gauss norms \(|f|_\rho=\max |f_i|\rho^i\), multiplicative by
reduction. Rescale at \(|s|=\rho\) by
\[
 u\mapsto u(sx)/q,\quad A\mapsto A(sx)/q^2,\quad
 (a,b,n,\ell,k)\mapsto(a/q,b/q,ns/q^2,\ell s^2/q^3,ks^3/q^4).
\]
We reuse letters after rescaling. All isolated crossings below are
in the value group by piecewise monomiality.

## Descending from the leading coefficient

**Theorem (a necessary intermediate coefficient).**
Let \(d\ge10\), \(h=\lfloor(d+1)/3\rfloor\). For any solution of
(40)–(41) in characteristic zero,
\[
           k\ne0 \quad\Longrightarrow\quad
           u_i\ne0\ \text{for some } h<i<d .
\]
This holds for both leading roots and arbitrary \(a,b,n\). The index \((d+1)/3\) suggested by the dyadic cubic is too low by
itself, even allowing **every** coefficient below it.

*Proof.* Make \(u\) monic. Write \(t=1/\alpha-1\), so
\(3t^2=4d\). The leading branch is fixed throughout the descent.
At offset \(q\) from degree \(4d\) the new coefficients enter as
\[
 2\alpha(4d-q+3t) A_{2d-q}
       +12(\alpha-1)u_{d-q}.                                    \tag{58}
\]
Indeed the derivative term is \(D(A^2)\). The rest of the row is
obtained by setting these two entries and all lower entries to zero,
keeping the parameters fixed. Ignore terms with negative subscripts.
Since \(2d>3|t|\), all \(2d\) pivots for \(A\) are nonzero.
Thus for arbitrary \(u\) this gives an exact compatibility test.
Reconstruct \(A\), compare its constant and linear coefficients,
impose (41) and test degrees \(4,\ldots,2d-1\) of (40). The lower
rows then hold by the jet calculation. The high rows alone still
leave the coefficients of \(u\) free.

Suppose \(u=X+L\), \(X=x^d\), \(\deg L\le h\). The test will use
three successive powers of \(L\). The essential step is that the
cubic contribution, after a diagonal change of coefficients, is
a product of a series and a weighted square of the same series.
This allows the single missing coefficient \(u_1\) to eliminate
a whole interval of coefficients.

### The linear and quadratic terms

Write \(A=\alpha X^2+XB+C\), \(\deg B,\deg C<d\), with
\(C_1=n,\ C_0=b(b-2a)\). In the following formulas sums are ordered.
For \(i>0\) and \(2\le l<d\) the descent gives
\[
 \begin{aligned}
 B_i&=\beta_i L_i,\qquad \beta_i=\frac{6t}{3d+i+3t},\\
 C_l&=\sum_{i+j=l,\ i,j>0}\gamma_{ij}L_iL_j
                   +\text{a scalar multiple of }L_l,\\
 \gamma_{ij}&=\frac{18-6\alpha-6(\beta_i+\beta_j)
                 -(2d+i+j-3)\beta_i\beta_j}
                  {2\alpha(2d+i+j+3t)} .                         \tag{59}
 \end{aligned}
\]
The scalar depends only on \(a,b,d,t\). Indeed the first line
comes from degree \(3d+i\), where two positive indices sum to at
most \(2h<d\). Degree \(3d\) determines \(B_0\) linearly in \(a,b\).
At degree \(2d+l\) the terms with two positive indices come from
\((D-3)(X^2 B^2)+6X^2(\alpha L^2+2BL)-18X^2L^2\).
A cubic term would need index sum \(d+l>3h\).
These comparisons can also be made successively in (58), assigning
weight \(d-i\) to \(L_i\), \(d\) to \(a\), \(2d-1\) to \(n\),
\(3d-2\) to \(\ell\) and \(4d-3\) to \(k\). Each reconstructed
coefficient has weight equal to its offset. Thus if \(m\ge2\) is
the largest positive index of \(L\), then \(\deg B\le m\),
\(\deg C\le 2m\).

### The cubic coefficient

For \(2m<s\le3m\) with \(s<d\), row \(d+s\) reads
\[
 0=\sum_{i+j+l=s,\ i,j,l>0} T(i,j,l)L_i L_j L_l,\qquad
 T(i,j,l)=2(d+s-3)\beta_i\gamma_{jl}+6\beta_i+12\gamma_{jl}-12 .
                                                                    \tag{60}
\]
Indeed \(4m<d+s<2d\), so only the terms with one \(X\) remain.
They come from \(2(D-3)(XBC)+6X(BL^2+2LC)-12XL^3\)
and terms of index at most \(2m\), including those with \(n\).
Put
\[
 \lambda_i=\frac{d-i}{3d+i+3t},\qquad
 M=3t^2+6t,\qquad C_* =6t^2+10t+4 .
\]
Substitution of (59) and collection over cyclic permutations gives
\[
 \frac13\sum_{\rm cyc} T(i,j,l)=
 -12\lambda_i\lambda_j\lambda_l
 \left(C_*\sum_{\rm cyc}\frac1{M+2j+2l}-1\right).                 \tag{61}
\]
For example, after dividing by the prefactor and multiplying by
the three denominators \(U,V,W\), the numerator is
\(C_*(UV+VW+WU)-UVW\). This factorization also shows that the
diagonal value in (60) cannot vanish. In either real embedding
\(M>0,\ 3C_*>M+4h\), since \(4h\le t^2+4/3\) and
\(|t|\ge\sqrt{40/3}\). These comparisons concern the rational
functions of \(t\) alone.

If \(3m<d\), use \(s=3m\). The only triple is \((m,m,m)\), a
contradiction. If \(L\) is constant, (59) gives \(A_2=A_3=0\)
and (41) gives \(k=0\). Thus only \(m=h,\ 3h=d\) or \(d+1\)
needs consideration.

### How the linear jet forces a gap

Use the reversed series
\[
 W(z)=\sum_{q=0}^{h-1}
       \frac{\lambda_{h-q}L_{h-q}}{\lambda_h L_h}z^q,\quad
 W(0)=1,\quad [z^{h-1}]W=0 .
\]
For \(0\le q<h\) set
\[
 c_q=\frac{3C_*}{M+4h-2q}-1,\qquad
 \mathcal L(z^q)=c_q z^q .
\]
Then \(0<c_0<c_1<\cdots<c_{h-1}\).
By symmetry in the ordered sum, (60)–(61) with \(s=3h-q\)
give
\[
                   [z^q]\,W\mathcal L(W^2)=0                    \tag{62}
\]
for \(2\le q<h\), also for \(q=1\) if \(3h=d\). Indeed the
denominator involving \(j,l\) depends only on
\((h-j)+(h-l)\). All operations here are modulo \(z^h\).

If \(W_1=0\), successive coefficients vanish since the pivot is
\(c_0+2c_q\). Otherwise replace \(z\) by a scalar multiple to make
\(W_1=-1\). This preserves (62), and the pivot shows that the
normalized coefficients belong to \(\mathbb Q(t)\) even for a
solution over a larger field. In a real embedding write \(S=W^2\).
We claim \(S_q,W_q<0\) for \(1\le q<h\). This starts with
\(S_1=-2\). At the next index \(q\ge2\), temporarily set \(S_q=0\)
and use
\[
 W\mathcal L(S)=c_0 S^{3/2}
       +S^{1/2}\sum_{j\ge1}(c_j-c_0)S_j z^j .
\]
The coefficient of degree \(q\) is strictly positive. In
\((1-Z)^{3/2}\), \(Z=1-S\), all coefficients of \(Z^i\) for
\(i\ge2\) are positive and \(Z_1=2\). In the second term the two
factors have nonpositive coefficients at the contributing positive
indices. Restoring \(S_q\) adds \((c_q+c_0/2)S_q\), so (62)
forces \(S_q<0\). The expansion of \((1-Z)^{1/2}\) gives
\(W_q<0\) as well. This contradicts \(W_{h-1}=0\).

Consequently \(L=b+L_hx^h\). If \(3h=d\), (59) gives
\(A_2=A_3=0\) since \(h\ge4\), and again \(k=0\).

### The resultant when \(3h=d+1\)

Put \(g=d-h=2h-1\), so \(3g=2d-1\). Up through offset \(4g\)
the rows of offsets \(g,2g,3g,4g\) see only \(L_h\) and \(n\)
besides the leading data. Indeed \(d\) and \(2d=3g+1\) are
not multiples of \(g\), \(3d>4g\), and \(3d-2>4g\).
In particular neither \(a\) nor \(b\) affects these rows.
Use \(z=L_h x^{-g}\), \(N_*=n/L_h^3\), and write
\[
 U=1+z,\quad B_*=\alpha+\beta_h z+\gamma_{hh} z^2+N_* z^3 .
\]
The last coefficient uses \(A_1=n\), and there is no fourth
coefficient since \(4g>2d\). After removing \(x^{4d}\) we must have
\[
 2B_*(2d B_*-gzB_*')-3(B_*-U^2)^2+
                         N_*z^3(B_*-3U^2)=0
                   \quad\bmod z^5 .                             \tag{63}
\]
Write \(P=6t^2+9t+2,\ Q=15t^2+18t+2\). Row three solves for
\[
 N_*=\frac{4(3t^2-2)^3(21t^2+36t+16)}{t P Q^3}.
\]
After substitution row four is \(3(3t^2-2)^3 R(t)/(t P^2 Q^4)\),
where
\[
 R(t)=3645t^7+17388t^6+35046t^5+40824t^4+
                   31464t^3+16128t^2+4704t+512 .
\]
All denominators are nonzero for the indicated \(|t|\). The
resultant \(\operatorname{Res}_t(3t^2-4d,R(t))\) is
\[
 -8957952(24300d^7-64276d^6+38991d^5+9414d^4
                    -8639d^3-2562d^2+1827d-64).
\]
The parenthesis is positive for \(d\ge10\), by grouping the
first two terms, the three starting at \(9414d^4\), and the last
two. This proves the theorem. \(\square\)

The resultant uses the forced gap in \(u\). For general support the
row of offset \(4g\) also contains products of other coefficients.
The same univariate polynomial cannot be read off that row without
eliminating them.

## A bound from the largest intermediate index

**Theorem (two fifths and a second step).**
Let \(d\ge10\) and \(k\ne0\) in (40)–(41), in characteristic zero.
For either leading root put \(m=\max\{i<d:u_i\ne0\}\). Then
\[
  \boxed{\quad 5m\ge2d,\qquad
    5m>2d\ \text{if }b=a,\qquad
    7m\ge3d\ \text{if }a=n=0.\quad}                              \tag{66}
\]
This first comparison also shows that \(5m=2d+1\) requires
\(n\ne0\). The [two extremal cases](#excluding-the-two-extremal-indices)
are excluded below by retaining the negative coefficients.

When the cubic term can be absorbed in \(A\), the first step
introduces two polynomials \(f,Y\). A differential combination
of them cancels the first power of \(1/V\), where \(V\) is monic of
degree \(d\). For \(5m\le2d+1\) the second power gives
**exactly** degree \(5m-2d\) regardless of the lower support.
A second combination cancels two powers when \(a=n=0\). The next
proposition identifies an obstruction to making this second
cancellation universal.

For comparison, (7) on p. 3 of the 12 December 2026 draft
[Reading the Jacobian equation from both ends](https://www.davidazofeifa.com/blog/the-jacobian-conjecture-for-n-2/abel-coefficients.pdf?v=897D073F9A25FF41113020DE)
requires both \(2d-2,2d-1\) in the semigroup of gaps in the strict
model, by the weights of the descending pivots. For example, take
\(d=18\) with positive intermediate indices two through seven.
The gaps \(11,12\) give \(34,35\), yet \(7/18<2/5\). No support
criterion or sufficiency assertion from that draft is used here.

### Two small polynomials

*Proof.* By the [first descent](#descending-from-the-leading-coefficient)
we can assume
\[
             (d+1)/3<m<d/2,\qquad p=3m-d\ge2 .
\]
Keep \(u\) monic and \(3t^2=4d\). Use fresh letters in this proof.
Put
\[
 \begin{gathered}
 H=3t(t+1),\quad c=3t(t+2)/2,\quad h=3(3t+2)(t+1)-c,\quad
 e=6(t+1)^2,\\
 M=(2nx-3a^2)/4,\qquad L=(a^3-anx+\ell x^2)/4,\\
 K=(3a^4-4a^2nx+2a\ell x^2+n^2x^2-4kx^3)/16 .
 \end{gathered}
\]
Choose \(V,W,R\) by
\[
  u=V+W+a/2,\qquad (D-d)V=H W,\qquad
                   (1+t)A=V^2+R+M .
\]
Solving gives \(V_i=H[x^i](u-a/2)/(H-d+i)\) with \(H-d=3d+3t>0\).
Thus \(V-x^d\) has degree at most \(m\), \(V_1=W_1=0\),
and \(\deg W=m\). We have \(\deg R\le2m\). Indeed, through
offset \(d\) only the linear terms in (58) can occur, since
\(2(d-m)>d\). At offset \(d\) replace \(u_0\) by \(b-a/2\)
to include the term in \(a\). These rows give exactly the coefficients
of \(V^2/(1+t)\). For \(d<q<2(d-m)\) there is no contribution
by the weights after (59), since \(2(d-m)<2d-1\).

Define polynomials \(f,Y\) and auxiliary expressions \(P,Q\) by
\[
\begin{aligned}
 DR+cR&=(h+c)W^2+\big((h+c)/3-c-D\big)M+e f,\\
 P&=W^3-WR-L,\qquad Y=Vf-P,\\
 Q&=R^2/4-3RW^2/2+W^4/4-MW^2-LW-K .
\end{aligned}
\]
Substitution in (40) gives \(\mathcal E/12=VY-Q+(R+M)f\). Hence
\[
              Vf=P+Y,\qquad VY=Q-(R+M)f .                       \tag{67}
\]
Initially \(\deg f\le2m\), so the second equation gives
\(\deg Y\le4m-d\), and the first gives \(\deg f\le p\).
In particular the coefficient of degree \(2m\) in \(R\) is
\((h+c)W_m^2/(c+2m)\). Here \(c>0\) at both roots.

### Cancellation at infinity

Use the formal variable \(z=1/V\) at infinity. Solving (67) gives
\[
 f=\frac{zP+z^2Q}{1+z^2(R+M)},\qquad Y=zQ-z(R+M)f,\qquad
                      Dz=-dz-HWz^2 .                             \tag{68}
\]
These expansions are valid since \(2m<2d\). The derivation uses the
displayed equation for \(DR\), with \(f\) expanded by (68).

Assign weights \(1,2,2,3,4,-1\) to \(W,R,M,L,K,z\) respectively,
preserved by \(D\). Then \(f,Y\) have weights \(2,3\).
For a polynomial expression of weight \(j\) in these jets the
coefficient of \(z^r\) has degree at most \((j+r)m\) in \(x\).
A factor from \(M,L,K\), including derivatives, saves at least
\(2m-1,3m-2,4m-3\) respectively. After multiplication by \(z^r\)
the bound decreases by \(rd\), so higher powers eventually have
arbitrarily negative degree. All degree estimates refer to the
Laurent expansion after substitution. A nonzero polynomial cannot
have negative degree there.

For a polynomial \(T(i,j)\) write \(T(D_1,D_2+d)(W,f)\) for
the bilinear operation replacing \(i^r j^s\) by
\((D^rW)(D+d)^s f\). Set
\[
\begin{aligned}
 T(i,j)&=(i+j-2h)(4i-j-h/2)+4(h+c)(i-j-c),\\
 G&=(D+d-2h)(D+d+2c)Y-T(D_1,D_2+d)(W,f).
\end{aligned}                                                     \tag{69}
\]
This is a polynomial of weight three. At \(M=L=K=0\), its
coefficient of \(z\) vanishes identically in the formal jets.
Here and below setting the parameters to zero only selects the
part without those factors in (68).

For explicit verification let \(D_0\) advance the \(W\) jets and
send \(R\) to \((h+c)W^2-cR\). With the parameters dropped start
the first two coefficients of \(f,Y\) at \((P,Q),(Q,-RP)\).
For each derivative replace a pair \((B,C)\) by
\[
   \left((D_0-d)B,\ (D_0-2d)C+eP\,\partial_R B-HWB\right).        \tag{70}
\]
For the first coefficient (69) reduces to
\((D_0-2h)(D_0+2c)Q-T(D_1,D_2)(W,P)=0\), by expansion,
where both slots now use \(D_0\). One can find \(T\) by matching
the coefficients of \(R,W,DW,D^2W\) with a general quadratic
in \(i,j\).
For the second use (70) twice, then substitute
\(D^i W=m^i,\ R=(h+c)/(c+2m)\) to extract the top coefficient
with \(W_m\) removed. The result is
\[
 \frac{27(t+1)C(m,t)}{16(4m+3t^2+6t)^2},                        \tag{71}
\]
where
\[
 \begin{aligned}
 C={}&-(1664t+1216)m^3\\
   &+(3744t^3+6704t^2+6912t+2944)m^2\\
   &-(10872t^5+41028t^4+67072t^3+56064t^2+24960t+5056)m\\
   &+3294t^7+14841t^6+34512t^5+53064t^4\\
   &\hspace{12mm}+55584t^3+36816t^2+13824t+2304 .
 \end{aligned}
\]
For \(m\le2d/5\) substitute \(m=d(2-q)/5\), \(d=3t^2/4\).
The resulting polynomial has positive nonzero coefficients in \(q,t\)
and a positive constant. Substitution of \(t=-3-s\) instead gives
negative nonzero coefficients in \(q,s\) and a negative constant.
Thus (71) never vanishes in this range. For \(m=(2d+1)/5\)
the same sign test uses \(m=(3t^2+2)/10\) and \(t=\pm(3+s)\).

The first power contributes at most \(2m+1-d\), strictly below
\(5m-2d\) since \(p\ge2\). Powers from the third on contribute
at most \(6m-3d\). Thus for \(5m\le2d+1\) we have
\[
                   \deg G=5m-2d                                  \tag{72}
\]
with leading coefficient (71) times \(W_m^5\). This proves the
first inequality of (66).

### The first two Taylor coefficients

Since \(V_1=W_1=0\) and \(R_1=(t+1/2)n\), we have \(f_1=tn/4\)
and \(Y_1=V_0 f_1+W_0R_1-an/4\). Thus
\[
 [x]G=(1+d-2h)(1+d+2c)Y_1-T(0,d+1)W_0 f_1 .
\]
It vanishes if \(n=0\), excluding \(5m=2d+1\) then. If \(5m=2d\),
\(G\) must be a nonzero constant. In particular \(a,b\) cannot
both vanish, since then \(V_0=W_0=R_0=f_0=Y_0=0\).
At \(b=a\), (41) forces \(n\ne0\), and the linear coefficient is
\[
 -\frac{an}{64(3t+4)}
  (135t^6-1314t^5-8880t^4-17856t^3-15808t^2-6112t-704).
\]
The parenthesis is positive at \(t=-3-s\) for \(s\ge0\) by
expansion. This also excludes an irrational positive root by
conjugation. A rational \(t\) must be integral by \(3t^2=4d\),
and \(5\mid d\) forces \(5\mid t\), impossible modulo five.
This proves the strict inequality.

### A second cancellation and its limit

Write \(W^{[i]}=D^i W\) and likewise for the other jets. Use the
following 33 differential monomials of weight four, with nonnegative
indices of total at most three in each product.
\[
 R f^{[i]},\qquad W^{[j]}Y^{[i]},\qquad
 W^{[j]}W^{[l]}f^{[i]}\ (j\le l),\qquad
 f^{[i]}f^{[j]}\ (j\le i).
                                                                    \tag{73}
\]
The two cancellation conditions are linear. At \(M=L=K=0\),
form a matrix whose columns are the coefficients of \(z,z^2\)
of (73) by (70), in the independent variables
\(R,W,W^{[1]},W^{[2]},W^{[3]}\). A product of two \(f\) jets
uses just the two first coefficients multiplied together in the
\(z^2\) row. There is a unique linear combination \(J_*\)
cancelling both powers with coefficient one on \(W^2 f^{[3]}\).

Here are the exact matrix certificate and evaluation, implemented in
[differential_descent](verify_ggv_free_boundary.py). Order the 39
nonempty rows lexicographically by the exponents of \(z\) and then
the five displayed variables. Delete rows \(21,25,26,28,32,34,35\)
numbered from zero and the column \(W^2 f^{[3]}\). Up to sign the
determinant is
\[
           1255242384360(t+1)^{16}(3t+2)(21t+10).
\]
Solve on these rows with right side minus the deleted column.
The coefficients are polynomials in \(t\) over the rationals and
substitution gives zero on all 39 rows. This checks existence and
uniqueness for both leading roots. The coefficients on
\(Rf,WY,W^2f,f^2\), the only terms contributing at zero, are
respectively
\[
\begin{aligned}
 &-3t(3t+4)(3339t^4+8856t^3+8650t^2+3760t+640)/8,\\
 &-3t(15291t^5+65271t^4+112236t^3+97364t^2+42688t+7680)/8,\\
 &3(12933t^6+52515t^5+85578t^4+70794t^3+30526t^2+6064t+320)/2,\\
 &3(t+1)(10557t^5+32121t^4+37632t^3+21352t^2+5788t+560)/2 .
\end{aligned}
\]
This is an exact calculation over \(\mathbb Q(t)\), independent of
the degree of the input polynomials.

Now take \(a=n=0\). Then \(M=0\) and \(b\ne0\) by (41).
At zero substitute \(V_0=Hb/(H-d),\ W_0=b-V_0,\ R_0=(1+t)b^2-V_0^2\)
and use the defining formulas for \(f,Y\). This gives
\[
\begin{aligned}
 J_*(0)&=\frac{3b^4t^4}{16(t+1)(3t+4)^4}\big(
 21870t^9+149202t^8+404937t^7+503439t^6+129774t^5\\
 &\hspace{35mm}-425456t^4-588000t^3-351312t^2-106144t-13440\big).
\end{aligned}
\]
The parenthesis has all positive coefficients at \(t=3+s\) and all
negative at \(t=-3-s\), hence \(J_*\ne0\).

On the other hand (68) and the two cancellations give
\[
 \deg J_*\le\max(2m+2-d,\ 3m+2-2d,\ 7m-3d).
\]
Indeed each of the first two powers must now contain \(L\) or
\(K\) or one of their derivatives, saving at least \(3m-2\).
If \(7m<3d\) and \(d\ge14\), every entry is negative, impossible.
For \(10\le d<14\), (43) below forces \(3\mid d\) since
\(a=n=0\). At \(d=12\) the only candidate \(m=5\) has
\(5m=2d+1\), already excluded. This proves (66). \(\square\)

## Why more derivatives alone do not continue the second step

Keep \(d\ge10,\ 3t^2=4d\) and characteristic zero. The obstruction
persists at **every finite derivative order**.
Keep the four types in (73), remove the cap on total order, and
allow \(M f^{[i]}\) as well. Take \(M\) to be one independent
monomial with \(DM=jM\), for either \(j=0,1\). These cover the
constant and linear parts separately. Work with scalar coefficients
over any such field containing \(t\), and combine
identical monomials. Consider the following sufficient tests
for removing the large terms in the weight-four estimate.
\[
 [z]_{M=L=K=0}=0,\qquad [z^2]_{M=L=K=0}=0,\qquad
                  [zM]_{L=K=0}=0.                               \tag{74}
\]
They are identities in \(R,W,DW,\ldots\) using (68). The last test
matters because a factor of \(M\) in the first power still allows
degree \(3m+j-d\). The first two tests alone would suffice for
the degree estimate with \(M=0\).

**Proposition (no universal weight-four cancellation).**
The only finite linear combination above passing (74) is zero.
In particular, changing the coefficients with \(m,d\) or allowing
higher derivatives in (73) does not give the same degree argument
for general boundary data. The tests impose identities before
specializing the jets to an actual solution. This distinction
leaves room for an argument using other equations on those jets.

*Proof.* First take the combination \(J_*\) itself. In the first
coefficient let \(B,C\) denote the part independent of \(M\)
and the coefficient of \(M\), respectively, with \(L=K=0\).
Start \(C\) for \(f,Y\) at \(0,-W^2\). Differentiation replaces
\(C\) by
\[
 (D_0+j-d)C+\big((h+c)/3-c-j\big)\partial_R B .
\]
In \(J_*\) this gives coefficient **20** on \((DW)^3\) and no
\(D^3W\) term. A correction from \(M D^i f\) contributes
\((D_0-d)^i P\) with \(L=0\). For the largest \(i\ge3\) used,
the coefficient on \(D^i W\) is \(3W^2-R\), so its multiplier
would have to vanish. Terms with \(i<3\) cannot supply \((DW)^3\).
Together with uniqueness in (73) this proves the claim through
order three. Corrections alone are independent by their highest
jets, including \(P\ne0\) at order zero.

### Highest derivative terms

Suppose now that the largest total order is \(N>3\). Grade the
independent jets \(W^{[i]}\) by \(i\), with \(R\) of grade zero.
For grade \(N\) in (74), derivatives act only on the \(W\) jets.
Indeed (68) and the \(DR\) equation introduce no derivatives of
\(W\) when differentiating \(z,M,R\). Denote this highest-grade
derivation by \(\partial\). Write the order-\(N\) combination as
\[
 A_* R D^N f+B(W,Y)+C(W,W,f)+E(f,f)+F_* M D^N f .
\]
Here \(B,C,E\) are multilinear differential operators with
homogeneous symbols of degree \(N\), symmetric in repeated slots.
For example \(B(x,y)=\sum b_{il}x^iy^l\) denotes
\(\sum b_{il}D^iW D^lY\). To read the symbols of products,
substitute \(W=\sum u_i\) with \(\partial u_i=x_i u_i\) and
compare the coefficient of the product of distinct \(u_i\).
This gives the average over the assignments of the \(x_i\) to
the slots, after dividing by the factorial of the number of inputs.

In the last test of (74) we get
\[
             F_*\partial^N(W^3-RW)-B(W,W^2)=0
\]
where the operators now use \(\partial\). Thus \(F_*=0\).
Writing \(S=x_1+x_2+x_3\) gives
\(\sum_i B(x_i,S-x_i)=0\). For fixed \(S\) the polynomial in
one argument is affine, by differentiating in \(x_1,x_2\) with
\(x_3=S-x_1-x_2\). Thus \(B(x,y)=b_*(2x-y)(x+y)^{N-1}\).
In the first test use \(P,Q\) from (68) at zero parameters.
The coefficient of \(R^2\) gives \(b_*=2A_*\), and the other
two coefficients give
\[
 C(W,W,W)=A_*\partial^N W^3,\qquad
 C(W,W,W^3)=\tfrac15 A_*\partial^N W^5 .
\]
They have the unique symmetric-in-the-first-two-slots solution
\[
                  C(x,y,u)=A_*(2x+2y-u)(x+y+u)^{N-1}.
\]
Substitution proves existence. For uniqueness take the difference
of two symbols and call its restriction to \(u=S-x-y\) the
polynomial \(g(x,y)\). On both triples and quintuples with sum
\(S\), the sum of \(g(x_i,x_l)\) over unordered pairs vanishes.
Appending two zeros to a triple makes the sum of \(g(x_i,0)\)
constant, so \(g(x,0)\) is affine. The triple and quintuple
with only one nonzero entry force \(g(0,0)=g(S,0)=0\).
Work over the rational function field in \(S\), so \(g(x,0)=0\).

On the quintuple apply
\((\partial_{x_1}-\partial_{x_2})(\partial_{x_3}-\partial_{x_4})\),
which preserves the sum. The fifth entry leaves the first four
free. The mixed derivative \(g_{xy}\) has zero rectangular
difference, so it is a sum of a function of \(x\) and one of \(y\)
(set the second and fourth arguments to zero). By symmetry and
the boundary just proved, integration gives
\(g(x,y)=xG_0(y)+yG_0(x)\) with \(G_0(0)=0\). The pair sum is now
\(\sum_i(S-x_i)G_0(x_i)=0\). Again \((S-x)G_0(x)\) is affine.
It vanishes at zero and at \(S\), proving uniqueness.

Consequently the highest terms other than \(E\) are those of
\(A_* D^{N-1}U\), where
\[
 U=R Df+4(DW)Y-2W DY+4W(DW)f-W^2Df .
\]
At grade one in the first two tests \(U\) vanishes, by substituting
\((P,Q),(Q,-RP)\) for the two pairs in (70) and holding \(R\)
fixed under \(\partial\). Thus the second test at grade \(N\)
leaves \(E(P,P)=0\). Its \(R^2\) coefficient \(E(W,W)=0\)
forces the symmetric symbol \(E\) to be zero.

### The next derivative terms

Subtract \(A_*D^{N-1}U\). In the parameter-free tests derivatives
of \(R\) can be removed using \(DR=(h+c)W^2-cR+ef\).
Every term where this is used has total order at most \(N-1\)
and remains in the four types (73). We test the coefficient of
the **single** jet \(W^{[N-1]}\), with all other positive jets
zero. For the subtracted expression this coefficient is just
\(A_*\partial_W\) of the pair of coefficients of \(U\) computed
by (70). Indeed that pair has grade zero, and all \(N-1\)
derivatives must hit the same \(W\).

For a pair of coefficients of the single jet, take in its first
entry the coefficients on \(W^4,RW^2,R^2\), and in its second
those on \(W^5,RW^3,R^2W\), in that order. The linear functional
with row
\[
                        (3,-11,-21,16,12,0)
\]
kills the contribution from every remaining term. To verify this,
multiply pairs by a scalar componentwise and use
\(P_*=P,\ Q_*=Q\) at zero parameters. The only possible pairs are
\[
\begin{gathered}
 R\partial_W(P_* , Q_*),\quad (Q_*,-RP_*),\quad
 W\partial_W(Q_*,-RP_*),\\
 W(P_*,Q_*),\quad W^2\partial_W(P_*,Q_*),\quad
 (0,P_*\partial_W P_*).
\end{gathered}
\]
All derivatives must be on one factor to contribute. In contrast
the same functional on \(\partial_W\) of the pair of \(U\) gives
\(1620(t+1)^2\) by (70). Hence \(A_*=0\), contradicting the
presence of an order-\(N\) term. \(\square\)

## Excluding the two extremal indices

**Theorem (exclusion of both extremal indices).**
For every characteristic-zero solution of (40)–(41) with \(d\ge10\)
and \(k\ne0\), for either leading root and arbitrary \(a,b,n\),
\[
                         \boxed{5m\ge 2d+2}.                     \tag{75}
\]
The bound \(7m\ge3d\) at \(a=n=0\) still applies. In particular
\(d=80+96s\) requires \(m\ge\lceil(162+192s)/5\rceil\).
The equalities \(5m=2d,2d+1\) could occur arithmetically only at
\(s\equiv0,2\bmod5\), respectively. Both are excluded, including
\(m=32\) at \(d=80\). No place or radius condition enters (75).

The key is to read **negative** Laurent coefficients of the polynomials
\(G,f\) in (67)–(69). At equality \(G\) is constant. Its vanishing
tail forces a gap, and the linear jet of \(f\) extends the gap through
the first possible contribution from \(n\). One step above equality
\(G\) is linear. Without the two boundary terms the same tail forces
a series whose cubic coefficients have a sign and a lower bound on
consecutive ratios. Restoring those terms gives bounds incompatible
with the values of \(G,f\) at zero.

### Two simultaneous coefficient equations

*Proof.* By (66) take \(\eta=5m-2d\in\{0,1\}\). Write
\[
 p=3m-d,\quad m=2p-\eta,\quad d=5p-3\eta,\quad
 g=c+2m,\quad \rho=(h+c)/g,\quad \kappa=\rho-1 .
\]
Thus \(p\ge2\) for equality and \(p\ge3\) for \(\eta=1\).
Use the monic normalization and letters of (67). With \(y=1/x\) set
\[
 U=W_m,\quad W=Ux^m w(y),\quad w(0)=1,\qquad
 N=n/(2U^3),\quad B=a^2/U^3 .
\]
Write \([i]\) for \([y^i]\), with negative subscripts zero. Define
\[
 S=w^2,\qquad R_i^*=\frac{h+c}{g-i}S_i,\qquad
 T=R^*-S,\qquad F=-wT ,
\]
using only the coefficients needed below. Here \(R_i^*\) is the
coefficient of \(R\) at \(2m-i\), divided by \(U^2\), through the
range used, by the equation for \(DR\).

For a deficit \(i\) put
\[
\begin{aligned}
 b_i'&=\tfrac{3(t+1)}{16}
  \big((72t+44)(i-5m)+126t^3+165t^2+288t+144\big),\\
 a_i'&=\tfrac{9(t+1)}{80}
  \big((312t+228)(i-5m)+450t^3+375t^2+800t+560\big)-b_i',\\
 \Delta_i&=a_i'+b_i'\kappa^2 .
\end{aligned}
\]
For \(j=0,1\) set \(C_{j,l}=0\) for \(l<0\), and otherwise
\(C_{j,l}=u_j(2m-l)S_l+v_jR_l^*\), where
\[
\begin{aligned}
 4u_j(s)={}&6j^2+j(9t^2+22t-8)+216t^4+741t^3+882t^2+420t+72\\
           &+s(2j+33t^2+52t+28)-4s^2,\\
 8v_j={}&-(3t^2+4t+4-2j)(33t^2+54t+24-2j).
\end{aligned}
\]
The two coefficient identities on a solution are
\[
\begin{aligned}
 \frac{[x^{\eta-i}]G}{U^5}
   &= a_i'[i]w^5+b_i'[i](wT^2)
      +N C_{1,i-p+1}-\tfrac34 B C_{0,i-p},\\
 \frac{[x^{p-i}]f}{U^3}&=F_i .
\end{aligned}                                                     \tag{76}
\]
They hold for \(0\le i\le m\) with \(i<3p-\eta-2\).
In particular \(F_{p-1}=tN/2\) by the linear jet, and \(F_i=0\)
for \(i>p\) in range.

To verify (76), in \(G\) use the parameter-free second power of \(z\)
and the terms linear in \(M\) in the first power. For the former,
(70) gives exactly
\[
 a'_{5m-D_0}W^5+b'_{5m-D_0}\big(W(R-W^2)^2\big),
\]
where the affine polynomials act as operators. For the latter, the
coefficient of \(zM_jx^j\), with \(M_j=[x^j]M\), is
\(u_j(D_0)W^2+v_jR\). This follows by the perturbation rule after
(74) starting at \(0,-W^2\). Both expansions are checked on
independent jets. Replacing \(D_0\) by \(D\) in the first display
costs at least \(2m-p=d-m\) indices by the \(DR\) equation.
The same minimum loss applies to using \(R^*\), replacing \(1/V\)
by \(x^{-d}\) in each retained power, or taking the next power in
(68). In the second power a parameter costs at least \(2m-1\).
In the first power \(M_jx^j\) costs \(p-j\) relative to \(5m-2d\),
and \(L,K\) or two factors of \(M\) cost at least
\(\eta+d-m-2=3p-\eta-2\). In \(f\) the only term needed is
\(x^{-d}(W^3-WR)\). These losses justify the stated cutoff, since
\(d-m=3p-2\eta\).

### The forced support and the linear jet

For \(i>0\) the coefficient of \(w_i\) in the first row and in
\(F_i\), respectively, is
\[
 L_i=5a_i'+b_i'\kappa\big(\kappa+4((h+c)/(g-i)-1)\big),
 \qquad P_i=3-\rho-2(h+c)/(g-i).
\]
In both cases
\[
 L_i>0\quad(0\le i\le m),\qquad
 t\big(tL_{p-1}/2+C_{1,0}P_{p-1}\big)>0 .                       \tag{77}
\]
The signs refer to either real value of \(t\). Here and in the
estimates below the [checker](verify_ggv_free_boundary.py) gives
exact polynomial sign certificates. For (77) set \(d=3t^2/4\)
and \(m=(2d+\eta)/5\). For the quadratic \(v(i)=(g-i)L_i\)
test its three Bernstein coefficients
\(v(0),\,2v(m/2)-(v(0)+v(m))/2,\,v(m)\).
For each of these and the second expression in (77), cancel the
fraction and substitute \(t=\pm(3+s)\). Numerator and denominator
each have one coefficient sign, equal to each other, with nonzero
constants. All original divisors are nonzero since \(c>0\).

If \(G\) is a monomial, \(w_i=0\) for \(0<i<p-1\) by (76)–(77).
The row at \(i=p-1>0\) then gives
\[
 L_{p-1}w_{p-1}+C_{1,0}N=0,\qquad P_{p-1}w_{p-1}=tN/2 .
\]
Thus \(N=w_{p-1}=0\). This rules out a monomial when \(\eta=1\)
by (72) and the linear jet of \(G\).

For \(\eta=0\) we must have a monomial. Now the only shift in (76)
is \(p\), so induction forces all deficits through \(2p-1\) to be
multiples of \(p\) whenever the coefficient is nonzero. Thus
\(u\in \mathbb F[x^p]\) over the coefficient field \(\mathbb F\), by the diagonal
change from \(u\) to \(W\). The descending pivots (58) give
\(A\in \mathbb F[x^p]\) too. Indeed \(n=0\), \(p\mid d\), and neither
\(\ell\) nor \(k\) enters through offset \(2d\).
Unless \(p=3\), (41) now gives \(k=0\).

At \(p=3,\eta=0\) we have \(B\ne0\) by the \(a=n=0\) part of
(66). Row \(2p=6\) is available in (76). The coefficient
\(F_6\) is a scalar times \(B^2\) since the only shift is three
and the rows are triangular. The finite check below gives a nonzero
scalar for both roots, contradicting \(F_6=0\).

### The case of a linear polynomial

Thus \(\eta=1\) and both coefficients of \(G\) are nonzero.
Rescale \(x\) by \(-G(0)/[x]G\), keeping \(u\) monic as above.
Indeed with scale \(s\) the new polynomial is \(s^{-3d}G(sx)\)
by (69), so it is proportional to \(x-1\). Reuse the letters for these
data. The left side of the first row in (76) is now
\([i](\Delta_0(1-y))\), so \(w_1=-\Delta_0/L_1\).
The recurrence fixes every entry in range once \(N,B\) are fixed.

First suppose \(3\le p\le86\). Solve for \(N\) from
\(F_{p-1}=tN/2\), which is linear with nonzero pivot by (77).
Then \(F_{p+1},F_{p+2}\) are affine in \(B\), since a factor of
\(B\) costs \(p\) indices and \(p+2<2p\). Both rows are in range
even for \(p=3\). The determinant
\[
 F_{p+1}(0)F_{p+2}(1)-F_{p+2}(0)F_{p+1}(1)                      \tag{78}
\]
is nonzero for both roots at each of these 84 indices, so the two
negative coefficients cannot both vanish.

Here are the finite certificate details. For each \(d\), use the first
prime in \([1000003,1001000)\) for which \(3t^2=4d\) has two
roots, and evaluate (76) at both. Start at \(w_0=1\), set \(w_i=0\)
temporarily and subtract the first-row residual divided by \(L_i\)
to get \(w_i\). For (78) evaluate \(F_{p-1}\) at \(N=0,1\) with
\(B=0\) to solve the linear equation. Recompute the rows with this
same \(N\) at \(B=0,1\). For the equality case use \(N=0,B=1\)
and a constant right side to obtain the scalar \(F_6\).
All divisions succeed and all 170 tests are nonzero in
[finite_strips](verify_ggv_free_boundary.py). This detects nonzero
characteristic-zero values because these are fixed rational
expressions in \(t\). The product of their two evaluations is
rational and reduces to a nonzero product, including when both
roots are rational. No reduction of a hypothetical solution is used.
For example at \(d=12,t=4\) modulo \(1000003\), \(N=140345\)
and the two columns in (78) are \((934877,10706)\) and
\((153304,339111)\), giving determinant \(855571\).
At \(d=15\) the two values of \(F_6\) for \(B=1\) are
\(128201,630376\) at \(t=84825,915214\) modulo \(1000039\).

### A sign estimate independent of the length

It remains to consider \(p\ge87\), equivalently \(|t|\ge24\)
in the linear case. First solve the first row of (76) with \(N=B=0\),
keeping its prescribed right side. Denote the resulting cubic
coefficients by \(F_i^\circ\). We claim
\[
 F_i^\circ>0\quad(1\le i\le p+1),\qquad
 F_{i+1}^\circ\ge F_i^\circ/4\quad(2\le i\le p).                \tag{79}
\]
We work only through \(p+1\), in the real field generated by \(t\).
Temporarily use \(w\) for this auxiliary series. Put
\[
 \Theta=y\,d/dy,\quad Z=1-w^3,\quad
 \lambda_i=\frac{\rho}{\kappa}\frac{i}{g-i},\quad
 J_i=\lambda_i[i](1-w^2),\quad H_*=wJ,\quad
 K_i=\frac{b_i'\kappa^2}{\Delta_i}.
\]
In this range
\[
 \kappa>0,\quad \Delta_i>0,\quad 0<K_i<3/2,\quad
 0\le\lambda_i<1/8,\quad 6\Delta_0>L_1.
\]
For \(\Delta_i,b_i',3\Delta_i-2b_i'\kappa^2\) it suffices to check
both endpoints by affinity, and for \(\lambda_i\) only the upper
endpoint by monotonicity. The same coefficient sign test as in
(77), now with \(t=\pm(24+s)\), verifies these inequalities.

We have \(T=\kappa(w^2-J)\), so \(F_i^\circ=\kappa[i](Z+H_*)\)
at positive indices. The first equation becomes, for \(i\ge2\),
\[
  0=[i]\left((1-Z)^{5/3}-2K_i(1-Z)J+K_i H_*^2/w\right).
                                                                    \tag{80}
\]
We can read the sign of the last term from
\[
 (g-\Theta)H_*=\frac{2\rho}{3\kappa}\Theta Z
                 +\tfrac13(\Theta Z)(1-Z)^{-2/3}J .
\]
Indeed \((g-\Theta)J=(\rho/\kappa)\Theta(1-w^2)\).
Thus each coefficient of \(H_*\) is a polynomial with nonnegative
coefficients in \(Z_1,Z_2,\ldots\), using \(g-i>0\) and the
positive coefficients of \(1-(1-Z)^{2/3}\). The same holds for
\(H_*^2/w=H_*^2(1-Z)^{-1/3}\), which has no linear term.

The nonlinear terms of \(-(1-Z)J\) are also nonnegative.
Write \(1-(1-Z)^{2/3}=\sum_{l\ge1}c_l Z^l\).
For \(l\ge2\) and \(i_1+\cdots+i_l=i\) with all \(i_j>0\),
the symmetrized coefficient in the ordered sum is
\[
 c_{l-1}\frac1l\sum_{j=1}^l\lambda_{i-i_j}-c_l\lambda_i .
\]
Convexity of \(v/(g-v)\) bounds the average divided by \(\lambda_i\)
from below by
\[
 \frac{1-1/l}{1+i/(l(g-i))}
 \ \ge\ 1-\frac{1+i/(g-i)}{l}
 \ >\ 1-\frac{5}{3l}=\frac{c_l}{c_{l-1}},
\]
since \(i/(g-i)<1/8\). Finally all nonlinear coefficients of
\((1-Z)^{5/3}\) are positive, starting with \(5/9\).
Restoring the linear term in (80) therefore gives
\[
 (5/3+4K_i\lambda_i/3) Z_i\ \ge\ (5/9)[i]Z^2
\]
whenever the preceding coefficients are nonnegative.
Since \(Z_1=3\Delta_0/L_1>1/2\) and the multiplier is at most \(23/12\),
induction gives \(Z_2\ge Z_1/8\) and
\(Z_{i+1}\ge Z_i/4\) for \(i\ge2\).
Consequently consecutive positive-index coefficients of \(\Theta Z\)
have ratio at least \(1/4\), including the step from one
to two. Multiplication by a series with nonnegative coefficients
preserves this lower ratio when the first factor has zero constant,
by shifting its index in the convolution. The displayed equation for
\(H_*\) and the increasing multipliers \(1/(g-i)\) give the same
bound for \(H_*\). This proves (79).

### Returning to the actual solution

Through \(p+1\) the two shifts \(p-1,p\) in (76) can occur at
most once. Thus for the actual cubic coefficients we have
\[
 \begin{aligned}
 tN/2=F_{p-1}&=F_{p-1}^\circ+\alpha_0 N,\\
 F_p&=F_p^\circ+\alpha_1 N+\beta_0 B,\\
 0=F_{p+1}&=F_{p+1}^\circ+\alpha_2 N+\beta_1 B ,
 \end{aligned}                                                    \tag{81}
\]
with
\[
 |\alpha_0|<1/4,\quad |\alpha_1|,|\alpha_2|<1/8,\qquad
 -16/100<\beta_0<-12/100,\quad |\beta_1|<1/900 .                \tag{82}
\]
Here is a short way to reproduce the rational functions in (82).
Use (76) first at \(0,1,2\), then keep only the linear changes at
\(p-1,p,p+1\) for \((N,B)=(1,0),(0,1)\) separately. In a product
the change in slot \(p-1+j\) uses just one changed factor, with
remaining indices summing to at most \(j\le2\). For the mixed
terms use the unchanged series. Divide each residual by \(-L_i\)
as before. This six-slot calculation is
[large_strips](verify_ggv_free_boundary.py) with
\(p=(3t^2+12)/20\). On subtracting each endpoint in the required
direction, the numerator and denominator pass the coefficient
sign test at \(t=\pm(24+s)\).

Let \(E=F_{p+1}^\circ>0\). The first equation forces \(N\) into
the real field generated by \(t\), with
\[
 |N|\le16E/(|t|/2-1/4)<2E,\qquad |tN|<34E .
\]
The last equation forces \(\beta_1 B\) real and of magnitude
greater than \(3E/4\). Thus \(B\) is real and \(|B|>675E\), in
particular \(a\ne0\). This argument does not assume the original
solution is real. Using \(F_p^\circ\le4E\) now gives
\[
 X=F_p/B,\qquad Y=2tN/B,\qquad
             -9/50<X<-5/50,\quad |Y|<1/4 .                      \tag{83}
\]
Indeed \(|X-\beta_0|<(4+1/4)/675\).

For the contradiction put \(b_*=b/a\). Define polynomials
\(\phi(b_*),\gamma(b_*),\psi(b_*)\) by evaluating \(f(0),G(0),[x]G\)
at \(a=1,b=b_*,n=1\) using (67) and (69). For this evaluation alone write
\[
\begin{gathered}
 v_0=H(b_*-1/2)/(H-d),\quad \omega_0=b_*-1/2-v_0,\quad
 r_0=(1+t)b_*(b_*-2)-v_0^2+3/4,\\
 \phi=(cr_0-(h+c)\omega_0^2+3((h+c)/3-c)/4)/e,\\
 y_0=v_0\phi-\omega_0^3+\omega_0r_0+1/4,\quad
 y_1=v_0t/4+\omega_0(t+1/2)-1/4,\\
 \gamma=(d-2h)(d+2c)y_0-T(0,d)\omega_0\phi,\\
 \psi=(d+1-2h)(d+1+2c)y_1-T(0,d+1)\omega_0t/4 ,
\end{gathered}
\]
where the two-argument \(T\) is the symbol of (69).
The actual values are \(a^2\phi,a^3\gamma,an\psi\).
Thus \(f(0)=U^3 F_p\) and \(G(0)+[x]G=0\) give the simultaneous
equations
\[
                  \phi-X=0,\qquad t\gamma+Y\psi=0.              \tag{84}
\]
Their resultant in \(b_*\) is nonzero throughout (83), even
allowing a complex common root. To check this, clear the denominators
in \(t\), take the resultant and substitute
\[
 X=\frac{-9-5u}{50(1+u)},\qquad Y=\frac{1-v}{4(1+v)},\qquad
 t=\pm(24+s).
\]
Here \(u,v>0,\ s\ge0\). Clearing the two positive denominators
to the respective degrees gives a polynomial with nonzero constant
and all nonzero coefficients of that sign for each choice of sign,
as verified by [boundary_resultant](verify_ggv_free_boundary.py).
The contradiction proves (75). \(\square\)

The identities (76) use the termination of two Laurent tails.
They do not solve the formal cancellation tests (74). For
\(5m-2d\ge2\) the polynomial part of \(G\) allows further initial
coefficients, so the one-parameter normalization leading to (80)
no longer fixes the right side.

## The exceptional ratio at three

**Proposition (a necessary boundary ratio).**
Suppose \(k\ne0\). If \(d\equiv1\bmod3\), or if
\(d\equiv2\bmod3\) and \(n=0\), then at every place above three
\[
 a b\ne0,\qquad |b|=|a|,\qquad
             |b-2a|\le |3|^{1/2}|a|.                            \tag{43}
\]
In particular when \(a=0\) the constant vanishes throughout these
two ranges, with \(b\) arbitrary. The strict boundary \(b=a\) also
excludes (43).

*Proof.* Take \(\pi^4=3,\ M=|A|_\rho\). Let \(A_*\) collect all
terms outside the exponent class \(2d\bmod3\). Follow the strict
inequalities
\[
 |A_*|_\rho<M,\quad |\pi a|<M^{1/2},\quad
 |n|\rho<M,\quad |3\ell/\pi|\rho^2<M^{3/2},\quad
 |3k|\rho^3<M^2
\]
from infinity to the first equality. This occurs since \(A\) has
order at least two if \(A_0=A_1=0\), in which case the last inequality
fails near zero. Otherwise the constant or linear term forces failure
of the first or third. Rescale with \(|q|^2=M\). Then \(A\) has norm
one, and \(U=\pi u\) has norm at most one since otherwise its fourth
power strictly dominates (40). Indeed with \(c'=\pi a\) the terms
involving \(U\) in (40) are
\[
 -U^4+2c'U^3+2\pi^2 A(U^2-c'U)-\pi^2 nxU^2+(3\ell/\pi)x^2 U.
\]
Reduce \(A,U,c',n,3\ell/\pi,3k\) to \(H,V,c,N,L,K\). Then
\[
 H(DH-Nx)=-V^3(V-2c)+Lx^2 V-Kx^3 .                              \tag{44}
\]
The largest surviving exponent \(m\) of \(H\) is \(2d\bmod3\)
because it dominates immediately to the right. It is at least two
(the linear term is excluded when \(d\equiv2\bmod3\)). Thus the
left side has degree \(2m\), forcing \(m=2e,\ e=\deg V\ge2\) and
\(e\equiv d\bmod3\).

Write \(V_{[i]},H_{[i]}\) for the classes of exponents modulo three.
The class zero part gives
\[
 V^3(V_{[0]}-2c)=Nx H_{[2]}+Lx^2 V_{[1]}-Kx^3 .
\]
The right side has degree at most \(2e+1<3e\). Hence \(V_{[0]}=2c\).
If \(c\ne0\), then \(\pi b\) reduces to \(2c\), and the bound on
\(b(b-2a)=A_0\) proves (43).

Suppose therefore \(c=0\). If \(e\equiv1\bmod3\), the degrees
\(2e+1,e+2,3\) are distinct and the projections retain the leading
terms, so \(N=L=K=0\). In the second range \(N=0\) by hypothesis.
Since \(V\) has no linear term we get \(K=0,\ L V_{[1]}=0\).
If \(L\ne0\), then \(V=V_{[2]}\) and
\[
 H DH=V(Lx^2-V^3)
\]
has only class two. Its class one equation gives
\(H_{[0]}H_{[1]}=H_{[2]}^2\).
There are \(3e-2\) distinct nonzero simple roots of \(Lx^2-V^3\)
by differentiation and the double zero at the origin. Each must
annul \(H_{[1]}\). Indeed if \(H_{[1]}\ne0\) there, put
\(z=H_{[2]}/H_{[1]}\) locally. Then
\(H DH=H_{[1]}^2(1-z)^3\), impossible at a simple zero.
For \(e>2\), this exceeds degree \(2e\) of \(H_{[1]}\).
For \(e=2\), \(H_{[1]}\) also vanishes at zero, again impossible.
So \(L=0\) in this range as well.

Now \(H DH=-V^4\). Any nonzero root of \(H\) of multiplicity
\(h\) prime to three would give odd order \(2h-1\). Hence \(H\)
is a monomial times a cube, entirely in class \(2d\).
All five inequalities are strict, a contradiction. \(\square\)

The ratio (43) is compatible with genuine zero-constant solutions.
For example choose \(b\ne0,\ 2a=(1-\alpha)b\) with \(\alpha\) as
above, \(u=b+x^d,\ A=\alpha u^2,\ n=\ell=k=0\).
Then (40) reduces to \(4\alpha^2 u^3(Du-d(u-b))=0\) and (41)
holds also when \(d=2\). For \(3\nmid d\) one has
\(|\alpha|=|3|^{1/2}\). Thus the equality case of (43) cannot
be excluded by the leading equation and the constant jet alone.

## The shifted dyadic equation

Now let \(\epsilon=|2|=1/2\), and at each radius take \(|q|=|u|_\rho\)
so that in scaled coordinates \(|u|=1\). There is no normalization
of \(n\) or \(r\). Write \(u=E+O\) by even and odd powers and put
\[
 N=n/2,\qquad R=r/2-\delta v,\qquad
 A=u(E-O-2a)+2(Nx+Rx^2+T),\qquad T=Y+Z
\]
with \(Y\) even and \(Z\) odd. The shift in \(R\) gives
\(\operatorname{ord}T\ge3\), since the coefficient of degree two
in \(u(E-O-2a)\) is \(2\delta v\). Also \(A_3=2Z_3-2aw\).
Use the notation
\[
 \sigma=\max(|a|,|b|),\quad \nu=|N|,\quad o=|O|,\quad l=|E|,
 \qquad F=Y-O^2,\quad C=F+Rx^2,\quad B=E^2-O^2+2(Y+Rx^2).
\]
In particular \(A=B+2(Nx+Z)-2au\).
As the original radius varies, \(N,R\) scale by \(s/q^2,s^2/q^2\)
respectively, \(Z\) by \(Z(sx)/q^2\). These identities matter for
comparing norms at different radii.

Let \(G_a\) denote the right side of
[(13)](GGV_DYADIC.md#normalization-and-the-first-reduction),
using this \(R,T\). Subtracting the old \(\ell,k\) terms from the
new ones gives exactly
\[
 \mathcal E/4=G_a+\Delta,\qquad
 \Delta=2\delta((2a-b)v-R)x^2u
           -\delta\{4Nv+3b(Z_3-2aw)\}x^3 .                     \tag{45}
\]
In particular neither the odd part nor the fourth row can in general
be copied unchanged. Put \(M_0=EDE-O DO\). A useful second expression
for the total correction to \(G_0\) is
\[
 \Psi=G_a-G_0+\Delta
 =-2au(M_0+DT)-aA Du+3auT-2aRx^2u-3au^2O+\Delta .
\]
Thus the exact odd equation, by taking odd terms in \(G_0\), is
\[
 B DZ+Z(DB-6C)+Nx(2EDE+2O DO+2DF-3F)+6EO C+\Psi_{\rm o}=0.     \tag{46}
\]
The term \(-3\delta bZ_3x^3\) in \(\Psi_{\rm o}\) acts on the
third coefficient alone.

Writing \(t=u_4\), the exact fourth row of (45) is
\[
\begin{aligned}
0={}&R^2+3N Z_3+3N(b-2a)w+(6b-4a)Rv\\
 &+4b(2a^2-3ab+b^2)t+(4b^2-6ab)v^2+(4b^2-5ab)Y_4 .
\end{aligned}                                                       \tag{46a}
\]

### Outer transitions and odd transport

**Proposition (free boundary transport).**
Suppose the scaled parameters satisfy
\[
 \sigma<\sqrt\epsilon,\qquad \nu\le\epsilon .                    \tag{47}
\]
Then \(|R|<\sqrt\epsilon,\ |Y|\le\sqrt\epsilon,\ |Z|\le\epsilon\).
Where \(\nu<\epsilon\)
the outer forms (18) with \(f=b=g=0\) of the
[dyadic analysis](GGV_DYADIC.md#the-next-form-on-the-outer-radii)
apply, including the common second binary digit of dominant indices
and the root conditions (21). The \(b\) in (18) denotes a scaled
reduction of \(R\), distinct from \(u(0)\). At \(\nu=\epsilon\)
the endpoint forms with \(f=b=0\) apply.

At any such radius satisfying
\[
 \max\big\{\nu\max(\epsilon |DE|,\epsilon o^2,|F|),\ \sigma o\big\}
                <\epsilon l o |C|,                               \tag{48}
\]
one has \(|Z|=\epsilon l o |C|\). In particular wherever also
\(o>\epsilon^{1/4}\), this becomes
\[
       |Z|_\rho=\epsilon |E|_\rho |O|_\rho^3/|u|_\rho^2           \tag{49}
\]
in the original coordinates. At a tie there with \(o<1\), a jump
of width \(w_0\) in the maximizing indices of \(u\) requires a jump
of at least \(w_0/3\) in the odd indices, rounded up to an even integer.

*Proof.* First show that \(|R|,|T|\le1\). Put
\(S=Nx+Rx^2+T\) and \(P=u(E-O-2a)\). In (40) divided by four
substitute \(A=P+2S\). The quadratic product becomes
\(-3(S-u(O+a))(S-uO)\). The derivative part becomes
\(A(M_0-aDu+DS)\). If \(|S|>1\), then
\(|A|\le\max(1,\epsilon|S|)<|S|\). All the remaining terms have
norm at most \(|S|\), using \(|R|,|Z_3|\le|S|\) in (45) and
\(nx(A-3u^2)/4=Nx(S-u(O+a)-u^2)\).
Thus \(-3S^2\) would strictly dominate. This proves the bounds and
gives \(\bar A=\bar u^2\). In (46a) the only term besides \(R^2\)
of possible norm \(\epsilon\) or greater is \(3NZ_3\), of norm
at most \(\epsilon\). This first gives \(|R|\le\sqrt\epsilon\).
Now \(|\Delta|<\epsilon\) by (45). For clarity, in \(G_a\) the
part at \(N=R=T=0\) has norm at most \(\epsilon\) by (17).
In the even part the square of \(T\) has norm \(|T|^2\), whereas
\(A DT\) has even norm at most \(\epsilon|T|\). All other terms
together are bounded by \(\max(\epsilon,\sqrt\epsilon |T|)\).
This gives \(|T|\le\sqrt\epsilon\), then the whole equation gives
\(|DT|\le\epsilon\) since \(|A|=1\). In particular \(|Z|\le\epsilon\),
so a second application of (46a) gives \(|R|<\sqrt\epsilon\).
Division by two and reduction now give precisely (18), since
\(\Delta/2\) disappears. The deductions (19)–(23) use only those
forms, \(\operatorname{ord}\bar u\ge2\) and the orders of \(Y,Z\).
The inequalities persist strictly outwards because \(|u|_\rho\)
grows at least quadratically once (47) holds.

For the transport assertion the two parts of \(\Psi\) satisfy
\[
\begin{aligned}
 |\Psi_{\rm o}|&\le\max(\sigma |Z|,\sigma o,\epsilon^2\sigma\nu |v|),\\
 |\Psi_{\rm e}|&\le\sigma\max(|DE|,o^2,|Y|,|Z|,\epsilon |R|,
                                          \epsilon\sigma |v|,\nu o).
\end{aligned}                                                       \tag{50}
\]
Indeed \(M_0\) is even, \(A_{\rm o}=2(Nx+Z-aO)\), and \(u^2\)
has odd part \(2EO\). Apply these facts to the displayed formula
for \(\Psi\). Since \(\epsilon|v|\le|DE|\), (48) makes all the
terms in (46) except \(B DZ\) and \(6EO C\) strictly smaller than
the maximum of their norms. Here \(|B|=1,\ |DB|\le\epsilon\)
and \(|DZ|=|Z|\). This proves the asserted equality. When
\(o^2>\sqrt\epsilon\), \(|C|=o^2\). Under (48) here, \(\nu<\epsilon\)
since \(|F|=|C|\). Thus (49) holds around the tie. Taking slopes of
(49) now gives the jump bound since both adjacent dominant indices
are even and the slope of \(\log |Z|_\rho\) cannot decrease. \(\square\)

## Reaching full degree with two small boundary values

**Theorem (full degree is impossible through balance).**
No solution of (40)–(41) has even one scaled radius with
\[
 0<\nu\le\epsilon,\qquad
 \epsilon o\le\nu,\qquad
 \sigma<\min(\epsilon^3,\nu^2),\qquad
                        \deg\bar u=d .                           \tag{51}
\]
In particular this excludes the entire early full-degree path
leading to \(d\equiv80\bmod96\), including ties at balance. It
requires neither \(r\ne0\) nor \(\delta=0\). The contradiction
comes from one further precision in the even equation after the
odd equation has determined the leading coefficient of \(F\).

### Bounds up to equality

*Proof.* Suppose (51) holds. By (47) we have \(o<1\), using the
even reduction at \(\nu=\epsilon\) if necessary. Write \(V=\bar E\)
of degree \(d\), so \(d\) is even. Put
\[
 m=\max(|DE|,\epsilon |R|,\nu o,o^4),\quad
 S=\max(m,\epsilon o|R|/\nu,|F|,|Z|/\nu).
\]
Here \(0<m<1,\ \epsilon o^2\le m\). The fourth row gives
\[
                      |R|^2\le\nu^2 S .
\]
Indeed \(|w|\le o,\ \epsilon^2 |t|,\epsilon |v|\le|DE|\),
and \(|Y|\le S/\epsilon\). In (46a) the terms after \(3NZ_3\)
are bounded by \(\max(\sigma,\sigma^2/\epsilon)S\), using also
\(|v|,|R|\le1\). Hence \(\epsilon o|R|/\nu\le\epsilon o\sqrt S<S\).

If \(S>m\), at scale \(\nu S\) the only possible contributions in
(46) are
\[
                  B DZ-3NxF+6EOF .
\]
Indeed \(|DB|\le\epsilon,\ |C|<1\), the derivative terms with
\(Nx\) cost at most \(\nu\max(\epsilon |DE|,\epsilon o^2,
\epsilon^2 |F|)\), and (50) applies since \(\sigma<\nu^2\).
Consequently \(V^2 G=(p_* x+VJ_*)F_*\) after reduction, where
\(p_*\ne0\), \(G,F_*\) are the reductions of \(Z,F\) at scales
\(\nu S,S\), and \(J_*=0\) for strict inequality \(\epsilon o<\nu\).
Here and below a reduction at a specified scale divides by a scalar
of that norm, absorbing units into the notation. At least one of
\(G,F_*\) is nonzero, hence both are. The multiplier has order
one and is coprime to \(V\) away from zero. Since \(G\) has order
at least three, \(V^2\mid F_*\) with at least two additional zeros
at zero, contrary to \(\deg F_*\le2d\). We obtain
\[
          |F|\le m,\quad |Z|\le\nu m,\quad |R|^2\le\nu^2m.        \tag{53}
\]

At scale \(m\) the even equation retains at most
\[
 E^3 DE-3O^4+2Rx^2 E^2+3NxEO+E^2 O(DO-3O).                       \tag{54}
\]
Indeed in the [even expansion after (28)](GGV_DYADIC.md#full-degree-at-the-inner-endpoint)
combine \(DY-O(DO+3O)=DF+O(DO-3O)\).
Here \(|DF|\le\epsilon m,\ |DY|\le\max(\epsilon m,\epsilon o^2)\),
\(|Y^2-O^4|\le m\max(m,\epsilon o^2)<m\), and
\(|DO\pm3O|\le\epsilon o\). The remaining products are smaller
by (53), \(|R|<1\), \(o<1\) and (50).

For \(\epsilon o<\nu\) the last term disappears. The first, third
and fourth terms have reduced degrees at least \(3d+2\), exactly
\(2d+2\) and at most \(2d\), respectively, whenever present.
Thus \(m=o^4\ge\nu o>0\) (if \(o=0\), the first and third
terms already contradict the definition of \(m\)). Hence
\(\nu>\epsilon^{3/2}\). Increase the radius up to
\(\nu=\epsilon^{3/2}\) or the first equality \(\nu=\epsilon o\),
whichever comes first. Full degree persists, \(\sigma\) decreases,
and \(\nu\) decreases strictly to zero, so (51) continues to hold.
By the strict-case bound the endpoint must have equality.

Now \(\nu=\epsilon o\). Since \(|R|^2\le\nu^2m\) and
\(\nu^2=\epsilon\nu o\), we have \(|R|<m\).
If \(m>\nu o\), (54) reduces to the derivative and fourth power.
They must both survive. Then \(m=o^4>\epsilon^2\), so the leading
degree of the reduced derivative is two modulo four. Its product
with \(V^3\) has degree two modulo four if \(4\mid d\), impossible.
If \(d\equiv2\bmod4\), the derivative has full degree, also
impossible since \(\deg O<d\). Thus \(m=\epsilon o^2\) and
\(o\le\sqrt\epsilon\). Since \(|DE|\le\epsilon^2\), \(V\) is
supported on multiples of four. If \(o<\sqrt\epsilon\), the
fourth power disappears. Dividing the remaining reduction by
\(V\) gives \(V\mid xJ_*\), now with \(J_*\) the reduction of
\(O\) at its norm. Hence \(xJ_*\) is proportional to \(V\).
All its odd indices before multiplication by \(x\) are three
modulo four, so \(|DO-3O|<\epsilon o\). The last term disappears
as well, forcing \(V^2\mid xJ_*\), impossible. We have proved
\[
           o=\sqrt\epsilon,\quad \nu=\epsilon^{3/2},\quad
           m=\epsilon^2,\quad |R|\le\epsilon^{5/2}.              \tag{55}
\]

### The two balance equations

Take \(\pi^2=2\). Use **integral lifts**
\[
 p=N/(2\pi),\quad J=O/\pi,\quad H=DE/4,\quad
 f=F/4,\quad G=Z/(8\pi),\quad j_*=(DJ-3J)/2 .
\]
The bounds follow from (53) and (55). With bars for reduction in
the residue field, and subscripts in brackets selecting exponents
modulo four, the even and odd equations give
\[
 V^3\bar H+\bar J^4+V^2\bar J\bar J_{[1]}+\bar p xV\bar J=0,    \tag{56}
\]
\[
 V^2\bar G=\bar p x\bar J^2+(\bar p x+V\bar J)\bar f .           \tag{57}
\]
For (56) divide (54) by four. For (57) divide (46) by \(8\pi\).
Only \(2O DO\) survives from \(2EDE+2O DO+2DF\) at scale
\(\epsilon^2\), and \(|\Psi_{\rm o}|<\epsilon^{7/2}\).

First take **class two** of (56). It yields
\(V\mid x\bar J_{[1]}\), so \(\bar J_{[1]}=0\) by degree
since \(4\mid d\). Also \(\bar H_{[2]}=0\). Taking class zero
first would leave a mixed term \(V^2\bar J_{[3]}\bar J_{[1]}\).
To handle arbitrary ties, write \(z=x^4,\ V=B_0(z),\
\bar J=x^3 T_0(z)\), so \(\bar H=zB_0'(z)\).
Put \(b_0=\deg B_0,\ s_0=\deg T_0<b_0\). Dividing (56) by
\(z B_0\) and differentiating in characteristic two gives
\[
 B_0^2 B_0'+z^2 T_0^4/B_0+\bar p T_0=0,\qquad
 \bar p T_0'=z^2 T_0^4 B_0'/B_0^2 .
\]
If \(B_0'\ne0\) has degree \(l_0\), then the first identity
forces \(2+4s_0=3b_0+l_0\). The right side of the second would
have degree \(b_0+2l_0>s_0-1\). Thus both derivatives vanish.
It follows that
\[
   \bar H=0,\qquad \bar J^3=\bar p x V,\qquad
   \deg\bar J=h=(d+1)/3,\qquad
   \operatorname{supp}\bar J\subset 3+8\mathbb Z .
\]
Equation (57) has \(\bar f=\bar J^2+V^2,\ \bar G=V\bar J\)
by substitution. Uniqueness follows by applying the divisibility
argument above (53) to the difference of two answers.
Thus \(|Y_{2d}|=\epsilon^2\). Since
\(Y_{2d}=(\alpha-1)u_d^2/2\) and \(|\alpha|=1\), the leading
equation gives \(v_2(d)=4\), hence \(d\equiv80\bmod96\).

### A further coefficient at balance

Retain the even part of \(\mathcal E/16\) modulo terms of norm
**strictly below** \(\epsilon\). It is
\[
 0\simeq E^3H+E^2J j_*+E^2 Df+2EHJ^2
              -pxEJ-J^4+2J^3 j_* .                              \tag{64}
\]
For a direct expansion use \(Y=2J^2+4f,\ DY=4J DJ+4Df\)
in the even part after (28). The \(R\) term \(E^2Rx^2/2\)
is smaller by (55), as is \(\Psi_{\rm e}/4\) by (50).
All terms with \(G\) are smaller too. In (64) the two terms
with an explicit factor two disappear since \(\bar H=\bar j_*=0\).

We must allow fractional valuations. Put
\(M_1=\max(\epsilon,|H_{[2]}|,|J_{[1]}|)\).
Then \(|E_{[2]}|=\epsilon|H_{[2]}|\) and
\(|(j_*)_{[3]}|\le\epsilon\) with **strict** inequality since
\(\bar J\) is supported on \(3\bmod8\).
Also \(|(j_*)_{[1]}|\le|J_{[1]}|<1\). In class two of (64),
\(J j_*\) therefore contributes below \(M_1\) since its two
same-class products do, and \(|(E^2)_{[2]}|\le\epsilon|E_{[2]}|\).
The mixed terms in \(J^4\) have a factor two and a factor
\(J_{[1]}\). Thus only
\[
        E_{[0]}^3 H_{[2]} - px E_{[0]}J_{[1]}
                         + E_{[0]}^2 (Df)_{[2]}
\]
can contribute. If \(M_1>\epsilon\), the last term disappears,
and after division by \(V\) the first two have distinct degrees
when present. Hence \(M_1=\epsilon\).

Divide this class by two and reduce. As \(\bar f=\bar J^2+V^2\),
\(\overline{(Df)_{[2]}/2}=\bar J^2\). We obtain
\[
       V^3\overline{H_{[2]}/2}
       +\bar p x V\overline{J_{[1]}/2}+V^2\bar J^2=0 .            \tag{65}
\]
The three degrees are at least \(3d+2\), at most \(2d\), and
exactly \(2d+2h\), respectively, for the nonzero terms. Since
\(2h<d\), the last term cannot cancel. This proves the theorem.
\(\square\)

## Scope and checks

In (42) the discrepancy is \(-8\) and \(Z_3=10\) by the definition
of \(T\). The term \(-3\delta bZ_3x^3\) in (45) cannot be discarded
in the exact equation. Here \(3\mid d,\ N=0\), so neither (43)
nor (51) applies. For every \(d>3\) prime to three, the polynomials
truncated after (42) must fail at least one of the intervening
rows. They have \(n=0\) and \(|3|_3\ne|11|_3\), contrary to (43)
if all the rows held. This is a polynomial test, with no inference
of geometric realization.

The [GGV normal form](GGV_DIFFERENTIAL.md#exact-differentials-in-the-degree-gcd-16-normal-form)
sets \(\delta=0\) separately. In the ruled family only \(Q\) of
degree two in \(y\) has been treated here. Higher family parameters
give \(Q\) of degree \(3a_{\rm family}-1>2\), outside the involution
used to derive (40). Even for the quadratic chart it remains to
exclude or construct polynomial solutions of (40)–(41) with
\(k\delta\ne0\) for unbounded \(d\). For \(d=80+96s\) and \(n\ne0\), any remaining
solution must satisfy (75) and avoid (51) at every dyadic place. For example,
the leading term might first attain the norm strictly after
\(\nu=\epsilon o\), or the scaled boundary values could be too
large. The argument at three makes no assumption that \(n\)
disappears in this degree class. Below \(m/d=1/2\) the next case is \(5m=2d+2\).
Extending (76) to that case would allow a quadratic polynomial
part in \(G\). A replacement for (79) would have to account for
the extra coefficient.
At \(m/d\ge1/2\) the quadratic terms can already reach offset
\(d\) in the construction of \(V\).
For \(n=0\), (51) is unavailable and (43) still permits the
boundary ratio near two. These polynomial tests alone do not
exclude any geometric sheet label.

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jacobian/monodromy-theory/verify_ggv_free_boundary.py
~~~

The [symbolic checks](verify_ggv_free_boundary.py) cover the jets,
(42), the pivots, cubic factorization, sparse residual and resultant,
the change of variables (67), (69)–(72), the linear jet, the
rank minor and all cancellation rows of (73), the constant term,
the correction in (74), and both evaluations of the single-jet
functional. For (75) they check the quintic and mixed terms of
(76), pivots, 170 modular nonvanishings, the uniform rational
bounds and the resultant (84). The Laurent cutoffs and the sign
induction in (79) are written arguments. The checks also cover the
two parity decompositions of (40),
the fourth row, both balance equations and the additional precision
in (64). A tied degree-80
example passes (56)–(57) and fails (65) in degree 214. The sign
induction, degree, symbol and valuation arguments are written proofs.
All checks are internal.
