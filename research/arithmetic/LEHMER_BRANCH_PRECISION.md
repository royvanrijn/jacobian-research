# Eight bits from one family of embedded elliptic maps

The [tangent-direction calculation](LEHMER_TANGENT_DIRECTIONS.md)
left one exceptional direction in the split supersingular family with
a particularly simple subset of embedded maps. We determine exactly
how far its count controls the cancellation problem by congruences
at two.

Use the notation of D1–D3. For an odd prime \(p\), write \(T_p\)
for the normalized difference of the two intersections. Equivalently
\(135T_p=L_p-480J_p\) in the [three sums of S4](LEHMER_SUPERSINGULAR_INTERSECTIONS.md#the-residual-equality-with-two-summation-variables).
The branch count \(K_p\) uses columns \((x,Fy,0\,;\,0,0,0)\) with
the derivatives of \(x,y\) both equal to one. By D2,
\[
 K_p=8g_p,\qquad
 g_n=\sum_{\substack{a+4b=n\\a,b>0\ {\rm odd}}}\sigma_1(a)\sigma_1(b).
\]
On \(p\equiv-1\bmod 2^{14}\) put
\[
 u_p=(p+1)/2^{14},\qquad v_p=K_p/128=g_p/16,\qquad t_p=T_p/2^{14}.
\]
All three are integers by D2.

**Theorem B1 (Precision of the branch count).**
For every prime in this progression,
\[
                \boxed{t_p\equiv75u_p+169v_p\pmod{256}.}          \tag{1}
\]
Thus one positive sum reduced modulo 4096 tests nonvanishing modulo
\(2^{22}\). Among primes that passed D2 in the progression
\(-1\bmod 691\cdot 2^{14}\), (1) excludes a further fraction
\(31/32\) in relative natural density. The total excluded
fraction in that progression is \(255/256\). These proportions
follow from D3, or from the direct count below.

**Theorem B2 (Independence of all subsequent bits).**
Fix \(k\ge8\). In any reduced residue class of primes modulo
\(2^b m\), with \(b\ge22\), \(m\) odd and \(p\equiv-1\bmod2^{14}\),
the pairs
\[
                     (t_p,v_p)\bmod 2^k
\]
are uniformly distributed on the \(2^{2k-8}\) pairs satisfying (1).
Here \(u_p\bmod256\) is fixed. Each allowed pair has relative natural
density \(2^{8-2k}\) in that class.

In particular, after any finite refinement of the prime progression
and of the residue of \(v_p\) consistent with (1), the next bit of
\(t_p\) beyond (1) still takes both values equally often. This is
a limitation on congruence information. The statement says nothing
about conditioning on the exact integer \(p\) or on a condition of
density zero. It does not show that \(T_p=0\) ever occurs.

The test in (1) is geometric in its input. Its proof uses the Galois
representations of two modular forms, including the comparison
\(T_p=\tau(p)\) from [the genus-six calculation (5)](LEHMER_ELLIPTIC_CYCLES.md#the-exact-cancellation-to-exclude).
The first three bits already have a separate proof by counting
and Sturm in D2. For context, [Loeffler, Proposition 3.3.2 and
Theorem 3.4.1](https://arxiv.org/pdf/1411.1789) gives openness for
pairs of non-CM newforms outside the twist case, with the appropriate
determinant constraint. An open image alone would leave the exact
precision and the distribution at the first free bit unspecified.
We calculate these directly. For the discriminant form we check
the needed case of [Swinnerton-Dyer, (2) and Appendix (35)](https://gaetan.chenevier.perso.math.cnrs.fr/GT/swinnerton_dyer.pdf)
by a small Sturm computation, without the full image description
used in D3.

## The second trace

Write \(V=\sum_{n>0\ {\rm odd}}\sigma_1(n)q^n\),
\(U=\sum_{n>0\ {\rm odd}}\sigma_3(n)q^n\), and
\(A=1+24\sum_{n>0}\sigma_1(n_{\rm odd})q^n\), where \(n_{\rm odd}\)
is the odd part. A subscript on a series in this section denotes
dilation, so \(A_j=A(q^j)\). By (3) of D1,
\(U=V A_2\), and \(A_2-A_4=24V_2\). Define
\[
 h=V(4A_4-A_2)/3=U-32V V_2=\sum_{n\ge1}h(n)q^n .
\]
It is the normalized weight-four newform of level eight with trivial
character. We verify this and the relation
\[
 128g_n=
 \begin{cases}
  \sigma_3(n)-h(n), & n\equiv1\bmod4,\\
  \sigma_3(n)+7h(n),& n\equiv3\bmod4
 \end{cases}                                                     \tag{2}
\]
for positive odd \(n\).

Use [Stein, Theorems 2.10, 5.8, 9.18 and §9.2](https://www.wstein.org/msri06/refs/stein-book-on-modular-forms.pdf).
As in D2, \(A=2E_2(q^2)-E_2(q)\) for the constant-one normalization,
and \(24V=A-A_2\). Thus \(h\) is modular at level eight. The constants
of \(A\) at infinity and zero in weight-two slash coordinates are
\(1,-1/2\). Indeed the sum of its three translates over the level-two
cosets has weight two at level one, hence vanishes. The two translates
at zero have equal constant. At a reduced cusp of denominator \(c\)
the constant for \(A_j\) is \((d/j)^2\) times the constant of \(A\)
at denominator \(c/d\), with \(d=\gcd(c,j)\). This follows by reducing
the first column of \(\operatorname{diag}(j,1)\gamma\) for the cusp
matrix \(\gamma\), leaving an upper triangular factor with diagonal
\(d,j/d\). Consequently \(4A_4-A_2\) has zero constant for \(4\nmid c\)
and \(V\) does for \(4\mid c\). This includes infinity at \(c=0\).

There are at least four distinct cusps at level eight by the four
values of \(\gcd(c,8)\). The total order bound is four by the index
12 and weight four. Indeed the product over cosets is level one and
its order at infinity adds the cusp orders in their respective local
parameters, since each cusp occurs with its width. Apply level-one
valence. Thus a cusp form with zero first coefficient vanishes, and
\(h=q-4q^3-2q^5+24q^7+\cdots\) spans. The same bound in levels
\(1,2,4\) is respectively \(1/3,1,2\), with at least \(1,2,3\)
cusps, so there is no old part. This proves the newform assertion.
For (2) project onto the two classes modulo four by the translation
argument of D2. The forms \(V V_4,U,h\) then have level dividing 16.
The weight-four Sturm bound is eight. At \(1,3,5,7\) the values of
\(g_n\) are \(0,0,1,4\), proving (2) by the displayed coefficients
and repeated division by two as in D2.

## A common group with two matrix representations

Use the continuous 2-adic representations for \(\Delta,h\) with
arithmetic Frobenius conventions, as in [Edixhoven, Theorem 1](https://math.uni.lu/nt/summerschool2018/bas.pdf).
Both are normalized newforms with rational coefficients and trivial
character of level a power of two. Work over \(\mathbb Q_2\), using
stable lattices. Write \(\chi\) for the 2-adic cyclotomic character.
The determinants are \(\chi^{11},\chi^3\), and both representations are unramified outside
two. We use the [Chebotarev argument of Serre, §§1, 4.6–4.7](https://www.numdam.org/item/SDPP_1974-1975__16_1_A15_0.pdf)
on finite quotients.

We give the required discriminant trace congruence directly. For
\(n\equiv5\bmod8\), write \(F_n=[q^n] f^3\) as in D2. Then
\[
             F_n+2\sigma_{11}(n)\equiv0\bmod16 .
\]
Indeed use the projection to this class of
\(f^3+(2\cdot691/65520)E_{12}\) as in D2, with constant-one
normalization. It has weight twelve, level dividing 64 and integral
coefficients. The complete nonautomatic rows through the Sturm bound
96, in order starting at five with step eight, are
\[
\begin{array}{c|rrrrrrrrrrrr}
 F_n\bmod16&4&4&0&4&4&4&4&4&0&0&8&0\\
 \sigma_{11}(n)\bmod16&14&6&0&6&14&6&14&6&0&0&12&0 .
\end{array}
\]
Apply Sturm successively at two as in D2. Now (8) of D2 gives
\(T_n\equiv1537\sigma_{11}(n)\bmod4096\) in this class since
\(1+2\cdot176896\equiv1537\bmod4096\).

Take the joint image including \(\chi\). It is pro-2. At every odd
prime the trace for \(h\) is even by (2), and that for \(\Delta\)
is even by D2, (8).
By Chebotarev this holds throughout the image. In residue
characteristic two every reduced matrix has characteristic polynomial
\((X-1)^2\), hence order one or two. Higher congruence kernels are
pro-2. The joint image is topologically generated by complex
conjugation \(c\) and a fixed Frobenius \(X\) at three. Otherwise
some finite 2-group quotient has their images inside a proper maximal
subgroup, giving a quadratic character trivial on both. Every quadratic
extension unramified outside two lies in \(\mathbb Q(\zeta_8)\)
by the quadratic discriminant formula, while \(-1,3\) generate the
units modulo eight.

Let \(H=\ker\chi\) in this joint image, and set
\[
                      J_i=c X^i c X^{-i}\quad(i\ge1).
\]
These elements topologically generate \(H\). Their closed generated
subgroup is preserved by conjugation by \(c\) and \(X\), using
\(cJ_ic=J_i^{-1}\) and \(XJ_iX^{-1}=J_1^{-1}J_{i+1}\).
Invariance under \(X^{-1}\) follows by taking limits of positive
powers in the pro-2 group. The resulting quotient is abelian.
There is no further kernel because
\((e,n)\mapsto(-1)^e3^n\) identifies
\(\mathbb Z/2\times\mathbb Z_2\) with \(\mathbb Z_2^\times\).
Indeed \(v_2(3^{2^j}-1)=j+2\) for \(j\ge1\) by successive squaring
and no power of three equals \(-1\) modulo eight.

### Normalizations at three

In each representation separately diagonalize \(c\) as
\(C=\operatorname{diag}(1,-1)\). Write \(D=\det X,\ t=\operatorname{tr}X\),
\(s=\operatorname{tr}(CX)\) in that representation. Set
\[
 a=(t+s)/2,\quad d=(t-s)/2,\quad \kappa=ad-D,\quad r=v_2(\kappa).
\]
The following data suffice.

| Representation | \(D\) | \(t\) | Information on \(s\) | \(r\) |
|---|---:|---:|---|---:|
| \(\Delta\) | \(3^{11}\) | \(252\) | \(1537(1-D)\bmod4096\) | 9 |
| \(h\) | \(27\) | \(-4\) | \(1-D\bmod128\) | 6 |

Indeed \(\chi(cX)=-3\equiv5\bmod8\). Apply the congruence just proved
and (2) to Frobenius classes approximating \(cX\). Both \(s\)'s have valuation
one. Substitution gives \(\kappa\equiv512\bmod1024\) and
\(\kappa\equiv64\bmod128\) respectively. Thus the product of the
off-diagonal entries is nonzero and by rescaling the eigenvectors
we can take
\[
                       X=\begin{pmatrix}a&1\\\kappa&d\end{pmatrix}.
\]
In particular \(a,d\) are odd. Write \(\alpha=t^2/D\).
The two values of \(\alpha\) agree modulo 512, since
\(v_2(252^2\cdot27-16\cdot3^{11})=9\).
This agreement, together with the unequal valuations of \(\kappa\),
will give both the congruence and its exact limit.

## Coordinates on the cyclotomic kernel

Write \(X^i=\left(\begin{smallmatrix}a_i&b_i\\\kappa b_i&d_i\end{smallmatrix}\right)\).
Then \(b_0=0,b_1=1,b_{i+1}=t b_i-D b_{i-1}\), by the characteristic
polynomial. Directly
\[
 J_i=x_i I+P_i,\quad
 x_i=1+2\kappa b_i^2/D^i,\quad
 P_i=\frac{-2b_i}{D^i}
                   \begin{pmatrix}0&a_i\\\kappa d_i&0\end{pmatrix}.
\]
Put \(P=P_1,Q=P_2\), and define
\[
 L=\operatorname{tr}(CPQ)=-4\kappa s t/D^2,\qquad
 R=(PQ-QP)/2=(L/2) C .
\]
In particular \(v_2(L)=r+5\), equal to 14 and 11 respectively.
Use the ordered basis \(I,P,Q,R\), which is independent since
\(L\ne0\). Its integral span \(\mathcal A\) is a ring. In fact
\[
 P^2=\lambda I,\quad Q^2=\mu I,\quad
 PQ=\nu I+R,\quad QP=\nu I-R ,
\]
where \(\lambda,\mu,\nu\) are divisible by \(2^{r+2}\), from the
off-diagonal entries. Further
\(RP=\nu P-\lambda Q,\ RQ=\mu P-\nu Q\), with negatives for
the reversed products, and \(R^2=(\nu^2-\lambda\mu)I\).
All congruences in this ring are coefficientwise in the given basis.
In particular \(R\) kills \(P,Q,R\) modulo 256 in both rings.

For \(i<j\) put
\[
 d_{ij}=\operatorname{tr}(CP_iP_j)/L
       =\frac{b_i b_j b_{j-i}}{t D^{j-2}},                     \tag{3}
\]
extending by skew symmetry and zero diagonal. Indeed
\(a_i d_j-d_i a_j=-sD^i b_{j-i}\), by multiplying \(X^i\)
by \(X^{j-i}\) and using \(a_i-d_i=s b_i\).
Each \(d_{ij}\) is an integral polynomial in \(\alpha\), the same
polynomial for both representations. In the recurrence \(b_j\)
is homogeneous of weight \(j-1\) for weights \(1,2\) of \(t,D\).
One of \(i,j,j-i\) is even and its polynomial contains a factor
\(t\). Dividing out that factor leaves weight \(2j-4\), so division
by \(D^{j-2}\) gives the assertion.

We have
\[
 P_i=y_i P+z_i Q,\qquad y_i=d_{i2},\quad z_i=d_{1i}.
\]
In particular \(y_i,z_i,d_{ij}\) agree across the two
representations modulo 512. The parity of \(y_i\) is the parity
of \(i\). For \(i>2\) use \(d_{2i}=b_i b_{i-2}/D^{i-2}\)
and \(b_i\equiv i\bmod2\). The first two cases are immediate.
Also \(y_3=1-\alpha,\ z_3=\alpha-1\) are both odd.
All \(J_i\) and their inverses \(x_i I-P_i\) therefore belong to
\(\mathcal A\). Every element of \(H\) has in each representation
the form
\[
             S=xI+yP+zQ+wR,\qquad x\equiv1\bmod 2^{r+1},         \tag{4}
\]
by the multiplication table and closure.

**Lemma B3 (Common coordinate).**
For any element of \(H\), its coordinates \(w_\Delta,w_h\)
in (4) satisfy \(w_\Delta\equiv w_h\bmod256\).

Work first with a word in the generators and their inverses. Modulo
256 the two ring tables coincide and products of three off-diagonal
factors vanish. For a word with indices \(i_1,\ldots,i_m\)
and exponents \(\epsilon_j=\pm1\), the last coordinate is therefore
\[
      w\equiv\sum_{j<k}\epsilon_j\epsilon_k d_{i_j i_k}
                         \prod_{\ell\ne j,k}x_{i_\ell}\pmod{256}.
\]
Here \(x_i\equiv1\) on the discriminant side, whereas
\(x_i\equiv1+128y_i\) on the weight-four side by \(r=6\) and the
parity of \(b_i\). The difference divided by 128 is a sum modulo two
over triples of positions, each contributing
\[
                 y_i d_{jl}+y_j d_{li}+y_l d_{ij}=0 .
\]
This is the alternating determinant identity for three vectors
\((y_i,z_i)\) in two dimensions. It cancels the last possible
difference. Pass to the closure to prove the lemma.

## From the common coordinate to the prime congruence

It is convenient here to include primes \(p\equiv-1\bmod 2^{13}\).
Take a Frobenius element in the joint image. It can be written
\(cX^n S\) with \(S\in H\), \(n\in2^{11}\mathbb Z_2\), since
\(-3^n=p\). Powers with 2-adic exponents are limits in the pro-2
group. In either representation,
\[
 \operatorname{tr}(CX^n S)\equiv
          \operatorname{tr}(CX^n)+Lw \pmod{2^{r+13}} .          \tag{5}
\]
To see this, \(X^2=tX-DI\equiv I\bmod4\) and repeated squaring
gives \(X^n\equiv I\bmod2^{12}\), with lower left entry divisible
by \(2^{12}\kappa\) by the same recurrence or squaring. Its diagonal
difference \(s b_n\) is divisible by \(2^{13}\). Thus multiplying
that difference by \(x-1\) in (4) gives valuation at least \(r+14\).
The terms with \(P,Q\) have valuation at least \(12+r+1\).
The factor on \(Lw\) is \(\operatorname{tr}(X^n)/2\equiv1\bmod2^{11}\).
This gives (5) with precisely the precision needed in each case.

Let \(U_p=(p+1)/2^{13}\). The first term of (5) is a constant
multiple of \(2^{13}U_p\) modulo \(2^{24}\) in each representation.
Indeed if \(n=2^{11}m\), expand \(X^n\) to first order in
\(X^{2^{11}}-I\), of valuation at least 12. The trace against \(C\)
has no constant term. Likewise \(1-3^n\equiv m(1-3^{2^{11}})
\bmod2^{26}\), with the latter linear coefficient of valuation
exactly 13. Both statements follow for \(m\in\mathbb Z_2\) by
continuity. Also \(1+p^3\equiv3(p+1)\bmod2^{26}\).

Now \(T_p=\operatorname{tr}_\Delta(cX^n S)\) and
\(v_p=(1+p^3+7\operatorname{tr}_h(cX^n S))/2^{11}\) by (2).
For these primes the notation \(v_p=g_p/16\) is still integral,
also clear from (5). By (5) and B3 we have
\[
 \begin{aligned}
 T_p/2^{13}&\equiv A_0 U_p+2B_0 w_\Delta\pmod{512},\\
 v_p&\equiv A_1 U_p+B_1 w_h\pmod{256},
 \end{aligned}
\]
for fixed 2-adic constants with \(B_0,B_1\) odd. Indeed they are
\(L_\Delta/2^{14}\) and \(7L_h/2^{11}\). Elimination gives fixed
\(A_*,B_*\) with
\[
               T_p/2^{13}\equiv A_* U_p+2B_* v_p\pmod{512}.      \tag{6}
\]
Thus two evaluations determine all the necessary constants. The
[checker](check_lehmer_branch_precision.cpp) gives

| \(p\) | \(U_p\) | \(g_p\bmod4096\) | \(T_p/2^{13}\bmod512\) |
|---:|---:|---:|---:|
| 8191 | 1 | 0 | 75 |
| 73727 | 9 | 2064 | 245 |

It follows that \(A_*\equiv75\bmod512\), and
\(129B_*\equiv(245-9\cdot75)/2\equiv41\bmod256\), so
\(B_*\equiv169\bmod256\). Returning to \(p\equiv-1\bmod2^{14}\)
and dividing (6) by two proves (1).

For an example beyond D2, take
\(p=407568383=36\cdot691\cdot2^{14}-1\).
Here \(g_p\equiv192\bmod4096\), hence \(v_p\equiv12\bmod256\).
The residue on the right of (1) is
\[
                    75\cdot24876+169\cdot12\equiv208\bmod256 .
\]
Its first three bits vanish, so D2 passes this prime. Now
\(v_2(T_p)=18\), which rules out exact cancellation.

## Separating the two traces at the next bit

The following construction proves B2. When comparing the two rings
\(\mathcal A\), we always compare the four coordinates, not entries
of the original matrices.

**Lemma B4 (Separate variation).**
One can prescribe either component of a joint element of \(H\)
to be exactly \(I\) and obtain in the other component
\[
                        I+256 R\bmod512\mathcal A .              \tag{7}
\]

First take the joint word
\[
             N=[J_1,J_2]\,[J_1,J_3],\qquad [A,B]=ABA^{-1}B^{-1}.
\]
In each component \(J_1J_j-J_jJ_1=2z_j R\), so
\[
 [J_1,J_j]\equiv I+2z_j x_1 x_j R\bmod512\mathcal A .
\]
Indeed multiply the difference on the right by
\(J_1^{-1}J_j^{-1}\). The factor 2 allows working modulo 256
after \(R\), where all nonscalar terms in the two inverse factors
are killed. For \(j=2\), \(z_2=1\), \(x_2\equiv1\bmod256\)
on both sides, and \(x_1\) differs by 128 modulo 256. For \(j=3\),
\(z_3=\alpha-1\) agrees modulo 512, and \(x_1x_3\equiv1\bmod256\)
on both sides. Since \(z_3\) is odd, both components of \(N\) equal
\(I\) modulo \(4\mathcal A\), and their coordinate difference is
exactly \(256R\) modulo \(512\mathcal A\).

We now correct one chosen component to the identity without changing
this difference. For \(j\ge2,\ i=1,2\) we have
\[
           J_i^{2^j}\equiv I+2^j P_i\bmod 2^{j+1}\mathcal A,
\]
and the two components of each such power agree modulo 512.
For the starting fourth power use
\[
 J_i^4=(1+8x_i^2(x_i^2-1))I+4x_i(2x_i^2-1)P_i .
\]
Here \(x_i-1\) is divisible by 128 and \(P_i\) agrees modulo
512. Squaring proves the assertions inductively. For the agreement
note that products of elements congruent to \(I\) modulo four
can use either multiplication table modulo 512. The tables differ
by multiples of 256 only on products of nonscalar basis elements.

Suppose the chosen component is \(I\) modulo \(2^j\mathcal A\),
\(j\ge2\). Its scalar coordinate is already one modulo \(2^{j+1}\).
Indeed it has determinant one, so \(x^2-1\) is divisible by
\(2^{2j+8}\) by the multiplication table, and \(v_2(x+1)=1\).
Correct the \(P,Q\) coordinates modulo \(2^{j+1}\) by right
multiplication by the respective powers above as needed.
For the \(R\) coordinate use \([J_1,J_2]^{2^{j-1}}\), whose leading term is
\(I+2^j R\bmod 2^{j+1}\mathcal A\). This last correction requires
care at \(j=2\). Although the commutator itself differs by \(256R\)
between the components, its square agrees modulo 512. Indeed
the displayed commutator formula has no other nonscalar term
modulo 512 and \(R^2\equiv0\bmod256\). Its square is \(I+4R\)
modulo eight. Subsequent squaring preserves both assertions.

All the corrections thus agree across the rings modulo 512, and
are the identity modulo four. Multiplying by them preserves the
difference \(256R\) because \(256R\) times a multiple of four is
zero modulo 512. The successive products converge in both rings,
and \(H\) is closed. Their limit proves (7).

### Counting in finite quotients

Let \(N_*\) be one of the elements just constructed. In the varying
component, for \(j\ge0\),
\[
 N_*^{2^j}=I+2^{8+j}(R+2E_j),\qquad E_j\in\mathcal A .
\]
Take any \(\sigma=c X^n S\) with \(\chi(\sigma)\equiv-1\bmod2^{14}\).
The same estimates as in (5) show that
\(\operatorname{tr}(CX^n S E)\in L\mathbb Z_2\) for every
\(E\in\mathcal A\). Here the stronger cyclotomic condition gives
\(n\in2^{12}\mathbb Z_2\), so the diagonal difference of \(X^n\)
is divisible by \(2^{14}\), sufficient even for an arbitrary scalar
coordinate of \(SE\). Also
\[
 \operatorname{tr}(CX^n S R)=L\,\operatorname{tr}(X^n S)/2
                              \in L\mathbb Z_2^\times .
\]
In fact \(S\) has scalar coordinate one modulo four and \(X^n\)
is the identity modulo \(2^{13}\) in matrix entries.
Thus right multiplication by \(N_*^{2^j}\) changes the trace by
an element of valuation exactly \(r+5+8+j\), keeping both the
other trace and \(\chi\) fixed.

In the discriminant component this changes \(t\) by valuation
\(8+j\), and in the weight-four component it changes \(v\) by
valuation \(8+j\), using (2) with the odd multiplier 7. Here the
functions on the indicated part of the joint image are
\[
 t(\sigma)=\operatorname{tr}_\Delta(\sigma)/2^{14},\qquad
 v(\sigma)=(1+\chi(\sigma)^3+7\operatorname{tr}_h(\sigma))/2^{11}.
\]
Both are integral by the preceding calculation and agree with
\(t_p,v_p\) at arithmetic Frobenius.

To count the initial pairs modulo 256 directly, let \(W=J_1J_2J_3\).
In \(\mathcal A/2\mathcal A\) its value is
\[
                  (I+P)(I+Q)(I+P+Q)=I+R .
\]
In fact \((W-I)^2\in4\mathcal A\), since the three mixed
anticommutators of \(P,Q,R\) vanish modulo four, all three squares
vanish there and the scalar coefficient of \(W-I\) is even.
It follows by squaring, starting with this special first step, that
\[
                   W^{2^j}\equiv I+2^jR\bmod2^{j+1}\mathcal A
                   \quad (j\ge0).
\]
By the trace calculation above, right multiplication changes \(t\)
by an element of exact valuation \(j\), with \(\chi\) fixed.

Use a finite quotient retaining the two matrices and \(\chi\)
modulo \(2^N\) with \(N\ge\max(b,14+k)\). Fix the cyclotomic
residue modulo \(2^b\). The powers of \(W\) pair the two lifts at
each of the first eight steps for \(t\). Hence all 256 residues
of \(t\) occur equally often. The proof of (1) applies to each group
element in this fibre with \(p\) replaced by \(\chi\), since (5)
and the elimination use only the matrices and \(\chi\). Thus each
residue determines \(v\bmod256\) because 169 is odd. At each
subsequent step, right multiplication by the two elements from
(7) raised to the indicated powers separately toggles
the next bit of each coordinate, preserving all earlier bits.
These are bijections on the finite quotient. Therefore the four
lifts of each pair have equal sizes. The sets defined by trace and
cyclotomic residues are conjugacy invariant, even though the
bijections need not be.

An odd modulus causes no correlation. As in D3 the finite joint
image field is unramified outside two and is a 2-extension, hence
is disjoint from the odd cyclotomic field. A nontrivial intersection
would contain a quadratic field unramified at every finite prime.
Apply Chebotarev to the compositum. The \(256\cdot4^{k-8}\) allowed
pairs have equal relative density, proving B2.

## Evidence and remaining obstruction

Run the exact checker from the repository root with a C++17 compiler.
Internal runs used GCC 13.3.0 and Clang 18.1.3, the latter with the
undefined behaviour sanitizer.

~~~sh
mkdir -p .scratch
g++ -std=c++17 -O3 -Wall -Wextra -pedantic research/arithmetic/check_lehmer_branch_precision.cpp -o .scratch/check_lehmer_branch_precision
.scratch/check_lehmer_branch_precision
~~~

For the calibration it uses D2, (8) in the form
\(T_p=1+p^{11}-176896[q^p]f^3\). The coefficient of \(q^n\) in
\(f\) is the sum of \(d^3\) over divisors with \(n/d\) odd.
The checker visits precisely the odd multiples of each \(d<p\)
and sums over positive nondecreasing triples of total \(p\),
with multiplicities \(1,3,6\) for three equal, two equal and
distinct entries. For example the coefficient at seven is 11178
by the four partitions in D2. Unsigned 32-bit reduction retains
all 22 bits needed here.

For \(p=8n-1\) the terms of \(g_p\) correspond to
\(b=2i+1,\ a=8(n-1-i)+3,\ 0\le i<n\). For each odd divisor \(d<p\)
visit indices starting at \(\lfloor d/2\rfloor\) or
\(\lfloor d(3d\bmod8)/8\rfloor\) respectively, with step \(d\).
Indeed the complementary divisor in the second array must be
\(3d\bmod8\). The arrays store the low 16 bits and the sum of
products needs only 12. Indices use 64-bit arithmetic, and the
largest case uses about 204 MB for the two arrays. The checker
compares with direct pair sums through 255 in the relevant residue
class, verifies (2) through eight, checks the twelve projected
weight-twelve rows through 96, and checks primality
of the three displayed inputs by trial division. The two rows for
(6) determine constants in an unrestricted identity. The third
prime is an illustration only. The group calculations and the
geometric interpretation are written arguments requiring independent
review.

**Open question (next geometric information).**
On the progression of B1, a zero requires
\(75u_p+169v_p\equiv0\bmod256\). Can another statistic of the maps
inside an exceptional direction distinguish the first bit beyond
this congruence and continue to unbounded precision? B2 precludes
doing so from any finite dyadic refinements of \(p,K_p\) alone,
even with arbitrary fixed odd congruences on \(p\). It does not
preclude an exact argument using sizes or additional data of the
maps. Lehmer nonvanishing remains open.
