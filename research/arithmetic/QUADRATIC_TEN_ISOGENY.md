# A degree-ten quotient with 234,360 torsor classes of period ten

Let \(D=2740223761\), \(K=\mathbb Q(\sqrt D)\) and let \(E\) be
[Voznyy’s rational curve](QUADRATIC_TEN_TORSION_DESCENT.md). The point
\(U=(26776025444,33617521028775622778)\) has order ten. Quotienting
by its cyclic subgroup gives \(\pi:E\to A\), where
\[
 A:\quad y^2+xy=x^3+1354921745379146376662817020x
                    -37743478934941205796336870451739252269978 .
\]
This choice of subgroup matters. There is more than one subgroup
of order ten over \(K\).

**Theorem (The degree-ten quotient).**
Write \(X(J)=\Sha(J/K)\) and \(r=\operatorname{rank}E(K)\).
The two curves have the same \(L\)-function and rank. The following
statements do not require finiteness of any Tate–Shafarevich group.
\[
\begin{gathered}
 A(K)=\pi E(K),\qquad A(K)_{\rm tors}=C_2,\qquad
 \operatorname{Reg}_K A=10^r\operatorname{Reg}_K E,\\
 \operatorname{Sel}_{10}(A/K)\simeq C_2^{10}\oplus C_5^{11},\qquad
 \pi:X(E)\ \xrightarrow{\ \sim\ }\ 10X(A),\\
 X(A)[10]\simeq C_2^{9-r}\oplus C_5^{11-r}.
\end{gathered}
\]
The entire binary part here is fixed by conjugation. The dimensions
of the positive and negative eigenspaces at five are \(2\) and \(9-r\).
No class of exact period ten in this group is a restriction from
\(\Sha(A/\mathbb Q)\), even among the invariant classes.

The [rank bounds](QUADRATIC_TEN_TORSION_DESCENT.md#coranks-finite-levels-and-rational-points)
give \(4\le r\le5\). Consequently there are **at least 234,360**
everywhere locally soluble \(A\)-torsor classes of exact period ten
with no \(K\)-point. At rank five the count is exact, with **360**
fixed by conjugation. Indeed, the two counts are
\[
 (2^{9-r}-1)(5^{11-r}-1),\qquad (2^{9-r}-1)(5^2-1).
\]
These count torsors with their \(A\)-action up to equivariant
isomorphism. Forgetting the action gives **at least 117,180
pairwise nonisomorphic genus-one curves over \(K\)**, again exactly
that many at rank five. Indeed the only identifications are between
a class and its negative. Over \(\overline K\), choosing origins makes
a curve isomorphism a translation followed by an automorphism of
\(A\) fixing zero. The latter is \(\pm1\), since \(j(A)\) has
negative valuation at two by the table below, excluding \(0,1728\).
Thus the two translation cocycles differ by a sign and a coboundary.
Conversely reversing the action negates the class on the same curve.
No period-ten class equals its negative.

At rank five, \(X(A)[10]\simeq C_{10}^4\oplus C_5^2\).
Even without deciding the rank, the 64-Selmer group is
\[
 \operatorname{Sel}_{64}(A/K)\simeq C_{64}^{5}\oplus C_2^5.
\]
If \(X(E)\) is finite, then \(r=5\), \(X(A)\) is finite and
\[
                 \boxed{|X(A)|=250000\,|X(E)|.}
\]
The [finiteness input used in Volume III](HECKE_BSD.md#external-inputs-and-their-scope)
suffices. Five independent points on the given model also suffice
for the exact period counts, without a finiteness assumption.
The absolute order of \(X(E)\) is left undetermined.

The principle from [Volume V, §5](../../results/hecke-algebras-and-arithmetic-at-2/volume-v/multiquadratic.tex)
is to determine the image of multiplication by the degree using a map
and its adjoint. Here a single cyclic isogeny replaces the sum of
character maps. The decisive arithmetic fact is that **both forward
isogeny Selmer groups vanish**. The dual groups then measure exactly
the obstruction left by the points. The signed trace distinguishes
classes fixed over \(K\) from those descending from \(\mathbb Q\).

## The local ratios

For \(p=2,5\) write \(\phi_p:E\to B_p=E/\langle(10/p)U\rangle\)
and \(\psi_p=\widehat\phi_p\). For any isogeny \(f:J\to H\) put
\(S_f=\operatorname{Sel}_f(J/K)\). Our convention is
\[
 0\longrightarrow H(K)/fJ(K)\longrightarrow S_f
       \longrightarrow X(J)[f]\longrightarrow0 .
\]
The global ratio, in this convention, is
\[
 \frac{|S_f|}{|S_{\widehat f}|}
  =\frac{|J(K)[f]|}{|H(K)[\widehat f]|}
    \prod_v \frac{|H(K_v)/fJ(K_v)|}{|J(K_v)[f]|}.
\]
See [Bhargava–Klagsbrun–Lemke Oliver–Shnidman, Propositions 2.1 and 2.4](https://arxiv.org/pdf/1904.00116#page=5)
and the dimension formula in [Morgan–Paterson, Theorem 3.4](https://arxiv.org/pdf/2011.04374#page=7).
The finite local factor is the target-to-source Tamagawa ratio
when pullback preserves the minimal differential, as it does here.
The [checker](hecke-slice-profiles/replay/quadratic_ten_quotient.gp)
verifies both paths to \(A\), including the rational function identities,
the pullbacks and the degrees. The models are semistable, hence remain
minimal at the ramified places since \(c_4\) there is a unit.

Here are the valuations of the minimal discriminants over \(\mathbb Q\)
at every bad prime. All reductions are split multiplicative except in
the last row. The second column counts places of \(K\) per rational prime.

| Primes | Places | \(E\) | \(B_2\) | \(B_5\) | \(A\) |
|---|---:|---:|---:|---:|---:|
| \(2,3,5,7,23\) | 2 | 10 | 5 | 2 | 1 |
| \(11,17,233\) | 1 | 5 | 10 | 1 | 2 |
| \(61,1031\) | 1 | 1 | 2 | 5 | 10 |
| \(19,2039\) | 2 | 2 | 1 | 10 | 5 |

At ramified primes the two valuations in each ratio both double.
In the last row the primes split in \(K\) and the Tamagawa numbers
are \(2,1,2,1\), respectively. Thus the finite exponents for
\(\phi_2,\phi_5\) are \(-10+3+2-4=-9\) and \(-10-3+2=-11\).
At both real places the maps are onto. For degree two the target
has negative discriminant and is connected. For degree five use
that the cokernel is killed by five and the real component group
has order at most two. Each real factor is \(1/p\).
The dual kernels are \(\mu_p\), of orders two and one on \(K\)-points.
Consequently
\[
 \dim S_{\psi_2}-\dim S_{\phi_2}=11,\qquad
 \dim S_{\psi_5}-\dim S_{\phi_5}=12,
\]
with each dimension over the appropriate prime field.

## Vanishing at two

Use the translated model and \(B,C\) from
[the rational calculation](QUADRATIC_TEN_TORSION_DESCENT.md#the-rational-calculation).
There \(B_2\) has equation \(Y^2=X(X^2-2aX+C)\) with
\(a=99344702981329\), \(C=a^2-4B=1898432041^2 D\), \(B<0\).
The connecting map for \(\phi_2\) takes the square class of \(X\)
on \(B_2\), with exceptional values \(1,C\). Over \(\mathbb Q\) the
forward Selmer group is generated by \(D\). The dual Selmer group
has dimension four and consists entirely of point classes.

Take a representative \(z\in K^\times\) of a class in \(S_{\phi_2}\).
Its norm lies in the rational forward group, by compatibility of
corestriction with the connecting maps on local points. The class \(D\)
is impossible since \((D,D)_{11}=-1\). So \(N z=b^2\) for rational
\(b\ne0\), and \(z/b=u/\sigma u\) for some \(u\in K^\times\) by
Hilbert 90, where \(\sigma\) is conjugation. Thus \(z\) has rational
representative \(d=b/Nu\) modulo squares in \(K\).

At the real places \(d>0\). Away from \(C\), the valuation of \(X\)
is even whenever nonzero, directly by the equation. Since the ramified
primes are precisely \(L=\{11,17,61,233,1031\}\), we may take \(d\)
supported on \(L\). The odd primes \(3,5,7,19,23,2039\) all split,
so the same rational Legendre tests apply there. The matrix of rank
four leaves only \(1,D\). Both are squares in \(K\).
Hence \(S_{\phi_2}=0\) and \(\dim S_{\psi_2}=11\).

## Vanishing at five

The dual Selmer group \(S_{\psi_5}\) lies in \(K^\times/K^{\times5}\).
At good primes away from five the Kummer conditions are unramified
by good reduction and the étale isogeny on the integral models.
In particular valuations must be multiples of five. Above \(19,2039\)
the dual local ratio is one and there are no fifth roots of unity
except one, so the local images vanish. Above \(61,1031\) the dual
local ratio is \(1/5\) and there are five roots of unity of order
dividing five, so the images vanish there too. This leaves only
the thirteen places above
\[
                        2,3,5,7,23,11,17,233
\]
for valuations modulo five. The certified class group of \(K\)
is \(C_2^3\). Thus the ambient space of these classes has dimension
\(13+1=14\) by the \(S\)-unit theorem. Indeed the ideal outside the
thirteen places is a fifth power and its fifth root is principal
in the ring of \(S\)-integers, since the class group has no five-torsion.

The invariant part has dimension eight. An invariant class is a
power of its norm since two is invertible modulo five. It therefore
comes from the eight indicated rational primes, whose classes are
independent by valuations. The other six dimensions are anti-invariant.
At \(q=61,1031\) the residue field is \(\mathbb F_q\). The required
trivial unit classes give two independent conditions already on the
rational columns \(2,5\). Taking the power \((q-1)/5\) gives the rows
\((9,20)\) and \((264,660)\). Relative to the first entry as generator
in each row the exponent matrix is
\[
                     \begin{pmatrix}1&2\\1&4\end{pmatrix}.
\]
It is invertible modulo five. Thus \(\dim S_{\psi_5}\le12\).
The local ratio forces equality and \(S_{\phi_5}=0\), with dimensions
\(6,6\) in the two signs of \(S_{\psi_5}\).

## Points, torsors and the trace

The forward vanishings give \(B_p(K)=\phi_p E(K)\) and injectivity
of \(\phi_p\) on \(X(E)\). For the composite, \(A(K)/\pi E(K)\)
is killed by both two and five, by applying the dual of the last
arrow on each path and using the first arrow's surjectivity on points.
Similarly, any element in the kernel of \(\pi\) on \(X(E)\)
is killed by two and five. This proves surjectivity on points and
injectivity on the Tate–Shafarevich group. Isogenous curves have
isomorphic rational Tate modules, giving the same \(L\)-function.
The torsion quotient is \(E(K)_{\rm tors}/\langle U\rangle=C_2\).
A basis modulo torsion maps to a basis. The canonical height scales
by ten, by applying the degree-ten height estimate on the \(x\)-line
to successive doubles and passing to the limit. Taking determinants
gives the stated regulator.

The image criterion in [Fisher, Theorem 3.1(ii)](https://arxiv.org/pdf/1509.03234#page=6)
gives surjectivity of \(\widehat\pi:X(A)\to X(E)\) since its dual
has zero kernel. This criterion does not assume finiteness.
Hence \(10X(A)=\pi X(E)\). For each prime the other isogeny
\(B_p\to A\) has degree prime to \(p\) and so induces an isomorphism
on \(p\)-primary groups, by composition with its dual. Also
\(X(B_p)[p]=X(B_p)[\psi_p]\), by injectivity of \(\phi_p\). Thus
\[
 0\longrightarrow E(K)/pE(K)\longrightarrow S_{\psi_p}
       \longrightarrow X(A)[p]\longrightarrow0
\]
is exact, since \(\psi_p B_p(K)=pE(K)\). The point dimensions are
\(r+2,r+1\). This proves the claimed torsor dimensions. Adding
\(\dim A(K)/pA(K)\) gives the two dimensions \(10,11\) for the
ordinary prime Selmer groups, and the Chinese remainder theorem
gives the statement at ten.

At five the point dimensions by sign are \(4,r-3\) since the
rational curve has rank three and the five-torsion is rational.
At two the norm of every dual Selmer class belongs to the rational
dual group, exhausted by rational points. Thus \(1+\sigma\) acts
as zero on \(X(A)[2]\), so conjugation fixes every such class.
Yet \(\Sha(B_2/\mathbb Q)[\psi_2]=0\) by this same rational calculation,
and \(\Sha(E/\mathbb Q)[2]=0\). Applying \(\psi_2\) to a rational
class killed by two now gives \(\Sha(B_2/\mathbb Q)[2]=0\), hence
\(\Sha(A/\mathbb Q)[2]=0\) by the odd isogeny. Every rational
Tate–Shafarevich class has finite order, necessarily odd here. Its
restriction cannot have exact period ten.

## The full tower at two

The entire \(2^\infty\)-Selmer group of \(E/K\) is divisible of
corank five by the previous calculation. Thus \(X(E)[2^\infty]\)
is divisible, being a quotient. The identity \(10X(A)=\pi X(E)\)
shows that \(2X(A)[2^\infty]\) is divisible. In particular at rank
five \(X(A)[2^\infty]=X(A)[2]\).

For either possible rank, the \(2^\infty\)-Selmer group of \(A/K\)
has corank five by isogeny. Its finite summand is killed by two.
Indeed its quotient by the divisible group of point classes
\(A(K)\otimes\mathbb Q_2/\mathbb Z_2\) is \(X(A)[2^\infty]\), and
that exact sequence splits as abelian groups by injectivity of
divisible groups. The finite summand has dimension \(10-1-5=4\)
by the level-two dimension and the one torsion class, using
[the finite-level Kummer sequence](QUADRATIC_TEN_TORSION_DESCENT.md#coranks-finite-levels-and-rational-points).
For \(a\ge1\) this gives
\[
 0\longrightarrow C_2\longrightarrow\operatorname{Sel}_{2^a}(A/K)
   \longrightarrow C_{2^a}^{\,5}\oplus C_2^4\longrightarrow0 .
\]
The free summands over \(\mathbb Z/2^a\) lift directly. For the other
four choose lifts at level two and map them up by
\(A[2]\subset A[2^a]\). They still have order two and the same images
in the direct limit. This proves splitting at every level, including
64. These are assertions about abelian groups.

If \(X(E)\) is finite, then \(r=5\) by the corank calculation, and
multiplication by ten has finite image and kernel on \(X(A)\).
The ratio follows by counting them.

## The numerical balance

We can cross-check the local ratios in the same software.
Computing all local reductions directly over \(K\)
gives the Tamagawa products
\[
\begin{array}{c|rrrr}
 J&E&B_2&B_5&A\\ \hline
 \prod_{v\nmid\infty}c_v(J)&640000000000000&1250000000000&13107200&25600 .
\end{array}
\]
The two real period ratios are each \(1/10\), since the real quotient
is onto with ten points in the kernel and preserves the differential.
Their product cancels the change in inverse squared torsion orders.
With finiteness the remaining factors balance exactly,
\[
 \frac{\prod c_v(E)}{\prod c_v(A)}
 =25\,000\,000\,000
 =\underbrace{100\,000}_{\text{regulator ratio}}\,
  \underbrace{250\,000}_{\text{Tate–Shafarevich ratio}} .
\]
This check uses no leading-coefficient conjecture.

## Reproduction and scope

Run both commands from the repository root with PARI/GP 2.15.4.

~~~sh
gp -fq research/arithmetic/hecke-slice-profiles/replay/quadratic_ten_torsion.gp
gp -fq research/arithmetic/hecke-slice-profiles/replay/quadratic_ten_quotient.gp
~~~

Both end with **Finite checks passed.** The second uses full
`bnfcertify` on the real quadratic field. It checks the finite
isogeny and local data and the arithmetic of the counts. It does
not prove the global duality statements, enumerate torsor equations,
identify the high point or independently review the argument.
