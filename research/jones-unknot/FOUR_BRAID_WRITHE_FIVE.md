# A tenth-root obstruction for four-braids of writhe 5 modulo 10

Let \(\beta\in B_4\) have knot closure \(K\), and let \(w\) be the exponent
sum in the standard generators. Write \(z=\exp(2\pi i/5)\). The
computer-assisted result here is

\[
      w\equiv5\pmod {10}\quad\Longrightarrow\quad V_K(-z)\ne 1.
\]

In particular \(V_K(t)\) cannot be identically 1. We normalize the unknot
to 1. The conclusion is unchanged by switching the mirror convention,
since the two evaluations are complex conjugate. There is no bound on
the braid word, and no hypothesis on its signs or on other polynomials.
The writhe restriction is on the given four-strand presentation.
The general Jones unknot question remains open in this project.

## Search family and prior results

[Korzun, Lanina and Sleptsov, §4.5, pp. 742–743](https://ems.press/content/serial-article-files/53933?nt=1)
propose searching at writhe five. In their positive-word search take
\(\Delta=\sigma_1\sigma_2\sigma_3\sigma_1\sigma_2\sigma_1\) and
\(\beta=b\Delta^{-2k}\) with \(b\) positive of length \(5+12k\).
[Correia, version 3, §2, Theorem 1](https://doi.org/10.5281/zenodo.24873758)
reports an exact exclusion for length 41 and \(k=3\). Our result
covers all \(k\ge0\) at once, since \(w=5+12k-12k=5\).
Neither exclusion at a fixed length nor any general detection claim
is an input to the proof.

The key to the search is to trade word length for a displacement bound.
At this root of unity the two-dimensional block is finite, whereas the
three-dimensional block preserves a form of signature \((2,1)\).
A unit Jones value forces an expanding eigenvalue in the latter block.
Moving an associated negative line near a fixed base point gives a
uniform bound after conjugation. We prove that the resulting finite
enumeration covers every candidate.

## A necessary trace equation

Put \(r=A_0^{-2}\), \(t=r^2=-z\), \(\delta=-r-r^{-1}\), where \(A_0\)
denotes the bracket variable. Set
\[
 d_2=\delta^2-1=t+1+t^{-1},\qquad
 d_4=\delta^4-3\delta^2+1=t^2+d_2+t^{-2}.
\]
Define \(M=M(\beta)\) using the respective matrices
\[
 A=\begin{pmatrix}z&1&0\\0&1&0\\0&0&1\end{pmatrix},\qquad
 B=\begin{pmatrix}1&0&0\\t&z&1\\0&0&1\end{pmatrix},\qquad
 C=\begin{pmatrix}1&0&0\\0&1&0\\0&t&z\end{pmatrix}.
\]
For \(N=N(\beta)\), replace \(C\) by \(A\) throughout and take the
upper left \(2\times2\) block. Both determinants are \(z^w\).

We use the identity
\[
 V_K(t)=\frac{(-r)^w}{\delta}
     \left(d_4+d_2\operatorname{tr}M+\operatorname{tr}N\right). \tag{1}
\]
Indeed, in [Kauffman's normalization, Theorem 2.8](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/kauffmanjones.pdf),
a positive generator acts by \(-r(I+rE_i)\), with \(E_i\) the cup-cap
diagram at \(i,i+1\). The inverse of the parenthesis is \(I+r^{-1}E_i\)
since \(E_i^2=\delta E_i\). Close diagrams with weight \(\delta\) per
circle, then divide by \(\delta\ne0\).

For this undivided closure functional the three blocks have trace
weights \(d_4,d_2,1\). On the scalar block \(E_i\) acts by zero. In
dimension three only row \(i\) is nonzero, with \(\delta\) on the
diagonal and 1 in the adjacent positions. In dimension two use the
same rule with \(3\) replaced by \(1\). Conjugating \(I+rE_i\) by
\(D^{-1}(\cdot)D\), where \(D=\operatorname{diag}(1,r^{-1},r^{-2})\)
truncated to the block size, gives the displayed matrices.

Here are details of the finite verification of the weights in
[check_trace](verify_fifth_geometry.py). Start with four vertical strands
and append each \(E_i\) on the right. When the bottom endpoints are paired
this produces a circle, otherwise join their old partners and pair the two
endpoints. This reaches 14 pairings, each with a representative of length
at most four. The checker verifies every right multiplication of each
representative in both matrix blocks, including the circle factor.
The entries have degree at most five in \(\delta\) and are tested at
\(0,\ldots,6\). The scalar rule holds since no nonempty product can
be vertical. For each representative of length \(l\), closing the pairing
and counting components gives the weighted trace at \(0,\ldots,4+l\),
more than its degree bound \(\max(4,2+l)\). These polynomial identities
extend by induction and linearity to every braid. As a control the word
\(\sigma_1\sigma_2\sigma_3\) gives the parenthesis \(t^{-1}+t^{-2}\)
and hence Jones value 1.

Since \(t^5=-1\), if \(w=5+10j\) and \(V_K(t)=1\) then
\[
 \det M=\det N=1,\qquad
 d_4+d_2\operatorname{tr}M+\operatorname{tr}N
 =(-1)^j(t^{-2}+t^{-3})=\pm(z^{-2}-z^{-3}). \tag{2}
\]
We test both signs and impose no permutation condition.

## Two embeddings and a finite stabilizer

Use \(R=\mathbb Z[z]\), complex conjugation denoted by a bar,
\(\sigma(z)=z^2\), and \(\phi=-(z^2+z^3)=(1+\sqrt5)/2\).
Let \(\Gamma=\langle A,B,C\rangle\) and \(G=\langle A,B\rangle\).
All three generators have order five and preserve the Hermitian form
\(H(x,y)=\bar x^T H y\) with matrix
\[
 H=\begin{pmatrix}
 1&-1/(1-z)&0\\
 z/(1-z)&1&-1/(1-z)\\
 0&z/(1-z)&1
 \end{pmatrix}.
\]
Its eigenvalues are \(1,1\pm\sqrt2/|1-z|\). Thus it has signature
\((2,1)\) and its image under \(\sigma\) is positive definite.
The leading two-dimensional restriction \(H_2\) has eigenvalues
\(1\pm1/|1-z|\), positive at both embeddings. It is preserved by \(N\).
Direct multiplication gives
\[
 v=(1+2z+2z^2+z^3,\ 2+2z+z^2,\ 1)^T,\qquad
 Hv=-\phi e_3,\quad Av=Bv=v.
\]
Write \(o=v/\sqrt\phi\), so \(H(o,o)=-1\) and
\(E=o^\perp=\operatorname{span}(e_1,e_2)\).

On negative lines represented by negative unit vectors define
\(D(x,y)=\operatorname{arcosh}|H(x,y)|\). The expression is invariant
under phases and isometries. Decomposing \(x\) along \(y\) leaves a
positive perpendicular component of length \(\sinh D(x,y)\), and
\(|H(x,y)|\ge1\) with equality exactly for the same line. Decomposing a
third vector along \(y\) too and using Cauchy–Schwarz bounds the absolute
inner product with \(x\) by the hyperbolic cosine of the sum of the two
distances. This proves the triangle inequality. Define the height
\[
 h(M)=\cosh D(o,Mo)=|(Mv)_3|.
\]

For \(a=\sum_{i=0}^3 a_i z^i\in R\) set \(a_4=0\). Summing over the four
nontrivial fifth roots gives
\[
 2(|a|^2+|\sigma a|^2)
 =5\sum_i a_i^2-\left(\sum_i a_i\right)^2
 =\sum_{i<j}(a_i-a_j)^2. \tag{3}
\]
Only finitely many \(M\in\Gamma\) have bounded height. Indeed \(Mo\)
ranges in a compact set of negative unit vectors by decomposition along
\(o\). The positive unit vectors \(Me_1,Me_2\) in its orthogonal
complement are bounded too. Otherwise a subsequence normalized in
Euclidean length gives a nonzero null vector perpendicular to a limiting
negative vector, which is impossible. These three images bound \(M\).
The second embedding is bounded by positive definiteness, so (3) bounds
all integer coefficients.

Let \(Z=\{z^i I\}\). We claim the stabilizer of the line of \(o\) in
\(\Gamma\) is \(K_0=ZG\). First \((ABC)^4=z^{-1}I\), so \(Z\subset\Gamma\).
If \(Mv=\alpha v\) then \(\alpha\in R\), \(|\alpha|=1\), and applying
\(\sigma\) to \(\alpha\bar\alpha=1\) gives \(|\sigma\alpha|=1\).
In (3) the sum is four. The coefficient range is at most one, since a
difference of two already contributes four with other positive terms.
The only split is one against four. Thus \(\alpha=\pm z^i\).
Modulo \(\pi=1-z\) the ring becomes \(\mathbb F_5\), and all three
matrices fix \(v\equiv(1,0,1)^T\). Hence \(\alpha\equiv1\) and the
positive sign is forced.

After scalar adjustment we have \(Mv=v\). Its restriction to \(E\)
determines \(M\) and has integral columns forming an \(H_2\)-frame
with Gram matrix \(H_2\). For any coordinate \(a\) of either column
the smallest eigenvalues give
\[
 |a|^2\le(1-1/|1-z|)^{-1}<6.7,\qquad
 |\sigma a|^2\le(1-1/|1-z^2|)^{-1}<2.11 .
\]
Thus (3) is below 18 and all coefficients lie in \([-4,4]\).
[check_stabilizer](verify_fifth_geometry.py) enumerates 161 possible
coordinates, 120 unit columns and 600 ordered frames with mutual product
\(-1/(1-z)\). Closing the identity under \(A,B\) gives 600 elements
fixing \(v\), exhausting the frames and proving the claim.

The folded block is determined by \(M\). Indeed, modulo \(\pi\) the
quotient by the fixed vector is given by
\((x,y,u)\mapsto(x-u,y)\). On it \(A,C\) induce the same upper triangular
matrix and \(B\) induces the lower triangular one, exactly the reduction
of \(N\). The folded group is the faithful restriction of \(G\) to \(E\).
Its determinant-one subgroup has order \(600/5=120\), and the
[orbit checker](jones_fifth_orbits.cpp) verifies that all 120 reductions
are distinct. A word with \(M=I\) therefore has \(N=I\), by its determinant
and reduction. This also handles two words with the same \(M\) by taking
their quotient. In particular \(z^k I\) in dimension three corresponds
to \(z^{-k}I\) in dimension two, since \((ABA)^4|_E=z I\).

## Moving negative lines toward the base point

First, among orbit points there is a gap
\[
             h(M)=1\quad\text{or}\quad h(M)\ge\phi^2>2. \tag{4}
\]
Indeed \(q=h(M)^2=\alpha\bar\alpha\), \(\alpha=(Mv)_3\), belongs to
\(R\cap\mathbb R=\mathbb Z[\phi]\) by comparing coefficients with the
conjugate. We have \(q\ge1\) and \(0\le\sigma q\le1\) by Cauchy–Schwarz
for the positive definite conjugate form applied to \(v,Mv\) at that
embedding. For \(q=a+b\phi<\phi^4=2+3\phi\),
\(b=(q-\sigma q)/\sqrt5\) lies in \(\{0,1,2,3\}\). The conjugate bounds
leave \(1,1+\phi,2+2\phi\), with \(b=3\) already reaching the cutoff.
But \(\alpha\equiv1\pmod\pi\) and \(\phi\equiv3\), excluding the latter
two values.

We next show that for either fixed \(\epsilon=\pm1\), every negative
unit \(y\) with \(h=\cosh D(o,y)\ge2\) satisfies
\[
     D(y,g C^\epsilon o)< D(y,o)
     \quad\text{for some }g\in G. \tag{5}
\]
Put \(c=\cosh D(o,C^\epsilon o)=\phi^2\), \(s=\sqrt{c^2-1}\).
Choose phases so \(y=h o+\sqrt{h^2-1}\,w_0\) and
\(C^\epsilon o\) is represented by \(c o+s u\), with \(w_0,u\) positive
unit vectors in \(E\).

The needed directions are finite. For \(g\in G\) compute
\(b=2|H(u,gu)|^2-1\).
[check_directions](verify_fifth_geometry.py) uses the unnormalized
projection \(C^\epsilon v-(C^\epsilon v)_3 v\), dividing squared products
by its squared self-product via cross multiplication. For each sign it
finds 50 occurrences of \(b=1\), 50 of \(b=-1\), and 500 with
\(5b^2=1\). Transitivity gives the same distribution from each orbit line.
To interpret this, send any positive unit \(p\in E\) to
\(\sqrt2(P_p-I/2)\), with \(P_p\) the orthogonal projection onto its line.
In an orthonormal basis for \(H_2\) this is a real unit vector in the
three-dimensional space of traceless Hermitian matrices with trace inner
product. The dot product for \(p,p'\) is \(2|H(p,p')|^2-1\).
Thus the orbit has \(600/50=12\) distinct points in six antipodal pairs.
Choose one unit vector \(n_i\) from each pair. The squared dot products
between distinct \(n_i\) are \(1/5\).

Here is a covering bound requiring only these pairwise products. The
six real symmetric matrices \(Q_i=n_i n_i^T\) have Gram matrix
\((4I+J)/5\), with \(J\) all ones. It is invertible, so they form a basis.
Taking inner products with the basis shows \(\sum Q_i=2I\). For any
real unit vector \(x\) put \(b_i=(n_i\cdot x)^2\). Then \(\sum b_i=2\),
and the inverse Gram matrix gives
\[
 1=\|xx^T\|^2=\tfrac54\sum b_i^2-\tfrac18(\sum b_i)^2,\qquad
 \max b_i\ \ge\ \frac{\sum b_i^2}{\sum b_i}=\tfrac35.
\]
Use the image of \(w_0\) for \(x\) and choose the better antipodal sign.
This gives a \(g\) with
\[
       |H(w_0,gu)|\ge\sqrt{(1+\sqrt{3/5})/2}>0.94.
\]
Also \((AB)^3\) fixes \(o\) and is \(t^3 I\) on \(E\), of order ten.
Multiplying \(g\) on the left by a suitable power puts the argument of
\(H(w_0,gu)\) within \(\pi/10\) of zero without moving the orbit line in
\(E\). Consequently
\[
 \frac{|H(y,g C^\epsilon o)|^2}{h^2}
 \le c^2+X^2-2cX\cos(\pi/10),\qquad
 X=s\sqrt{1-h^{-2}}\,|H(w_0,gu)| .
\]
For explicit rational bounds, \(2.618<c<2.619\), \(2.419<s<2.420\),
and \(\cos(\pi/10)=\sqrt{(5+\sqrt5)/8}>0.951\), by squaring.
Thus \(1.96\le X\le2.42\), since \(h\ge2\). The upper bound
\(2.619^2+X^2-2(2.618)(0.951)X\) is convex and at the two endpoints
is less than \(0.942\) and \(0.666\), respectively. This proves (5).

It follows that any negative line can be moved by \(\Gamma\) to
\(\cosh D(o,y)<2\). Apply the inverse of the neighbor in (5) repeatedly.
The distance decreases strictly and there are only finitely many
\(\gamma\) with \(D(o,\gamma y)\le D(o,y)\) for the initial \(y\).
Indeed the triangle inequality gives \(D(o,\gamma o)\le2D(o,y)\), and
bounded height gives finiteness.

## A uniform height bound after conjugation

Under (2), \(N\) is unitary for \(H_2\) with determinant one, so
\(\operatorname{tr}N\in[-2,2]\). We have \(0.381<d_2=2-\phi<0.382\),
\(|d_4|=|2-2\phi|<1.237\), and the right side is purely imaginary
of magnitude \(2\sin(\pi/5)\in(1.175,1.176)\). Thus
\[
 |\operatorname{Im}\operatorname{tr}M|>3,\qquad
 |\operatorname{tr}M|\le
 \frac{\sqrt{(2+1.237)^2+1.176^2}}{0.381}<9.05.
\]
The eigenvalues cannot all be on the unit circle. As \(M^{-1}\) is
similar to \(M^*\), they are \(\lambda,1/\bar\lambda,\eta\) where
\(\rho=|\lambda|>1\) and \(|\eta|=1\). In particular
\(\rho+\rho^{-1}\le|\operatorname{tr}M|+1<10.05\).

The eigenvectors for the first two eigenvalues are null by invariance.
Their mutual product is nonzero, since otherwise their span would be
totally isotropic of dimension two in signature \((2,1)\). Scale them
to have mutual product \(-1\). Their sum divided by \(\sqrt2\) is a
negative unit vector \(y\) with
\(\cosh D(y,My)=(\rho+\rho^{-1})/2\), so \(D(y,My)=\log\rho\).
Move \(y\) as above, conjugating \(M\) simultaneously. The folded block
is conjugated too, preserving (2). For this representative the triangle
inequality gives
\[
 h(M)\le \cosh(2\operatorname{arcosh}2+\log\rho)
 \le 7(\rho+\rho^{-1})<72. \tag{6}
\]
The second inequality uses \(\cosh(2\operatorname{arcosh}2)=7\) and
\(\sinh(2\operatorname{arcosh}2)<7\).

## Exhaustion of the bounded region

In [jones_fifth_orbits.cpp](jones_fifth_orbits.cpp) we enumerate
\(K_0\backslash\Gamma/K_0\) up to height 72. The key for \(M\) is the
\(K_0\)-orbit of \(Mv\). This is complete because the stabilizer of the
line is \(K_0\), acting on \(v\) by fifth roots. To get a canonical vector,
first minimize its nonzero third component lexicographically in the
coefficient basis \(1,z,z^2,z^3\) over the five scalars. This component
is fixed by \(G\). Then minimize the entire vector over \(G\).

Fix a sign \(\epsilon\). Start at the identity and from each retained
representative \(W\) form \(Wg C^\epsilon\) for \(g\in G\). Equal
vectors \(g C^\epsilon v\) require only one move, leaving 120. Keep
strict increases of height up to 72, queuing one representative per
new key. All keys in range are reached. Indeed height one gives just
the initial key. For any other \(M\), apply (4) and (5) to \(M^{-1}o\)
with sign \(-\epsilon\). The element \(L=M g C^{-\epsilon}\) has strictly
lower height, since
\[
  D(o,Lo)=D(M^{-1}o,g C^{-\epsilon}o)<D(M^{-1}o,o)=D(o,Mo).
\]
By induction in the finite region, \(L\) is in a visited double coset
\(K_0 W K_0\). Then \(M=L C^\epsilon g^{-1}\) is in a double coset of
\(Wg' C^\epsilon\) for some \(g'\in G\), since scalars commute.
This proves coverage in either search direction.

Finally every member of \(K_0 W K_0\) is conjugate to \(z^k Wg\)
for some \(g\in G\), by moving the left factor to the right.
If the determinant of \(Wg\) is \(z^m\) then \(3k+m\equiv0\bmod 5\)
fixes \(k\equiv3m\bmod 5\). The folded trace has the opposite scalar
factor. Test (2) exactly in \(R\). In the forward run we first reject
impossible imaginary parts using the reality of the folded trace.
The reverse run evaluates both blocks for every test and checks the
folded trace against the reduction table on every imaginary match.
The two runs compare their full sets of canonical vectors.

| Per direction | Count |
| --- | ---: |
| Strictly increasing moves in range before merging keys | 316,862 |
| Double cosets, including the identity | 45,545 |
| Determinant-one trace tests | 27,327,000 |
| Imaginary part matches | 129,536 |
| Full matches for either sign of (2) | 0 |

These are matrix tests, with possible repetition of traces. They count
neither braid words nor knot types. Equations (2) and (6) and the coverage
argument would place any counterexample in the last row. Its emptiness
proves the stated obstruction.

## Replay and scope

The only inputs are the constants and finite procedures in the two
linked source files. Python uses integer arithmetic. The C++ code uses
signed 64-bit arithmetic with overflow trapping in the replay below.
For \(a+b\phi\), sign comparisons use \(2a+b+b\sqrt5\), comparing squares
when the two terms have opposite signs. Height comparisons use squared
heights. No floating-point decisions enter the enumeration.

From the repository root on Ubuntu 24.04 x86-64, with Python 3.12.3 and
GCC 13.3.0, using only the standard libraries, run

~~~sh
mkdir -p .scratch/jones-hunt
python3 research/jones-unknot/verify_fifth_geometry.py
g++ -std=c++20 -O3 -Wall -Wextra -fsanitize=undefined -fno-sanitize-recover=all \
  research/jones-unknot/jones_fifth_orbits.cpp -o .scratch/jones-hunt/orbits
.scratch/jones-hunt/orbits
~~~

Internal replay gave 14 planar trace identities, the counts
\(161,120,600\) for the frame calculation, \(50,500,50\) for equal,
intermediate and antipodal directions for each sign, and the table above
in both directions. The two traversals share code. There has been no
independent replay, formal verification or external review of this
argument. Other writhe residues and other strand counts remain outside
the conclusion.
