# Semistable component groups and local three-torsion tests

The candidate
\[
 C_*:\quad y^2=F(x)=\prod_{i=0}^3\bigl((x-i)^2-5^{3(i+1)}\bigr)       \tag{1}
\]
has split semistable reduction at 5. Its four stable edge thicknesses are
\((3,6,9,12)\), its geometric and rational Néron component groups both
have invariant factors \((3,3,150)\), and
\[
       J_*(\mathbb Q_5)[3^\infty]=J_*(\mathbb Q_5)[3]\simeq(C_3)^3.
                                                                    \tag{2}
\]
The lifting in (2) is proved below; it does not follow from the Smith
form alone. Nevertheless
\[
                         J_*(\mathbb Q)[3]=0,                       \tag{3}
\]
as shown by good reduction at 13. Thus (1) is a useful exact local test
case, but cannot provide the requested global rational three-rank-three
construction. LC1–LC5 below comprise the local result HG20. The broader
geometrically simple exact [3,3,3] construction remains open.

The semistable graph, generalized Jacobian, component-group and local
lifting machinery used here is classical. The contribution of this note
is the explicit calculation for (1) and the resulting local rejection
test. It supplies no global existence theorem and makes no claim of
historical priority for the example, the test or the underlying theory.

## LC1. A stable model and its completed node equations

Work over \(R=\mathbb Z_5\), with \(K=\mathbb Q_5\). More generally,
write \(n_i=3(i+1)\). The roots belonging to different factors in (1)
have different residues \(i\in\mathbb F_5\); each factor has distinct
roots in characteristic zero. Thus \(F\) is squarefree of degree eight,
and the generic curve is smooth of genus three.

Take the double cover of \(\mathbb P^1_R\) associated to the line bundle
\(\mathcal O(4)\) and the binary octic homogenizing \(F\). Explicit
charts are
\[
 y^2=F(x),\qquad
 w^2=\prod_{i=0}^3\bigl((1-iz)^2-5^{n_i}z^2\bigr),\quad
 z=1/x,\quad w=y/x^4.                                                \tag{4}
\]
This is a finite flat double cover of \(\mathbb P^1_R\), hence proper
and flat over \(R\). If \(P(x)=x(x-1)(x-2)(x-3)\), its special fibre is
\[
                            y^2=P(x)^2.
\]
It consists of two copies of \(\mathbb P^1_{\mathbb F_5}\), given by
\(y=P(x)\) and \(y=-P(x)\), meeting at the four points \(x=i,y=0\).
Each node has two \(\mathbb F_5\)-rational branches. In the infinity
chart the two points \(z=0,w=\pm1\) are smooth and distinct, so there is
no fifth intersection at infinity. Each rational component has four
nodes, so the model is stable.

At the node \(x=i\), put \(z=x-i\) and
\[
 h_i(z)=\prod_{j\ne i}\bigl((i+z-j)^2-5^{n_j}\bigr).
\]
The constant term of \(h_i\) is a unit with square residue
\(\prod_{j\ne i}(i-j)^2\). Since 2 is a unit, Hensel's lemma in the
complete local ring \(\mathbb Z_5[[z]]\) supplies a unit \(s_i(z)\) with
\(s_i^2=h_i\). Replacing \(y\) by \(y'=y/s_i(z)\), then setting
\(u=y'-z\), \(v=y'+z\), gives the exact completed equation
\[
                             uv=-5^{n_i}.                           \tag{5}
\]
The coordinate change is invertible because \(s_i\) and 2 are units.
In particular, the thicknesses are \(n_i\), not \(n_i/2\). The latter
numbers are the distances between the two roots in their respective
quadratic branch factors; they are not the lengths in the regular dual
graph. Half-integral branch distances at \(i=0,2\) do not obstruct this
semistable model over \(\mathbb Q_5\).

For clarity, (5) also gives an explicit regular semistable resolution.
Absorb its sign in \(v\), and consider \(uv=\pi^n\). Blow up
\((u,\pi)\). On one chart \(u=\pi u_1\), the strict transform is
\(u_1v=\pi^{n-1}\); on the other chart \(\pi=u\pi_1\), it has
\(v=u^{n-1}\pi_1^n\) and the regular semistable base equation
\(u\pi_1=\pi\). Iterating resolves the first chart. A node of thickness
\(n\) is replaced by a chain of \(n\) ordinary edges with \(n-1\)
intermediate rational components, all of multiplicity one. The
construction is over \(R\); all components, nodes and branches remain
\(\mathbb F_5\)-rational.

Consequently the stable dual graph has two vertices joined by four
edges of lengths \(3,6,9,12\). The regular dual graph has
\(2+\sum_i(n_i-1)=28\) vertices and \(\sum_i n_i=30\) ordinary edges.
Its first Betti number is three.

## LC2. The component group and Frobenius action

Orient the four stable edges from one vertex to the other, and write
\(e_1,e_2,e_3,e_4\) for their oriented chains. A cycle basis is
\(\gamma_i=e_i-e_4\), \(1\le i\le3\). The integral length pairing is
\[
 M=\operatorname{diag}(3,6,9)+12\mathbf1\mathbf1^{\mathsf T}
   =\begin{pmatrix}15&12&12\\12&18&12\\12&12&21\end{pmatrix}.         \tag{6}
\]
The semistable Jacobian component-group theorem identifies the geometric
component group with the cokernel of this pairing. Its exact Smith form
is
\[
                       \operatorname{SNF}(M)=\operatorname{diag}(3,3,150).
                                                                    \tag{7}
\]
The checker supplies integer unimodular left and right matrices whose
product with \(M\) is (7). It also independently computes the same
nontrivial Smith factors from the reduced Laplacian of the full
28-vertex regular graph.

Frobenius fixes both stable components and each oriented edge, and it
fixes every component and incidence in the resolved chains. Its action
on the cycle lattice and its cokernel is therefore trivial. Thus both
the geometric group \(\Phi(\overline{\mathbb F}_5)\) and the rational
group \(\Phi(\mathbb F_5)\) are
\[
                              C_3\times C_3\times C_{150}.
\]
The Tamagawa number is 1350. The whole component group has exponent
150; its **three-primary subgroup** has order 27 and exponent three:
\[
                  \Phi(\mathbb F_5)[3^\infty]=\Phi(\mathbb F_5)[3]
                              \simeq(C_3)^3.                        \tag{8}
\]
These are component-group statements. Neither (6) nor (7) by itself
computes \(J_*(\mathbb Q_5)[3]\).

## LC3. When components lift to actual local torsion

Here is the lifting step in a reusable form. Let \(A/K\) be an abelian
variety over a complete discretely valued field with finite residue
field \(k\) of characteristic \(p\), and let \(\ell\ne p\) be prime.
Let \(\mathcal A\) be its Néron model, \(G=\mathcal A_k^0\), and
\(\Phi=\mathcal A_k/G\). Write
\[
 A_0(K)=\{P\in A(K):\bar P\in G(k)\},\qquad
 A_1(K)=\ker(A_0(K)\longrightarrow G(k)).
\]
Smooth lifting over the complete DVR and Lang's theorem over the finite
field give exact sequences
\[
\begin{split}
0&\longrightarrow A_1(K)\longrightarrow A_0(K)
       \longrightarrow G(k)\longrightarrow0,\\
0&\longrightarrow A_0(K)\longrightarrow A(K)
       \longrightarrow\Phi(k)\longrightarrow0.                    \tag{9}
\end{split}
\]
For the second surjection, each rational component is a torsor under
the connected group \(G\), so it has a \(k\)-point; smooth lifting then
gives an \(R\)-point. In the split torus case used here this torsor
assertion also follows directly from Hilbert 90.

The group \(A_1(K)\) is the group of points of the formal completion
at the identity. Multiplication by \(\ell\) has invertible linear term
\(\ell I\), so Hensel's lemma makes it bijective on \(A_1(K)\).
Consequently, if \(\ell\nmid\#G(k)\), multiplication by \(\ell\) is
bijective on \(A_0(K)\) as well. For any \(c\in\Phi(k)[\ell^n]\),
choose a lift \(P\in A(K)\). Then \(\ell^nP\in A_0(K)\), so there is
a unique \(Q\in A_0(K)\) with \(\ell^nQ=\ell^nP\). The point \(P-Q\)
is \(\ell^n\)-torsion and maps to \(c\). Injectivity follows because
\(A_0(K)\) has no \(\ell\)-primary torsion. We have proved
\[
\boxed{\quad\ell\nmid\#G(k)\quad\Longrightarrow\quad
 A(K)[\ell^\infty]\xrightarrow{\sim}\Phi(k)[\ell^\infty].\quad}       \tag{10}
\]

For (1), the normalizations of all regular special-fibre components are
rational. The generalized-Jacobian sequence therefore identifies
\(G\) with the split torus \(\mathbb G_m^3\). Its group of rational
points has order \((5-1)^3=64\), prime to three. Apply (10) with
\(\ell=3\) and then (8). This proves (2), including that no rational
\(5\)-adic point has order 9. There is no unproved period or Kummer
lifting condition in this particular case.

Without the hypothesis in (10), the component group supplies only an
upper bound and a possible lifting obstruction. Applying the snake
lemma to multiplication by \(\ell\) in (9) gives
\[
0\longrightarrow G(k)[\ell]\longrightarrow A(K)[\ell]
 \longrightarrow\Phi(k)[\ell]
 \xrightarrow{\delta}G(k)/\ell G(k).                               \tag{11}
\]
The identifications on the ends use unique \(\ell\)-divisibility of
\(A_1(K)\). For a component class \(c\), the obstruction \(\delta(c)\)
is represented by \(\ell P\), where \(P\) is any lift of \(c\).
Thus \(\Phi[\ell]\) cannot generally be identified with actual local
torsion without checking this obstruction or a sufficient condition
such as (10).

## LC4. Rejection tests for a global rational three-rank-three search

Let \(r_3(B)=\dim_{\mathbb F_3}B[3]\) for an abelian group with finite
three-torsion. Every rational global three-torsion point remains a
local three-torsion point. The following are necessary tests for
\(r_3(J(\mathbb Q))=3\); passing them is not a construction.

1. **Good reduction.** At a good prime \(p\ne3\), reduction injects
   rational three-torsion into \(J(\mathbb F_p)\). In particular
   \(27\mid\#J(\mathbb F_p)\) is necessary. A valuation
   \(v_3(\#J(\mathbb F_p))<3\) rejects a candidate. The order condition
   is only an upper bound on rank: a cyclic factor of order 27 is not
   three independent directions.
2. **General semistable reduction.** Compute the special identity
   group \(G(\mathbb F_p)\) and the **Frobenius-fixed** component group
   \(\Phi(\mathbb F_p)\). Equation (11) gives
   \[
     r_3(J(\mathbb Q))\le r_3(J(\mathbb Q_p))
        \le r_3(G(\mathbb F_p))+r_3(\Phi(\mathbb F_p)).               \tag{12}
   \]
   If the last sum is less than three, reject. Geometric component
   rank can overestimate the rational component rank when Frobenius
   acts nontrivially. If \(3\nmid\#G(\mathbb F_p)\), (10) makes the
   local component-group test exact.
3. **Split totally degenerate banana graph.** Suppose a semistable
   genus-three curve has two rational genus-zero stable components
   joined by four split rational nodes of positive integer thicknesses
   \(n_1,n_2,n_3,n_4\). Suppose also \(p\equiv2\pmod3\).
   The identity group is \(\mathbb G_m^3\), the component action is
   trivial, and (10) applies. For
   \[
      M=\operatorname{diag}(n_1,n_2,n_3)+n_4\mathbf1\mathbf1^{\mathsf T},
   \]
   \[
      r_3(J(\mathbb Q_p))=\operatorname{corank}_{\mathbb F_3}(M\bmod3).
                                                                    \tag{13}
   \]
   This rank is three if and only if all four \(n_i\) are divisible by
   three: the off-diagonal entries force \(n_4\equiv0\), and the
   diagonal entries then force \(n_1,n_2,n_3\equiv0\). Consequently a
   global rational three-rank-three curve in this reduction class
   must have every thickness divisible by three.

For the last test the determinant is
\[
                   \det M=\sum_{i=1}^4\prod_{j\ne i}n_j.             \tag{14}
\]
When every \(n_i\) is divisible by three, the full local three-primary
group is exactly \((C_3)^3\) if and only if \(v_3(\det M)=3\).
Larger determinant valuation gives higher three-power local torsion;
it does not itself rule out an exact global subgroup \((C_3)^3\).
For (1), (14) equals \(1350=2\cdot3^3\cdot5^2\), giving the asserted
exponent-three local group.

## LC5. The local example has no global rational three-torsion

At 13, (1) has good reduction and Frobenius polynomial
\[
          P_{13}(X)=X^6-2X^5-X^4-4X^3-13X^2-338X+2197.
\]
Hence
\[
                         \#J_*(\mathbb F_{13})=P_{13}(1)=1840,
\]
which is prime to three. Direct point enumeration gives
\(\#C_*(\mathbb F_{13^n})=(12,164,2172)\) for \(n=1,2,3\), and
Newton identities independently reconstruct this polynomial. The two
points at infinity are included. Good reduction therefore proves
(3), indeed \(J_*(\mathbb Q)[3^\infty]=0\).

Thus the proposed degeneration does not fail because of semistability,
the graph pairing, Frobenius, or local torsion lifting. It fails the
global rational-torsion target at a different good prime. A successful
simple exact [3,3,3] construction must combine local conditions such as
(13) with actual global marked torsion identities, pass every relevant
good-reduction bound, establish geometric simplicity, and exclude all
additional full rational torsion. Component groups alone supply none
of these global existence or class-group conclusions.

## Primary statements, exact replay and assurance

The imported structural facts were checked in these retained sources:

- [Dokchitser–Dokchitser–Maistret–Morgan, arXiv:1808.02936v2](sources/dokchitser-dokchitser-maistret-morgan-local-hyperelliptic.pdf),
  Section 2.1, equations (2.4)–(2.8), and Section 2.2, equations
  (2.10)–(2.13), Lemmas 2.21–2.22, pages 15–20. For a semistable curve,
  these identify the torus character lattice with graph homology,
  including its pairing and Frobenius action, and identify the geometric
  component group with the cokernel of the length pairing. Those
  hypotheses are supplied by LC1; no general cluster semistability
  criterion is assumed for (1).
- [Bosch–Lütkebohmert–Raynaud, *Néron Models*, Section 9.2, Example 8](sources/bosch-lutkebohmert-raynaud-neron-models-jacobian-excerpt.pdf),
  pages 246–247, gives the generalized-Jacobian sequence for a
  semistable curve and the graph interpretation of its torus rank.
  Here all normalization Jacobians vanish and the graph action is
  trivial, giving the split torus used in LC3.
- [Müller–Reitsma, Section 1.1](sources/muller-reitsma-genus-three-torsion-2211.03372v4.pdf)
  gives the good-reduction torsion injection used in LC5. Only its
  prime-to-13 three-primary case is needed.

Run from the canonical repository root:

```sh
sage -python research/arithmetic/verify_genus_three_local_component_obstructions.py
```

The checker passed under SageMath 10.9, with exact arithmetic and no
random input. It pins the first two source PDFs, checks the generic and
special-fibre polynomial controls and the unit-square hypotheses for
(5), certifies both Smith presentations and the determinant, checks
all 81 length residue classes in (13), and independently point-counts
the good reduction at 13. The model construction, resolution, Néron
exact sequences and torsion lifting are the written arguments above;
finite arithmetic checks do not replace them. This is internal proof
and computation, not external review, independent external replay or
formal verification.
