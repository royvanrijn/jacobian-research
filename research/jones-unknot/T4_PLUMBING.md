# Seifert forms for a single Hopf plumbing

Let \(F\subset S^3\) be a connected oriented genus-one surface with
two boundary components \(L_1,L_2\) of linking number zero. Write
\(M_F=S^3\setminus\operatorname{int} N(F)\) for its cut-open exterior.
Suppose that

- the cokernel of a Seifert push \(H_1(F)\to H_1(M_F)\) is infinite cyclic,
- plumbing a Hopf annulus to \(F\) along a proper arc \(\beta\) joining
  \(L_1\) to \(L_2\) produces a surface \(S\) whose boundary knot has
  Alexander polynomial one.

All homology here has integral coefficients. Either Hopf sign suffices.
The proof uses no identification between the surfaces for two different
fillings.

**Conclusion.** Each \(L_i\), regarded as a suture in \(M_F\), represents
a primitive nonzero homology class. More precisely, for \(c=[L_1]\)
there is a basis \(c,a,b\) of \(H_1(F)\) with \(a,b\) supported off
\(\beta\) in which the Seifert matrix is
\[
 V=
 \begin{pmatrix}
 0&1&0\\
 1&0&y\\
 0&y-1&0
 \end{pmatrix},
 \qquad y\in\{0,1\}.
\]
The two push kernels have generators \(b+(1-y)c\) and \(b-yc\).
Their difference is \(c\), and precisely one has zero algebraic
intersection with the plumbing arc.

## Proof

Use \(V_{ij}=\operatorname{lk}(e_i^+,e_j)\). By Alexander duality,
linking identifies \(H_1(M_F)\) with the integral dual of \(H_1(F)\).
Thus the two pushes are given by the rows of \(V\) and \(V^{\mathsf T}\).
The second formula follows by moving the two curves together in the
normal direction before interchanging their order. The skew part of
\(V\) gives the intersection form up to sign.

Cutting \(F\) along \(\beta\) gives a once-punctured torus. Reattaching
the band adds one generator \(c\), which crosses the band once.
Choose a basis \(a,b\) of the torus with skew entry \(V_{ab}-V_{ba}=1\).
Since \(c\) lies in the radical of the intersection form, its row and
column agree. The entry \(V_{cc}\) is
\(-\operatorname{lk}(L_1,L_2)=0\), by pushing \(L_1\) off the whole
boundary of \(F\). A determinant-one basis change on the torus puts
the first row in the form \((0,m,0)\), \(m\geq 0\). Write
\[
 V=
 \begin{pmatrix}
 0&m&0\\
 m&x&y\\
 0&y-1&z
 \end{pmatrix},
 \qquad
 B=\begin{pmatrix}x&y\\y-1&z\end{pmatrix}.
\]

The Hopf core \(h\) extends this basis to \(H_1(S)\). Its diagonal
entry in the new matrix \(W\) is \(\epsilon=\pm1\). Of the two
off-diagonal blocks between the summands, one vanishes. Indeed, the
two surfaces lie on opposite sides of the plumbing sphere, meeting in
the plumbing square. On that square the positive normal points into
one of the two balls. Pushing the cycles of that summand into its open
ball separates them from the other summand. The other block is then
determined by the intersection form. The core crosses \(c\) once and
misses \(a,b\), so after orienting \(h\) the only nonzero mixed entry
is \(W_{ch}=1\) or \(W_{hc}=1\).

In particular the cokernel hypothesis can equivalently be checked for
\(S\). Integral row or column operations using the unit
\(W_{hh}=\epsilon\) remove the only mixed entry without changing
\(V\), so \(W\) has the same cokernel as \(V\). The same holds for
the transposes.

Set \(D_C(t)=\det(C-tC^{\mathsf T})\). The Seifert presentation of
the Alexander module gives \(D_W(t)=t^2\). Indeed, stacking copies of
the exterior cut along \(S\) gives the infinite cyclic cover, and
Mayer–Vietoris presents its first homology over \(\mathbb Z[t^{\pm1}]\)
by the difference of the two pushes, with one multiplied by \(t\).
The corresponding map on \(H_0\) is injective since both spaces are
connected and the map is \(1-t\). Thus \(D_W\) is a unit by the
Alexander hypothesis. The identities \(D_W(1)=1\) and
\(D_W(t)=t^4D_W(t^{-1})\) fix the unit as stated.

Expanding at the Hopf row and column in either case gives
\[
 t^2=\epsilon(1-t)D_V(t)+tD_B(t).
\]
At \(t=0\) we get \(\det V=-m^2z=0\). The first row and column
of \(V-tV^{\mathsf T}\) now show
\[
 D_V(t)=-m^2z(1-t)^3=0.
\]
It follows that \(D_B(t)=t\), hence \(xz-y(y-1)=0\).

If \(m=0\), the rank of \(V\) equals that of \(B\), which is one.
This contradicts the cokernel hypothesis. Therefore \(m>0\),
\(z=0\) and \(y\in\{0,1\}\). The gcd of the two-rowed minors of
\(V\) is now
\[
 \gcd(m^2,my,m(y-1))=m.
\]
Since the cokernel is torsion-free this gives **\(m=1\)**. In particular
the image of \(c\) on either side is primitive. The suture \(L_1\) is
homologous to either push of \(c\) through the boundary collar, and
\(L_2\) represents its negative.

Finally, replacing \(a\) by \(a+nb\) changes \(x\) by \(n(2y-1)\)
while leaving the other displayed entries unchanged. This allows
\(x=0\). The kernels follow by multiplying out the two push matrices,
and the arc assertion follows from \(\beta\) meeting only \(c\)
among these basis elements.

## Scope

Conversely, adjoining the Hopf row and column to this normal form gives
\(D_W(t)=t^2\) for either sign and for either choice of vanishing
block. The determinant and push cokernel alone therefore permit both
signs at the level of matrices. The restriction on the geometry of a
four-suture solid torus comes from requiring its reconstruction to
realize the primitive suture class.
