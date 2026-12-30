# The exceptional sign is outside the four-strand Burau image

The [integral orbit test](FOUR_BRAID_ARC_RIGIDITY.md#an-integral-orbit-test-at-trace-minus-fourteen)
leaves a sign ambiguity at folded trace \(-14\). We resolve it by
comparing the same braid at two complex parameters. The fold is
visible at both, but the sign change gives incompatible powers of
the folded crossing. This argument needs no generic faithfulness.

Write braids also for their reduced Burau matrices. Put
\[
 L_0=A B^4 C B^{-4},\quad q=e_2,\quad c=t+t^{-1},\quad
 S=[q,(1,1,1)^t,(t,t-1,-1)^t],\quad
 \mathcal U(R)=S\operatorname{diag}(1,R)S^{-1}.
\]
On the last two coordinates use
\[
 Y=\operatorname{diag}(-t,1),\quad
 Z=\begin{pmatrix}1-c&-c(t-1)\\1-t^{-1}&c-1\end{pmatrix},\quad
 E=\operatorname{diag}(1,-1),\quad F=E Z Y Z E .
\]
Thus \(F^k=EZY^kZE\). Denote by \(T=x^{-1}Bx\) the half twist with
matrix \(\mathcal U(Y)\), where \(x=CA^{-1}\), and put
\(\Delta=(ACB)^2\). By the
[plane calculation](FOUR_BRAID_PELL.md#a-word-and-the-action-on-the-plane),
\(\mathcal U(-Z)\) is a scalar times \(\Delta\).
A plane scalar \((-t)^h I_2\) likewise lifts up to scalar to \(B^{-h}\).
All these lifts centralize \(B\).

**Image obstruction.** Let \(R\) be any word in \(Y,-Z,F\) and
\((-t)I_2\), allowing inverses. If
\[
                   M_R=\mathcal U(R)L_0\mathcal U(R)^{-1}
\]
is the matrix of a four-braid, the signed sum of exponents of \(F\)
in the word is divisible by 15. For
\(R=(-t)^h Y^a F^k Y^j\) one needs **\(45\mid k\)**.
These are necessary conditions. In particular neither sign
\(k=\pm1\) is possible, for any of the three integer parameters.
The scalar in the integral orbit problem has exactly the displayed
form, since it is a Laurent unit and \(R(-1)(1,1)^t=(1,1)^t\).

The example \(M_*\) has \((h,a,k,j)=(14,-35,1,0)\), so
\[
 M_*L_0^{-1}\notin\langle M(x),M(y)\rangle,\qquad y=BxB^{-1}.
\]
Indeed membership would give a braid. Conversely any realizing braid
would have writhe two by determinant and the model fold at \(-1\),
so would have the entire model fold by the
[central kernel calculation](FOUR_BRAID_UNKNOTTING_ONE.md#from-the-two-skein-values-to-the-folded-smoothing).
This gives membership by [(V3)](FOUR_BRAID_UNKNOTTING_ONE.md#lifting-matrix-relations).

There is a sharp limitation to the proposed finite tests. For this
same nonmember **every finite list of finite-field values and first
derivatives admits one common word**. The
[simultaneous finite image argument](FOUR_BRAID_FINITE_IMAGES.md)
proves this also for the two signs with arbitrary diagonal powers
after matching the fold. The word can depend on the list.

## Comparing the fold at even orders

Write \(N\) for the two-dimensional Burau representation after
folding \(C\mapsto A\). For \(d=10,18\), let
\(t_d=-\exp(2\pi i/d)\). At either parameter we have the following
implication for any two braids.
\[
 M(\beta)(t_d)=M(\gamma)(t_d)
 \ \Longrightarrow [N(\beta)(t_d)]=[N(\gamma)(t_d)]\quad\text{in }\mathrm{PGL}_2 .
\]
Indeed [Dlugie, Theorem 1.3, §5.1 and Remark 5.3](https://arxiv.org/pdf/2210.06561#page=2)
gives the kernel for \(n=4\), with \((d,j,\ell)=(10,5,5),(18,3,9)\).
The matrices in the proof of Lemma 3.2 agree with ours. The kernel
is generated normally by a \(d\)-th power of a generator, a \(j\)-th
power of a three-strand full twist, and an \(\ell\)-th power of the
four-strand full twist. The first folds to the identity at \(t_d\).
The second folds to a scalar since \(N((AB)^3)=t^3 I\), and the
last also folds to a scalar by centrality and surjectivity of the fold.
Only the containment in this normal subgroup is used.

At \(-1\) take the quotient \((v_1,v_2,v_3)\mapsto(v_1-v_3,v_2)\).
The generators act by their folds. Although \(S(-1)\) is singular,
\(\mathcal U(F)\) is Laurent integral by the
[sign calculation](FOUR_BRAID_ARC_RIGIDITY.md#a-matrix-obstruction).
More explicitly it specializes to
\[
 \begin{pmatrix}-34&0&35\\-49&1&49\\-35&0&36\end{pmatrix},
\]
so its quotient is \(N(B)^{49}\) there. The other three letters
have projective quotient powers \(1,0,-1\), respectively for
\(Y,-Z,(-t)I_2\), since \(N(T)=N(B)\) and \(\Delta\) folds to
the three-strand full twist.

At \(t_d\), \(Y^{d/2}=-E\). Hence \(\mathcal U(F)\) is now the
matrix of
\[
                T^{d/2}\Delta T\Delta^{-1}T^{-d/2},
\]
which folds to \(B\). Replace each letter by its lift at this
parameter. Scalar factors cancel in the conjugation, so this gives
an **exact** braid matrix for \(M_R(t_d)\). The model is conjugated
in the fold by \(B^{b-48m}\) if \(b\) is the total projective
quotient exponent at \(-1\) and \(m\) the exponent sum of \(F\).

Suppose a braid realizes \(M_R\) generically. At \(-1\) its fold
agrees projectively with \(B^b L_0 B^{-b}\) after folding. The
kernel of the three-braid map to \(\mathrm{PSL}_2(\mathbb Z)\)
is central, so this projective comparison persists at \(t_d\).
The two comparisons at \(t_d\) force \(N(B)^{48m}\) to centralize
\(N(L_0)\) projectively. If \(d\nmid48m\), this power has distinct
eigenlines, including \(\mathbb C e_2\). A projective commuting
matrix must preserve the lines individually unless the eigenvalue
ratio has order two. Here the order divides \(5\) or \(3\).
But \(N(L_0)_{12}=(t-1)/t^2\ne0\) there. Thus \(d\mid48m\)
for both orders, giving \(15\mid m\). Order ten alone settles
the original sign family.

## Two reflections at order nine

For the single block \(R=(-t)^hY^a F^k Y^j\) we can detect a
further factor of three. At this parameter the sign cannot be
absorbed using a half power of \(Y\). Instead, we exhibit a pair
of reflections that would generate an infinite subgroup of a compact
group inside a discrete projective image.

Set
\[
 \zeta=\exp(2\pi i/9),\qquad t=-\zeta,\qquad X=\zeta+\zeta^{-1}.
\]
The projective Burau image is discrete here.
[Dlugie, Corollary 1.2 and its proof](https://arxiv.org/pdf/2210.06561#page=9)
identifies the projectivized specialization with cone metric monodromy
for four equal curvatures \(k_*\) and one further curvature, with
\(-t=\exp(i(\pi-k_*))\). Take curvatures
\(2\pi(7,7,7,7,8)/18\). They lie in \((0,2\pi)\), sum to \(4\pi\),
and give exactly this \(\zeta\). The equal pairs have collision angle
\(\pi-k_*=2\pi/9\), the unequal pairs \(2\pi-(k_*+2\pi\cdot8/18)=2\pi/6\).
Thus the completion is a quotient of complex hyperbolic space by a
discrete group under [Thurston, Theorem 0.2](https://arxiv.org/pdf/math/9801088#page=3)
(also [appendix, entry 84](https://arxiv.org/pdf/math/9801088#page=39)).
The monodromy on the original locus is a subgroup of this group,
by restriction of the orbifold charts. See also
[Dlugie, §§4–5.1](https://arxiv.org/pdf/2210.06561#page=10).
We will use discreteness only at this embedding.

Use \(H=G/(1+t)\) from the
[adjugate argument](FOUR_BRAID_UNKNOTTING_ONE.md#the-integral-adjugate),
so \(S^*HS=\operatorname{diag}(1,1,-X)\).
Call a line a root line if it is in the braid orbit of
\(\mathbf C q\) at this specialization. All three coordinate
lines qualify since the generators are conjugate. For a unit
vector \(v\) on a root line the image contains the reflection
\[
                  R_v=I+(\zeta-1)vv^*H
\]
by conjugating \(B\). For two such vectors define
\[
       D(v,w)=(2-X)\big(|v^*Hw|^2-1\big),\qquad
       \operatorname{tr}(R_v R_w^{-1})=3+D(v,w).
\]
The trace follows by expanding the two projections.

Let \(\sigma\) be the field automorphism \(\zeta\mapsto\zeta^2\).
When \(v,w\) have coordinates in \(\mathbf Q(\zeta)\), the two signs
\[
                     D(v,w)<0<\sigma D(v,w)                         \tag{1}
\]
are impossible for root lines. Indeed the first inequality makes
the span positive definite. The reflections act unitarily on it
and fix the orthogonal line pointwise. Their projective group is
finite by compactness and discreteness. In particular a positive
power of the product is scalar, hence the identity by the fixed
line. Applying \(\sigma\) preserves this finite-order equation,
whereas the conjugate trace is real and greater than three,
impossible for a matrix with three roots of unity as eigenvalues.

### A finite certificate for all powers

Removing the left factors \((-t)^hY^a\) conjugates by a projective
braid. Thus a realization would make the line of
\[
                  p_{k,j}=\mathcal U(F^kY^j)L_0q
\]
a root line, since \(\mathcal U(F^kY^j)\) fixes \(q\). These vectors
have norm one. The inverse of the putative braid gives a second root
line, that of \(p_{k,j+2}\), since
\[
                    L_0^{-1}q=t^{-1}B^5 T^2 L_0q
\]
by multiplication and \(\mathcal U(F^kY^j)\) commutes with \(B\).
Both indices may be read modulo nine since \(Y^9=F^9=I\).

For the sign symmetry let \(J\) reverse the three coordinates and let
the bar denote complex conjugation. Then \(J\bar A J=C^{-1}\),
\(J\bar B J=B^{-1}\), \(J\bar C J=A^{-1}\), and \(Jq=q\).
Thus \(J\) followed by conjugation preserves the set of root lines.
Writing \(P=\operatorname{diag}(1,-1/t)\), multiplication gives
\[
 J\bar S=S\operatorname{diag}(1,P),\qquad
 P\bar ZP^{-1}=Z,\qquad J\overline{L_0q}=t^3BT^2L_0q .
\]
Since \(P\) commutes with \(E,Y\), we obtain
\(J\bar p_{k,j}=t^3 B p_{-k,2-j}\). Hence root lines at both
\((k,j),(k,j+2)\) imply root lines at \((-k,-j),(-k,2-j)\).
It suffices to exclude \(1\le k\le4\).

For a word \(W\) in the generators, test (1) with
\(v=e_i,\ w=Wp_{k,j}\). In the words below lowercase letters denote
inverses and the letters are multiplied in written order. Compute
in \(\mathbf Q[t]/(t^6-t^3+1)\) using
\[
   \eta=e_i^tG W p_{k,j},\qquad D=\eta\bar\eta-(2-X).
\]
For instance, take \(k=1,\ j=0,\ i=1\) and the word
\(W=\mathrm{BCaCBaaaBC}\). The row multiplication gives
\(\eta=-t^5+t^4+t^3-t+1\), hence \(D=13-X-5X^2\).
The full \(k=1\) calculation is short.

| \(W\) | \(i\) | \(j\) | \(D\) |
|---|---|---|---|
| BCaCBaaaBC | 1 | 0, 3 | \(13-X-5X^2\) |
| BCaCBaaaBC | 1 | 1, 2 | \(30-3X-11X^2\) |
| BCaCBaaaBC | 1 | 4, 8 | \(7-3X^2\) |
| CCCCba | 2 | 5 | \(2-X^2\) |

All have the signs (1). Indeed \(X\) is the root of
\(X^3-3X+1=0\) in \((1,2)\), so substitution and monotonicity give
\(1.53208<X<1.53209\), and \(0.347<\sigma X=X^2-2<0.348\).
The two unlisted indices 6 and 7 have \(j+2=8,0\) modulo nine.

The [exact certificate](verify_four_braid_image.py) gives the other
seven words and their quadratic expressions in \(X\) in
the table `WITNESSES`. The sets of indices giving (1) there are
\[
 \begin{array}{c|l}
 k & j\\ \hline
 2 & 0,1,2,5,6\\
 3 & 0,1,4,5,6\\
 4 & 0,1,2,3,6,7,8
 \end{array}
\]
For each row, these indices together with their translates by
\(-2\) cover every residue. Each expression is checked by reduction
of \(\eta\bar\eta-(2-X)\) and the same rational bounds. This rules
out all \(9\nmid k\). Together with the even orders it proves
\(45\mid k\).

## Limits and replay

For \(9\mid k\) this specialization has \(F^k=I\), and for
\(45\mid k\) both even-order fold comparisons also agree.
The tests leave realization for nonzero multiples of 45 undecided.
They give no classification of general integral plane isometries
and do not settle detection for all visible crossings.

From the repository root with Python 3.12.3 and SymPy 1.14.0 run

~~~sh
.venv/bin/python research/jones-unknot/verify_four_braid_image.py
~~~

The [checker](verify_four_braid_image.py) uses the
[Burau generators](verify_four_braid_bands.py). It verifies the
plane actions, quotient shear, specific conjugator, even-order lifts
and fold tests, the inverse and sign symmetries, the nine words
and the coverage of all 72 ordered residues with \(k\ne0\bmod 9\).
Internal replay passed. The discrete image and kernel implications
are mathematical inputs outside this calculation. No independent
replay, formal verification or external review is claimed.
