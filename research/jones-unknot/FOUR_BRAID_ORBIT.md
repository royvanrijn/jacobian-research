# A marked apartment and finite separation of four-strand conjugates

Work upstairs in the [reduced Salter target](FOUR_BRAID_SALTER.md#the-two-conventions-and-the-integral-lift)
\(G_0=\Gamma'\) over \(\Lambda=\mathbb Z[t,t^{-1}]\). Write \(A,B,C\)
for the reduced generators in order. With \(\tau\) the projective plane
action at \(-1\) and \(\omega\) the determinant exponent, put
\[
 J_0=\ker(\tau,\omega),\quad x=CA^{-1},\quad y=BxB^{-1},\quad
 z=x^{-1}y,\quad L=\langle x,y\rangle=\langle x,z\rangle .
\]
Thus \(L\) is the image of the folding kernel \(K\) of \(B_4\to B_3\)
identifying \(C\) with \(A\). Use \({}^g x=gxg^{-1}\) and
\({}^H x=\{{}^h x:h\in H\}\). Closures without a superscript use
all finite quotients of \(G_0\), including on subgroups. The
[separability reduction](FOUR_BRAID_CONGRUENCE_KERNEL.md#reduction-of-full-separability)
gives \(L\le J_0\), \(B_0\cap J_0=L\) for the braid image \(B_0\),
and equivalence between separability of \(B_0\) and of \(L\).

**Theorem A (rigidity).** For every nonzero integer \(m\),
\[
 C_{G_0}(x^m)=\langle A,C,t^4I\rangle\cong\mathbb Z^3,\qquad
 C_{J_0}(x^m)=\langle x\rangle.
\]
Even the commensurator of \(\langle x\rangle\) in \(J_0\) equals
\(\langle x\rangle\). In particular closedness of \({}^L x\)
relative to \({}^{J_0}x\) suffices for braid separability.

**Theorem B (building criterion).** In the affine building at the
valuation \(t=\infty\), take the standard vertex \(o\) and join points
of \(J_0o\) at ambient edge distance two. The action on these vertices
is free. The four neighbours of \(o\) are
\[
                         x^{\pm1}o,\quad z^{\pm1}o .
\]
Write \(\mathscr A\) for the apartment of the ordered eigenframe of
\(x\), and \(\mathscr D\) for the component of \(o\) in this graph.
For every \(g\in J_0\),
\[
 \begin{split}
 g\mathscr A\cap J_0o&=\{gx^n o:n\in\mathbb Z\},\\
 {}^g x\in{}^L x
 &\ \Longleftrightarrow\ g\mathscr A\cap\mathscr D\ne\varnothing
 \ \Longleftrightarrow\ go\in\mathscr D
 \ \Longleftrightarrow\ g\in L .
 \end{split}                                                     \tag{1}
\]
The graph has a two-loop quotient. The criterion is a connectivity
statement. It gives no stopping bound for an unsuccessful search.

**Theorem C (finite orbit quotient).** There is an explicit finite
quotient of \(G_0\) in which the image of \({}^{J_0}x\) comprises
exactly \(5^7=78\,125\) orbits under the image of \(L\). Exactly
\(5^6=15\,625\) of these are attained already by conjugators in
\(J_0\) lying in the Laurent congruence closure of \(L\). Their
conjugates all belong to the orbit of the image of \(x\) under
the image of \(L\) in **every** finite Laurent reduction.
The quotient separates \({}^{D_*}x\) from \({}^L x\) for the
[exceptional commutator](FOUR_BRAID_SALTER.md#a-reflection-in-the-target)
\(D_*\). It works also modulo the centre.

The last result uses a finite quotient of the order-ten matrix group.
It detects conjugates where the two triangle comparisons on the
conjugates themselves are both trivial. It has no power to distinguish
conjugators specializing to the identity at order ten. In particular
the [remaining problem](FOUR_BRAID_CONGRUENCE_KERNEL.md#what-remains-open)
in (11), or (24) of the manuscript, is still open.

## Rigidity of the marked frame

Let \(q=-t\), \(v=(1,1+t,t)^T\). The ordered eigenframe is
\((\langle e_1\rangle,\langle v\rangle,\langle e_3\rangle)\), with
eigenvalues \(q^{-1},1,q\). These lines give a marked apartment at
infinity and determine \(x\) with its eigenvalues. They also distinguish
the eigenspaces of each \(x^m\) above. A commuting matrix acts on the
three vectors by Laurent units \(\alpha,\beta,\gamma\), since the
vectors have a unit coordinate and we can use both the matrix and its
inverse. Its second column is
\[
       \beta e_2+\frac{\beta-\alpha}{1+t}e_1+
                         t\frac{\beta-\gamma}{1+t}e_3.
\]
Thus the three units have the same specialization at \(-1\).
The [integral lift condition](FOUR_BRAID_SALTER.md#the-two-conventions-and-the-integral-lift)
fixes \(\eta=(1,1+t,1+t+t^2)^T\) modulo \((1+t)(1+t^2)\).
Since \(\eta(-1)=e_1+e_3\), the common value is \(1\).
Consequently the units are \(q^r,q^s,q^u\). Also
\(\eta(i)=v(i)\), so \(4\mid s\).
In the frame \(A,C\) are diagonal with \(q\) in the first and
last position respectively and ones elsewhere. This proves the
full centralizer claim in both directions, using \((ABC)^4=t^4 I\).

On the quotient plane with coordinates \((w_1-w_3,w_2)\) at
\(-1\), the shear in the second column is \(r+u-2s\). In \(J_0\),
\(r+s+u=0\), so the shear is \(-3s\). A projectively trivial
unipotent shear has zero parameter. Hence \(s=0,\ r=-u\).

An element commensurating \(\langle x\rangle\) must conjugate a
nonzero power to that power or its inverse by comparing spectra.
The braid \(\Delta=(ACB)^2\) interchanges \(A,C\) by conjugation
and has \(\tau(\Delta)=1,\ \omega(\Delta)=6\). Thus every inverter
lies in \(\langle A,C,t^4I\rangle\Delta\). Trivial \(\tau\) forces
the exponents of \(A,C\) to sum to zero, leaving determinant
exponent \(6\bmod12\). This excludes inversion in \(J_0\).

Finally \(J_0\) is closed by reduction of the plane action modulo
integers up to sign and detection of the exponent modulo every order.
For the latter use \((3,t^n-1)\) and quotient the determinant units
by sign. If \(g\in G_0\cap\overline L\), then \(g\in J_0\) and
\({}^g x\in\overline{{}^L x}\). Relative orbit closedness would give
\({}^g x={}^l x\) for \(l\in L\), hence \(l^{-1}g\in\langle x\rangle\).
This proves Theorem A.

### The topology on an orbit

Compactness gives the precise stronger condition tested by conjugacy,
\[
 {}^{J_0}x\cap\overline{{}^L x}={}^L x
 \quad\Longleftrightarrow\quad
 J_0\cap \overline L\, C_{\overline{J_0}}(x)=L.                  \tag{2}
\]
Indeed the image of \(\overline L\) by conjugation of \(x\) is exactly
the closed orbit on the left before intersection. This equality of
sets uses the ambient completion. Theorem A computes the **discrete**
centralizer. Replacing the completed one by
\(\overline{\langle x\rangle}\) would require a further argument.
Compare [Minasyan, Proposition 12.1](https://www.personal.soton.ac.uk/am4x07/rs/RAAG-conj_sep.pdf#page=45)
on the relative centralizer condition. No such condition is assumed.

## The graph at infinity

[Lee, §4](https://arxiv.org/pdf/2412.11853v2#page=18) studies the
building at infinity. Theorem 4.5 uses a simply transitive vertex
action in a larger unitary group. Definition 4.6 and Lemma 4.7 concern
the spanning complex of an enlarged subgroup with eleven neighbours
of type one. Simple connectivity of that complex is a hypothesis
in Theorem 1.5. Here we retain the integral \(J_0\)-orbit in the
original difference basis. All its vertices have the same type,
so we compute the first nonzero distance **within that orbit**.
We require neither simple connectivity nor generic faithfulness.

Put \(\pi=t^{-1}\), \(O=\mathbb Q[[\pi]]\), with field of fractions
\(\mathbb Q((\pi))\). Vertices are homothety classes of full
\(O\)-lattices, \(o=[O^3]\). Two are adjacent if representatives
satisfy \(\pi V\subsetneq W\subsetneq V\). For elementary divisor
exponents \(a\le b\le c\) of \(D\) the distance from \(o\) to \(Do\)
is \(c-a\). Indeed any path of length \(n\) gives nested representatives
between \(O^3\) and \(\pi^n O^3\). Conversely shift \(a\) to zero
by scaling. In a diagonal basis truncate the three exponents at
\(0,1,\ldots,c-a\) successively to realize the bound.

For \(D\in J_0\) the determinant is one. Its sign at \(-1\)
is positive because the radical is fixed and the quotient plane
action is symplectic. Thus \(a+b+c=0\) and distance at most two
allows only \((0,0,0)\) or \((-1,0,1)\). Equivalently both
\(D,D^{-1}\) have maximum Laurent exponent at most one by the
entry ideals. Since \(D^{-1}=G^{-1}D^*G\) for the form
\[
  G=\begin{pmatrix}1+t&-1&0\\-t&1+t&-1\\0&-t&1+t\end{pmatrix},
\]
and \(t^{-1}G\in\mathrm{GL}_3(O)\), these bounds say exactly that
the entries of \(D\) have support in \([-1,1]\).

### Exhausting the first neighbours

We give the complete finite enumeration for this support. The
[checker](verify_four_braid_orbit.py) uses the following three
constraints before testing full matrices.

1. At \(1\) the permutation belongs to \(V_4\), the identity and the
   double transpositions. Indeed modulo two it acts trivially on the
   quotient of the sum-zero space by the constant line, as follows
   from \(\tau=1\) at \(-1\). The three nonzero classes are the three
   partitions into two pairs. For a permutation \(p\) the \(j\)-th
   column \(w\) is the consecutive-difference expansion of
   \(e_{p(j)}-e_{p(j+1)}\).
2. At \(\zeta=e^{\pi i/3}\) a column is \(a+b\zeta\) with
   \(a,b\in\mathbb Z^3\). The Hermitian matrix \(G/(1+t)\) has
   diagonal ones and adjacent entries of modulus \(1/\sqrt3\).
   Its characteristic polynomial gives least eigenvalue
   \(1-\sqrt{2/3}\). Every column has form norm one, so
   \(\sum_j(a_j^2+a_j b_j+b_j^2)\le5\). Each integer coordinate
   is in \([-2,2]\) by completing the square. There are exactly
   1459 such pairs of vectors. Interpolation gives the column
   \[
        t^{-1}R+(w-R-U)+tU,\qquad U=w-a,\quad R=U-b .
   \]
3. At \(-1\) the quotient plane action must be \(\epsilon I\),
   \(\epsilon=\pm1\), with the same sign on every column. Test this
   and the Laurent norm \(1+t\) for each column.

There are two choices per column for each permutation and sign,
hence 64 triples. Test the three upper cross entries of the form
(the lower follow by \(G^*=t^{-1}G\)) and fixation of \(e_1+e_3\)
at \(-1\). Ten remain. Test determinant one and fixation of
\(\eta(i)\). These necessary conditions leave exactly
\(I,x,x^{-1},z,z^{-1}\). All five really belong to \(J_0\) by their
braid expressions. Only \(I\) has support in \([0,0]\), which also
proves trivial stabilizer of \(o\).

### The apartment and the generating graph

The matrix with columns \(e_1,t^{-1}v,e_3\) is invertible over \(O\),
so \(o\in\mathscr A\). In this basis \(x\) translates the diagonal
lattices by \((1,0,-1)\). Thus every vertex in the apartment moves
by distance two. If \(jo\in\mathscr A\) for \(j\in J_0\), then
\(j^{-1}xj\) is one of the four neighbours' labels. In the basis
\([e_1,e_2,e_1+e_3]\) at \(-1\) the lower translation rows of \(x,z\)
are respectively \((0,-1),(-1,0)\). Conjugating by \(j\) can only
multiply a translation row by a sign, since the quotient action is
\(\pm I\) and the radical is fixed. This excludes \(z^{\pm1}\).
Theorem A now gives \(j\in\langle x\rangle\). Translating proves the
first line of (1). In particular even forgetting the ordering of this
apartment introduces no additional stabilizer in \(J_0\).

Every graph edge from \(jo\) is a right step by \(x^{\pm1}\) or
\(z^{\pm1}\). Hence the components are the copies \(jLo\) of the
Cayley graph of \(L\) and \(\mathscr D=Lo\). This proves (1).
The quotient by left \(J_0\), or of the identity component by left
\(L\), is a bouquet with loops \(x,z\). The original \(y\) is the
path \(xz\). For a supplied word we can find a canonical representative
of its frame coset even without knowing relations in \(L\). Choose
the shortest word, then the lexicographically first in a fixed ordering.
Check competing words up to the supplied length by equality of the
conjugates as Laurent matrices. If one uses freeness of \(L\), this
simplifies to reduction followed by removing the terminal \(x\)-power.
That optional simplification would use the [generic faithfulness input
and the abstract kernel calculation](FOUR_BRAID_UNKNOTTING_ONE.md#lifting-matrix-relations).

There is an obstruction to seeking a linear search radius in word length.
Let \(s=AB^{-1}\), \(j_n=s^n x s^{-n}\). These are in \(L\) by
normality. Their building displacements are at most \(2n\,d(o,so)+2\).
Their rows at \(-1\) are
\[
             (0,-1)\begin{pmatrix}2&1\\1&1\end{pmatrix}^{-n}.
\]
The first coordinate grows in absolute value like
\(((3+\sqrt5)/2)^n\) by diagonalizing the matrix. Each graph step
changes this coordinate by at most one, and right multiplication
by \(x^k\) leaves it unchanged. Thus even the shortest path to
the translated apartment can have exponential length compared
with the displayed linear displacement bound.

### Finite covers and the remaining topology

For a finite-index normal subgroup \(V\) of \(J_0\) invariant under
\(S_0=\langle A,B\rangle\), quotient the graph by left \(V\).
One gets a finite covering graph of the bouquet, possibly disconnected.
The images of \(g\mathscr A\cap J_0o\) and \(\mathscr D\) meet
precisely when \(g\in VL\), since the former is the image of
\(g\langle x\rangle o\). The [ambient extension by a semidirect
product and a core](FOUR_BRAID_CONGRUENCE_KERNEL.md#what-remains-open)
shows these tests are induced by ambient finite quotients.
Conversely restrictions of ambient tests give such \(V\).
Consequently it is equivalent to separability to find a cover of
this kind keeping the two sets apart for each \(g\in U_0\setminus L_1\).
Here \(U_0=\ker(E,T_0)\), \(L_1=L\cap U_0\), as in (11).
An arbitrary finite cover of the bouquet supplies only permutations
for \(x,z\). The extension to \(J_0\) with \(S_0\)-invariance is the
missing requirement. Testing conjugation of the element \(x\) itself
can lose even more information, as in (2).

## A finite quotient controlling the centralizer

The idea is to test conjugates in a group one nilpotency class
deeper than the fold we want to detect. Although \(x\) folds to
one, the commutator with \(x^2\) remembers the first four levels
of a pure conjugator up to explicit twists.

Let \(P_n\) denote pure braids, \(\gamma_1 H=H\) and
\(\gamma_{r+1}H=[H,\gamma_r H]\). In the abstract braid groups write
\(Z=(AB)^3\) and \(\Omega=(ABC)^4\). Form
\[
 R_5=\langle\!\langle A^{10}, Z^5, \Omega^5\rangle\!\rangle_{B_4},
 \qquad
 Q_5=B_4/(R_5\,\gamma_6 P_4),\qquad N=\operatorname{im}(P_4\to Q_5).
                                                                    \tag{3}
\]
The three relators are fifth powers of full twists on two, three
and four strands. All are pure. The group \(N\) has class at most
five. Its abelianization is generated by six pair twists of order
dividing five. Hence every lower central layer is a finite
\(\mathbb F_5\)-space, since it is generated by multilinear brackets
of these classes. This proves finiteness of \(Q_5\), which has
permutation quotient \(S_4\).

By the [order-ten image theorem](FOUR_BRAID_SALTER.md#counting-the-cosets),
every \(g\in G_0\) has the same value at \(t_{10}=-e^{2\pi i/10}\)
as some braid \(h\). By [Dlugie, Theorem 1.3, row
\((4,10,5,5)\) and §5.1](https://arxiv.org/pdf/2210.06561v2#page=2),
the linear kernel at this parameter lies in \(R_5\).
The [kernel comparison](FOUR_BRAID_SALTER.md#two-projective-comparisons)
checks the generators and the distinguished fifth point in Remark 5.3.
Thus \(g\mapsto h\bmod R_5\gamma_6P_4\) defines an ambient epimorphism
\(\theta:G_0\to Q_5\). The permutation of \(h\) equals that of \(g\)
by reduction modulo \(1-t_{10}\). Use the same letters for braid
elements in \(Q_5\) and write \(\bar K=\theta(L)\), normal in \(Q_5\).

### The folded quotient

Put \(F_2=P_3/\langle Z\rangle\), free on the two square classes
\(X=A^2,\ Y=B^2\) by the [modular description](FOUR_BRAID_CONGRUENCE_KERNEL.md#the-modular-fold-and-the-exceptional-tests).
Define
\[
  F=F_2/\big(F_2^5\gamma_5 F_2\big)
\]
where the power subgroup uses all fifth powers. Then
\[
       |F|=5^{2+1+2+3}=5^8,\qquad |F'|=5^6.                    \tag{4}
\]
Here is a short rank check. In a class-four group on two generators
of order five the layer dimensions are at most \(2,1,2,3\) by
antisymmetry and Jacobi. In degree four the two mixed outer
bracketings of \([X,Y]\) are equal. For the lower bound in \(F\)
use the units \(1+u,1+v\) in the noncommuting polynomial algebra
over \(\mathbb F_5\) truncated after degree four. These units
generate a group of exponent five and class at most four by
degree. Commutators have leading terms the associative brackets.
Starting with \([u,v]\), then bracketing on the left once and twice
by \(u,v\) in the three possible multiplicities gives nonzero
polynomials of distinct multidegrees in each layer. This realizes
the bounds and proves (4).

The fold on braids sends \(P_4\) onto \(P_3\) and \(\Omega\) to
\(Z^2\). The preimage of \(P_3\) is the group with permutation
in \(V_4\), since the fold on permutations is the quotient
\(S_4\to S_3\) on pair partitions. In \(Q_5\) this subgroup is
\(N\bar K\). Folding and projecting thus induces
\[
             b:N\bar K\longrightarrow F,\qquad
             \ker b=\bar K\,\langle\Omega\rangle\,\gamma_5N.     \tag{5}
\]
Indeed the kernel contains the right side, since \(F\) kills the
centre, all fifth powers, and class five. The relators in (3)
also die, including their braid conjugates, since the fifth-power
bases fold to pure braids. Conversely, after quotienting by the
right side every pure representative can be folded to the first
three strands. The full twist \(Z\) dies since \(Z^2\) and \(Z^5\)
die. The quotient is therefore generated by two squares of order
dividing five and has class at most four. The upper bound used in
(4) proves equality in (5).

### The calculation in degrees one through five

We show
\[
           b\big(C_{Q_5}(x)\cap N\bar K\big)=\langle X\rangle .
                                                                    \tag{6}
\]
The main step is the following bound on the centralizer in \(N\).
\[
       C_N(x^2)\ \subseteq\
                    \langle A^2,C^2,\Omega\rangle\,\gamma_5 N.     \tag{7}
\]
We give the finite linear algebra explicitly to handle possible
extra relations in characteristic five.

For background, [Darné, §6, (6.0.1)–(6.1.2)](https://arxiv.org/pdf/1809.07632#page=13)
gives the Artin action and splitting of pure braids. Theorem 6.2
there concerns the integral Andreadakis filtration. We give the
argument for our finite quotient directly. In the graded Lie ring
of \(P_4\) write \(T_{ij}\) for the classes of pair twists.
The degree-one generators are permuted as pairs by braids.
Indeed pure braids are generated by the usual pair twists,
as seen by forgetting the last strand successively. A loop of
the last point about each remaining point generates the punctured
plane fibre, and adding a stationary strand splits the map.
The six linking numbers recover their exponents. Thus any twist
on a subset \(S\) has class \(\sum_{i<j\in S}T_{ij}\).
Disjoint pairs bracket to zero by choosing disjoint arcs. For
three distinct indices,
\[
                 [T_{ij},T_{ik}+T_{jk}]=0
\]
by commuting a pair twist with the enclosing triple twist.
These relations pass to the graded Lie algebra of \(N\). We use
the usual lower central bracket, well-defined and bilinear on
successive quotients by the commutator identities, with Jacobi
from the three-commutator identity.

In each degree the algebra is spanned by brackets formed separately
in each of the lists
\[
           (T_{12}),\qquad (T_{13},T_{23}),\qquad
           (T_{14},T_{24},T_{34}).
\]
In fact bracketing a letter of an earlier list with one of a later
list gives zero or a bracket in the later list, by the two relations
above. Extend by Jacobi. On \(r\) letters the upper bounds through
degree four are
\[
  r,\quad \binom r2,\quad r\binom r2-\binom r3,\quad
          r\left(r\binom r2-\binom r3\right)-\binom r2-3\binom r3 .
\]
Here \(r\le3\). Use right-nested brackets. In degree three eliminate
one word per distinct triple by Jacobi. In degree four the two mixed
bracketings on each pair coincide. For three letters \(a,b,c\) there
is a further relation for each choice of repeated letter \(a\).
Expand \([[a,b],[a,c]]+[[a,c],[a,b]]=0\) to obtain
\[
 [a,[b,[a,c]]]-[b,[a,[a,c]]]+[a,[c,[a,b]]]-[c,[a,[a,b]]]=0 .
\]
The term with outer letter \(b\) survives the degree-three
eliminations, which only affect terms with outer letter \(a\) in
this multidegree. The three choices of repeated letter give distinct
multidegrees, also distinct from the pair relations. This gives
\(3\cdot8-3-3=18\) for the three-letter list in degree four.
Summing for \(r=1,2,3\) gives \(6,4,10,21\).

Use the associative algebra of four noncommuting letters \(u_i\)
over \(\mathbb F_5\) truncated after degree six. Write \(s_i=1+u_i\).
The Artin substitution at adjacent positions sends
\((s_i,s_{i+1})\) to \((s_i s_{i+1}s_i^{-1},s_i)\), fixing the
other two. This is invertible, and both braid triples on \(a,b,c\)
give \((abc b^{-1}a^{-1},aba^{-1},a)\).
Pure substitutions induce the identity on degree one. Say that a
substitution has depth at least \(r\) if its difference from the
identity raises degree by at least \(r\). The leading operator is
a derivation by the product rule. Multiplying operators \(1+D\)
and \(1+E\) shows that the commutator at the sum of depths is
represented by \(DE-ED\), also when this leading term vanishes.
In particular \(\gamma_6 P_4\) acts trivially.

An adjacent square conjugates both letters \(s_i,s_{i+1}\) by
their product. Thus \(T_{ij}\) acts in degree one by the derivation
\[
  D_{ij}(u_i)=[u_j,u_i],\qquad D_{ij}(u_j)=[u_i,u_j],\qquad
  D_{ij}(u_k)=0\quad(k\ne i,j)
\]
using associative brackets and permutation of letters. Write
\(W=D_{34}-D_{12}\) for the action of \(x^2\).
A fifth power of a pure substitution \(1+D\) is \(1+D^5\) in
the operator ring. The only possible contributions of \(R_5\)
occur at depth five and lie in the span
\[
  \mathcal R=\operatorname{span}_{\mathbb F_5}
   \left\{\left(\sum_{i<j\in S}D_{ij}\right)^5:
                    S\subseteq\{1,2,3,4\},\quad |S|\ge2\right\}.
\]
Indeed conjugation by a braid acts on this top layer by permuting
the letters. We always take depth five modulo \(\mathcal R\).
Lower leading terms are unchanged on passing to (3). Equivalently,
a commutator trivial in \(Q_5\) has zero leading term below depth
five and top term in \(\mathcal R\) if it reaches depth five.

The [exact calculation](verify_four_braid_orbit.py) gives the table.
Each row starts with all right-nested brackets of length \(r\)
in one of the three lists, replacing \(T\) by \(D\). The middle
rank is computed by bracketing each such column on the left by
\(W\). The last rank includes the relation columns where necessary.

| \(r\) | Rank of columns | Rank after bracket | Rank including relations |
|---|---:|---:|---:|
| 1 | 6 | 3 | 3 |
| 2 | 4 | 4 | 4 |
| 3 | 10 | 10 | 10 |
| 4 | 21 | 21 | 32 |

To reproduce the table, index a coefficient by the input letter
and the output word. For a composition replace one letter of
the inner output at a time by the outer derivation's value and
add over positions. Subtract the reversed composition for brackets.
For the eleven relation columns one may instead apply
\([(\sum_{i\in S}u_i)^5,u_j]\) to \(j\in S\) and zero elsewhere,
by the fifth power of the inner derivation on these letters.
These columns alone have rank eleven. All ranks are by elimination
modulo five.

Thus in degrees two through four the bracket test is injective.
The images of the spanning columns have rank equal to the whole
upper bound, even after removing the eleven relations in degree
five. In degree one the kernel is exactly the span of \(T_{12}\),
\(T_{34}\) and the sum of all six, three independent classes
represented by elements commuting with \(x\). For \(n\in C_N(x^2)\),
strip off those three powers. The residual is in \(\gamma_2 N\)
and still centralizes \(x^2\). The rows for degrees two, three
and four successively put it in \(\gamma_5 N\). This proves (7).
No exponent-five assumption on all of \(N\) was made.

If \(c\in N\bar K\) centralizes \(x\), its permutation in \(V_4\)
fixes \(T_{34}-T_{12}\) in degree one. Only the identity and
\((12)(34)\) do so. Multiplying by \(x\) if needed makes it pure
without changing \(b(c)\). Now (7) and (5) give
\(b(c)\in\langle X\rangle\), and \(A^2\) gives the reverse inclusion
in (6).

### Counting the detected orbits

For \(g\in J_0\), \(\theta(g)\in N\bar K\) by its permutation.
Put \(\nu=b\theta|_{J_0}\). This is the order-ten comparison
\(\beta_{10}\) followed by the quotient from
\(\mathcal K_{10}=\Delta(5,5,5)\) to \(F\), since the three
fifth-power relations hold there. It is onto. Indeed
\(t^{16}W_0\in J_0\) maps to \(Y\) by the
[reflection calculation](FOUR_BRAID_CONGRUENCE_KERNEL.md#the-reflection-discrepancy-itself),
and conjugation by braids also gives \(X\).

For \(g,h\in J_0\) we claim the exact criterion
\[
 \theta({}^g x)\ \text{and}\ \theta({}^h x)
   \ \text{are conjugate by }\bar K
 \quad\Longleftrightarrow\quad
 \nu(h)^{-1}\nu(g)\in\langle X\rangle.                           \tag{8}
\]
Normality of \(\bar K\) reduces this to \(h=1\). Necessity follows
from (6). For sufficiency, remove an \(A^2\)-power on the right.
By (5) the remaining factor is in
\(\bar K\,\langle\Omega\rangle\,\gamma_5 N\). The last layer
is abelian of exponent dividing five and central in \(N\).
On it conjugation by \(x\) is an involution since \(x^2\in N\).
Each \(u\in\gamma_5 N\) satisfies
\[
              (u\,{}^x u)^3\equiv u\pmod{\bar K}
\]
and the left side centralizes \(x\). This supplies a centralizing
lift of the last layer. The full twist is central, proving (8).

One can also quotient \(Q_5\) by \(\langle\Omega\rangle\) to
descend through the Laurent centre. If a conjugator as in (6)
centralizes \(x\) only up to \(\Omega^k\), comparison on \(x^2\)
in degree one gives a permutation of \(T_{34}-T_{12}\) differing
from it by \(2k\) times the sum of the six classes. In \(V_4\)
only a sign change is possible. Thus \(k=0\bmod5\), and (8) is
unchanged.

By (4) and (8) the number of orbits detected is \(5^8/5\).
For conjugators in \(J_0\) passing all Laurent tests for \(L\),
the image under \(\nu\) is precisely \(F'\). For containment,
the second comparison kills \(L\) and its abelianization on the
pure image is detected by the [finite test at
\(t_{10}\)](FOUR_BRAID_CONGRUENCE_KERNEL.md#the-joint-comparison-and-the-discrepancy)
modulo \((1-t_{10})^2\). For surjectivity take
\(D_*=[W_0,AB^4 CB^{-4}]\). It belongs to \(J_0\), and
[simultaneous approximation](FOUR_BRAID_CONGRUENCE.md) puts it
in the Laurent closure of \(L\). The same holds for all its braid
conjugates since \(L\) is normal in \(B_0\). Its image under \(\nu\)
is
\[
                        [Y,Y^{-1}X^{-1}Y^{-3}] .
\]
This normally generates \(F'\) since killing it forces \(X,Y\)
to commute. With commutator convention \([g,h]=ghg^{-1}h^{-1}\), its expansion
in the algebra used for (4) starts with \(1+uv-vu\) through degree
two. Thus even the class-two fold detects this example.
Pure braids realize all the conjugations by \(F\).
Since \(F'\cap\langle X\rangle=1\), this proves the second count
and the assertion for \(D_*\). Conjugating any Laurent match by
the matching word proves indistinguishability from the original
orbit in that reduction. This completes Theorem C.

## Scope and replay

The marked building calculation and the finite quotient use distinct
arguments. The finite quotient supplies actual ambient tests, including
a finite cover of the type above by restricting its kernel. It factors
through \(t_{10}\), so even (8) together with the separate Laurent orbit
tests does not decide the remaining condition for \(U_0\). No assertion
that these are all possible finite quotients is intended.

From the repository root run

~~~sh
.venv/bin/python -I research/jones-unknot/verify_four_braid_orbit.py
~~~

Internal replay with Python 3.12.3 and SymPy 1.14.0 checked the frame,
the interchange, all columns and triples, the four bracket ranks and
both formulas for the eleven power relations. Dropping one distinct
relation and replacing the difference by a single pair twist lower
the corresponding ranks. The infinite group arguments, completion
statements and passage from ranks to (8) are written proofs. There is
no independent replay, formal verification or external review here.
