# Universal codes after identically vanishing lower bits

Use the single moving prime model of [Universal Binary Codes in One Modular Form](../../unpublished/universal-binary-codes/main.tex), §§2, 6, 8. Fix a finite pool \(F\) in \(\mathcal P_1\) and vary \(q\) in \(\mathcal P_3\). All densities are relative natural densities there and all vector spaces below are binary. For an odd subset \(S\) of the pool put
\[
 a_S(q)=2^{-(|S|+1)/2} c\left(q\prod_{p\in S} p\right).
\]
Use a fixed \(S\) per coordinate. A layer \(k\) reading requires \(2^{k-1}\mid a_S(q)\) for **every** \(q\). Its bit is \(a_S(q)/2^{k-1}\bmod 2\). This imposes the divisibility before selecting primes. The arithmetic conclusions use the manuscript's ordinary comparison, graph theorem and first pairing lemmas, with the same review obligations.

## The law and two kinds of selection

**Theorem (Layer laws and optimal pools).** Let \(k\ge2,\ s=k-1,\ r=2s\). Define
\[
 P_s=\prod_{j=1}^s(1-2^{1-2j}),\qquad
 p_k=(1-2^{-r-1})P_s,\qquad
 D_k=2p_k=\prod_{j=2}^{s+1}(1-2^{1-2j}).
\]

* A reading is admissible exactly when \(d=\dim\ker A[S]\ge r+1\). Its bit has frequency \(p_k\) of being one if \(d=r+1\), and is identically zero if \(d>r+1\).
* For \(k\ge3\), no selection of positive relative density by adjacency rows and fixed congruences gives even one fair bit. For \(k=2\) the sharp universal density through dimension \(h\ge2\) with those selectors is \(3/4\), by the manuscript's Theorem 8.1.
* If the selector may also inspect the first pairing on a common subspace, a single pool and selector give every linear code \(C\) of dimension at most \(h\) with law
  \[
                 D_k\,\mathrm{Unif}(C)+(1-D_k)\delta_0.
  \]
  The output belongs to \(C\) for every \(q\), vanishes off the selector, and is uniform on the selector of density \(D_k\). This is sharp for any positive-dimensional code, even allowing arbitrary selection, since a fair coordinate consumes half the selected density in ones. These laws hold inside every compatible fixed reduced progression.
* At this optimal density the minimum size of a universal pool including zero coordinates is
  \[
  \begin{cases}
  r+3 & h=1,\\
  r+4 & h=2,\\
  r+m(h,2)& h\ge3.
  \end{cases}
  \]
  The construction uses at most \(r+\max(4,2h)\) factors per index. We do not optimize the factor count. The lower bound also holds when code membership is required only on the selection. We leave open the minimum for a smaller density without global membership.

In particular the third bit has single-coordinate frequency \(217/512\) when nonconstant. With only rows and congruences the conditional frequency is at most \(7/16\). With the extra pairing information the optimal selected fraction is \(217/256\), compared with \(7/8\) for the second bit under the same enlarged selection rule. For the third bit, over the whole family, a selector using only the first two layers and fixed congruences can use either four extra primes or a finite calibration table with no extra primes. All these assertions impose the lower-bit zeros identically before selection.

### Proof of the single-coordinate law

Write \(K=\ker A[S]\), embedded by zero extension, and \(z\) for the row of \(q\). The manuscript's §6.1 gives
\[
 2v_2(a_S(q))=\ell G,\qquad
 G=\operatorname{Sel}_{2^\infty}(E_{-q\prod_{p\in S}p}/\mathbb Q).
\]
Here the length is infinite if \(a_S(q)=0\). By §8.1 the dimension of \(G[2]\) is \(d-1\) when \(z\) detects \(K\), and \(d+1\) otherwise. In the first case \(G[2]=K\cap\ker z\) in the marked coordinates. Equality of length with the dimension of \(G[2]\) holds exactly when the first Cassels–Tate form on \(G[2]\) is nonsingular. Indeed the radical is \(2G[4]\) by Kummer, absence of rational two-torsion and Morgan–Smith, Theorem 1.3 and Example 1.4. Any element of order greater than two in the primary torsion group yields one of order four. This also handles infinite length. In the equality case the rational rank is zero and the two-primary Tate–Shafarevich group is elementary abelian of the indicated dimension.

The matrix on \(S\) has even rank, so \(d\) is odd and positive. This allows a detected row, and on each detected row the form is uniform alternating by Lemma 8.2. In dimension \(2j\) the probability of nonsingularity is \(P_j\) with \(P_0=1\). The first basis vector pairs nontrivially with probability \(1-2^{1-2j}\). After conditioning on that nonzero row, split off a hyperbolic plane using a partner chosen from the row. The restriction to a complement of the first vector inside its orthogonal hyperplane remains uniform and controls nonsingularity. Iteration proves the product. Consequently the least valuation attained is \((d-1)/2\), with density \((1-2^{-d})P_{(d-1)/2}\). This proves the claimed criterion and law. For \(s\ge2\) even the detected-row frequency \(P_s\) is strictly below \(1/2\), which proves the obstruction by averaging.

In particular a nontrivial third reading with both lower bits identically zero uses \(d=5\). On a detected row it tests nonsingularity of the **first** form on four-dimensional two-Selmer. In a basis this bit is
\[
 B_{12}B_{34}+B_{13}B_{24}+B_{14}B_{23}.
\]
Four-Selmer is generally a group of exponent dividing four, with no prescribed binary dimension. A different experiment starts with \(d=3\) and a detected row, then restricts to primes at which the first form vanishes on the plane. There the third bit asks whether the length is exactly four, equivalently whether the secondary form on the surviving plane has zero radical. Indeed \(2G[4]=G[2]\) there and the next radical is \(4G[8]\) by the [successive Selmer image rule](../arithmetic/HECKE_DYADIC_GOLDFELD.md#higher-pairings-on-the-varying-kernel), equation (9). No distribution of that secondary form for this restricted prime family is used or claimed.

## Keeping the common pairing while omitting basis primes

We prove a refinement of Lemma 8.3 to attain the pool size. Its role is to allow a basis prime to serve also as a column of a smallest strong blocking set. The simple alternative of retaining all basis primes in every nonzero reading and using \(m(h,2)\) further helpers works as in §8.4 with \(r\) distinguished vertices, but costs \(h\) more primes when \(h\ge3\).

Take \(r\) independent-set vertices with span \(U\), followed by \(h\) independent-set vertices \(t_1,\ldots,t_h\) with span \(W\). All are in \(\mathcal P_1\) and all cross edges between the two sets vanish. Denote the union and its vertex space by \(X=U\oplus W\), the initial part ending just before \(t_j\) by \(X_j\), and the pairing for a set \(Y\) of vertices by \(B_Y\), using the twist by the product of signed primes as in §8.1. We can choose the \(t_j\) so that, with \(\chi_j\) the character of \(\mathbb Q(\sqrt{t_j})\),

1. \(t_j\) is one modulo eight and each earlier vertex, and \(13\bmod 431\). The form on \(X_j\cup\{t_j\}\) restricts to \(B_{X_j}\) on \(X_j\).
2. For each basis element \(u\) of \(U\), a global cocycle lift of \(u\) through
   \[
   0\longrightarrow V \xrightarrow{i}
   \operatorname{Ind}_{\ker\chi_j}^{G_{\mathbb Q}} V
   \xrightarrow{\nu} V \longrightarrow0
   \]
   satisfies the induced Kummer condition for the twist by \(X_j\) and has zero local class at every later \(t_i\). Here \(V=E_0[2]\), \(i\) is diagonal and \(\nu\) is sum in geometric coordinates.

**Choice of lifts.** Property 1 alone is Lemma 8.2 applied to a zero row. Once achieved, the common two-Selmer group of the two twists is precisely \(X_j\). The sum of the two pairings vanishes on this whole space. Morgan–Smith, *Field change*, Example 4.6 and §8.2, (8.2)–(8.4), identify this sum with the pairing for the displayed sequence with sum, induced and intersection conditions. The elliptic curve is self-dual. The left kernel theorem thus supplies the asserted global lift with the required Kummer conditions. Adjust it by a coboundary so that its image equals the chosen cocycle for \(u\). Write the lift as
\[
                    (u,0)+i(b_{j,u}),\qquad db_{j,u}=\chi_j\cup u.
\]
Only the vanishing at future primes needs further work.

**Choosing the next prime.** At stage \(i\) first prescribe property 1 and the zero row on \(X_i\). At the candidate prime all earlier \(\chi_j\) split by quadratic reciprocity. Avoid the finite ramification set of the data. The local class of each earlier lift is zero exactly when \(b_{j,u}(\sigma)\in(\sigma-1)V\) at its Frobenius \(\sigma\), since \(u\) already vanishes locally. The following translations of Frobenius permit all these requirements simultaneously.

Take \(g,f\) fixing \(V\). On this subgroup
\[
 b_{j,u}([g,f])=\chi_j(g)u(f)+\chi_j(f)u(g).
\]
To adjust one earlier \(j\), choose \(g\) with all old cocycle evaluations zero and earlier character values the \(j\)-th unit vector. Choose \(f\) with all earlier character values zero and arbitrary evaluations on the basis of \(U\). These choices exist by §6.2. The characters are independent over \(\mathbb Q(V)\) by ramification at their distinct primes, and their fields are cyclotomic subfields, disjoint there from the old cocycle extension. Multiplying \(\sigma\) on the left by this commutator adds the prescribed evaluations to the \(b_{j,u}\) at that \(j\) and zero at other indices. It fixes the residual action, all old cocycles and all congruences. It also preserves the restriction in property 1. Indeed the commutator formula in Lemma 8.2 adds \(e(x(g),y(f))+e(x(f),y(g))=0\) for any two old classes. This uses precisely the translations of the finite Frobenius data in that proof. Enlarge the finite quotient there to include all the lifts. The resulting local vanishing and pairing requirements are conjugacy invariant, so Chebotarev gives another prime with all desired properties. Induction proves 1 and 2.

**Deleting an omitted vertex.** Choose any prescribed list of helper primes by Lemma 8.3 for \(X\) with rows vanishing on \(U\). Let \(T\) be a subset of the \(t_i\), and \(H\) a subset of helpers. For
\[
          x\in U\cap\ker z,\qquad
          y\in(U+\langle T\rangle)\cap\ker z
              \cap\bigcap_{p\in H}\ker \lambda_p
\]
we have
\[
 B_{U\cup T\cup H\cup\{q\}}(x,y)=B_{X\cup\{q\}}(x,y).
\]
Indeed first insert the helpers into \(X\cup\{q\}\) by Lemma 8.3. Then remove the omitted \(t_j\) in decreasing order, leaving \(X_j\) present. At each step \(x,y\) are common Selmer classes by the graph description. For their pairing difference use the displayed sequence with the new base twist consisting of all present vertices other than \(t_j\). Use the global cocycle lift of \(x\) supplied by 2, extended linearly. With a global cocycle lift the primitive can be zero in Morgan–Smith, Definition 3.2, so the contributions are local discrepancies paired with \(y\).

At the added helpers and \(q\) the local class of \(y\) vanishes by the row equations, so these discrepancies contribute zero. At retained later basis vertices the lift has zero local class. At \(t_j\) the local class of \(y\) is zero by the independent set condition. At earlier vertices the added twisting factors from later basis primes and helpers are squares. The factor from \(q\) may be a nonsquare unit. The Kummer condition at each such vertex is still the unique transverse line for a ramified twist by §6.1, and \(\chi_j\) splits there. At two all twists are good and unramified and \(\chi_j\) splits. At infinity the real discriminant is negative and the local cohomology vanishes. At \(431\) all parameters are units and become squares over the unramified quadratic extension cut out locally by \(\chi_j\), so the induced conditions agree. At remaining good odd primes the conditions are unramified. Thus away from the zero contributions the lift itself satisfies the new local conditions, proving the equality.

## The pool and selector

For \(h\ge2\) take a smallest strong blocking set in \(W^\vee\) containing the coordinate forms. Use only its \(m(h,2)-h\) remaining forms as helper rows, extended by zero on \(U\). For \(h=1\) use no such helpers. Given a nonzero generator column \(w\in W\), let \(T\) be its basis support. The helpers annihilating \(w\) restrict on \(T\) to a spanning set of the even subspace, since the omitted coordinate forms vanish on \(T\). Choose \(|T|-1\) of these helpers restricting to a basis. For \(h=1\) the choice is empty. Take \(S_w\) to consist of \(U,T\) and these helpers. The independent restricted columns force all helper coordinates of a kernel vector to vanish, and their transpose has kernel the constant line on \(T\). Thus
\[
           K_w=U+\langle w\rangle,\qquad
           |S_w|+1=r+2|T|.
\]
For the zero column use \(U\) and three independent-set vertices, adding \(3-h\) further vertices nonadjacent to \(X\) when \(h<3\). The nullity is \(r+3\), and \(m(2,2)=3\) because each line in the binary plane must be met. This gives the stated costs.

Use \(z\) on \(X\) and \(B=B_{X\cup\{q\}}|_{X\cap\ker z}\), uniform alternating for each row by Lemma 8.2. The selector inspects just \(z|_U\) and \(B\) restricted to \(U\cap\ker z\). In fact this restriction can also be taken from \(B_{U\cup\{q\}}\) by the deletion identity with \(T=H=\varnothing\). In particular the selector is independent of the requested generator matrix.

If \(z|_U\ne0\), put \(L=U\cap\ker z\) and choose \(v\in U\) with \(z(v)=1\). On the surviving space
\[
                 L+\langle w+z(w)v\rangle
\]
all required entries agree with \(B\) by the deletion identity, since only one basis vector lies outside \(U\). Select precisely when \(B|_L\) has radical dimension one. Otherwise adjoining one vector cannot remove the radical. When selected, let \(u\) generate this radical. Nonsingularity is equivalent to the bit
\[
                         B(u,w+z(w)v)=1.
\]
Indeed a complement to the radical in \(L\) is nonsingular and can be split off. For each such row and fixed restriction to \(L\) the displayed functional is uniform on \(W^\vee\), since the corrected basis vectors complete a basis of \(L\) in \(X\cap\ker z\).

If \(z|_U=0\), select precisely when \(B|_U\) is nonsingular. The bit is \(z(w)\) on that event and zero otherwise, by the undetected-row rule and the deletion identity. For every row of this type the event has probability \(P_s\). Consequently \(z|_W\) remains uniform on selection in this case.

In both cases the functional vanishes on the zero column. Applying it to a generator matrix padded to height \(h\) gives the promised code and the selected law. Off selection every bit vanishes. Taking any nonzero column now gives the density \(2p_k\) by the single-coordinate law. The proof uses the row and form laws inside each compatible progression throughout.

### Selecting with auxiliary coefficients

One can approach \(D_k\) using only auxiliary coefficients on a fixed set disjoint from the message primes outside \(U\). For any integer \(b\ge0\), use Lemma 8.3 directly on \(U\), avoiding the preceding finite list, to add \(r\) vertices with the coordinate forms \(f_i\) on \(U\) and \(b\) vertices with zero rows on \(U\). For each new vertex \(p\) probe \(S=U\cup\{p\}\), using \(r+2\) factors per index. The test for \(z|_U=0\) itself uses only the first bits on the pairs of \(q\) with vertices of \(U\).

When \(z|_U\ne0\), take the OR of the layer \(k-1\) probes on the coordinate vertices. Their old kernels are \(\ker f_i\) in \(U\) of dimension \(r-1\). On a detected kernel the probe tests nonsingularity on \(L\cap\ker f_i\) by Lemma 8.3, where \(L=U\cap\ker z\). Detection is equivalent to \(f_i|_L\ne0\). The OR succeeds exactly when the radical on \(L\) is a line. Indeed some \(f_i\) detects its generator, giving a nonsingular complement, while a larger radical intersects every hyperplane nontrivially. For \(k=2\) the probes use the ordinary first bit and the zero-dimensional form is nonsingular.

When \(z|_U=0\), take the OR of the layer \(k\) probes on the \(b\) zero-row vertices. The old kernel is the full \(U+\langle p\rangle\). The probe is one precisely when \(z(p)=1\) and the form on \(U\) is nonsingular. Thus only the fraction \(2^{-b}\) of the second branch with every extra row bit zero is lost. Conditional on the enlarged row the form on \(X\cap\ker z\) still has the same uniform law. The extra row bits are uniform independently of \(z|_X\), so the output stays uniform on the resulting selection, of density \(D_k-2^{-r-b}P_s\). In particular the third bit gives \(105/128\) at \(b=0\). Thus the supremum is sharp even when auxiliary probes avoid all message primes outside the common block.

### Exact selection by lower bits and a congruence

For \(k\ge3\) the optimal density can also be attained without a pairing oracle.
Allow auxiliary coefficients at layers strictly below \(k\), together with a fixed
congruence test. Add just the \(r\) coordinate helpers from the preceding argument,
this time choosing them by Lemma 8.3 on **all** of \(X\) with rows \(f_i\)
on \(U\) and zero on \(W\). For these probes we can omit basis vertices
as before. In the deletion identity allow these helper rows as well and
require \(x\) too to be killed by all selected rows. This is the only use
of their former vanishing on \(U\). Both marked classes then belong to
the common Selmer group at every deletion, and the same global lift of
\(x\) works because \(y\) vanishes locally at the helpers.

Test \(z\) on \(X\) by first bits. When \(z|_U\ne0\) use the preceding
OR on \(r\) probes at layer \(k-1\). When \(z|_U=0\) but \(z|_W\ne0\),
choose the first \(t_j\) with \(z(t_j)=1\). For each pair of basis
vertices \(u_i,u_l\) of \(U\) use the old set consisting of \(U,t_j\)
and the \(r-2\) coordinate helpers for indices other than \(i,l\).
The old kernel is \(\langle u_i,u_l,t_j\rangle\). The second bit
is exactly \(B(u_i,u_l)\), since the row detects \(t_j\) and the
surviving plane is the span of the other two vertices. Thus a test of
nonsingularity recovers the original selection on this branch. These
probes use \(2r\) factors. None queries a requested layer-\(k\) output.

Finally if \(z|_X=0\) every output vanishes. The original selector
keeps fraction \(P_s\) of this stratum. Keep the same fraction by
a fixed progression test instead. For example among the \(2^{s^2}\)
residue classes lying over three modulo four at modulus \(2^{s^2+2}\), keep the
first \(2^{s^2}P_s\) in increasing order. This number is integral
since the sum of the first \(s\) odd integers is \(s^2\). The graph
theorem gives equal frequencies on this stratum. The total density
and selected word law are unchanged. This last device is for the
whole family \(\mathcal P_3\). It does not assert invariance under
further progressions fixing the auxiliary congruence. This version needs no table of pairing differences.

### Exact selection with no additional fixed primes

For \(k\ge3\) the **same minimum pool** suffices if the selector may
use the first two layers, fixed congruences and a finite table of bits
depending only on the chosen pool. The table corrects for changes
of twist when we read planes inside the full two-Selmer space.

Read \(z|_X\) by first bits. If this row is nonzero choose a pivot
basis prime \(t\in X\) with \(z(t)=1\). For each other basis prime
\(i\in X\) put \(v_i=i+z(i)t\) in the vertex space. These vectors
form a basis of \(X\cap\ker z\). A second bit at the three fixed
vertices \(t,i,j\) and \(q\) reads
\[
             B_{\{t,i,j,q\}}(v_i,v_j)
\]
because the old triple is independent in the graph and its surviving
plane has just that basis. Apply Lemma 8.2 simultaneously to \(X\)
and these triples. For fixed row and residues modulo
\(8\cdot431\prod_{p\in X}p\), all the forms vary by restrictions
of a **single** alternating form. In particular
\[
          B(v_i,v_j)+B_{\{t,i,j,q\}}(v_i,v_j)
\]
is constant on this cell. The pointwise assertion follows from
the wedge relations in the proof of that lemma, or from Chebotarev
since the finite Frobenius law has no exceptional values there.
Store these constants, for example by fixing one reference prime
per nonempty cell. This step is existential. The table is finite
and independent of the requested code. The second bits now recover
all the entries needed for the rank test. No test accesses the
layer-\(k\) outputs.

If \(z|_X=0\), the same congruence thinning as above suffices. Thus
over the whole moving-prime family this selector reaches \(D_k\)
using just pair and four-prime probes. The minimum follows from the
lower bound below. The uncalibrated construction with \(r\) extra
primes avoids the table of pairing differences.

## Lower bound at the optimal density

Request all \(2^h\) generator columns of height \(h\), including zero. For every nonzero column the selected ones already have density \(D_k/2=p_k\), so its ones outside selection have density zero. Every additive relation among nonzero columns therefore holds on the full prime family up to density zero. The zero column must be identically zero because \(p_k>1-D_k\). Indeed \(p_k=\prod_{j=1}^{s+1}(1-2^{1-2j})>1-\sum_{j\ge1}2^{1-2j}=1/3\). This forces at least \(r+3\) vertices by the single-coordinate law. The same proof below for a positive-density selector of any size works if code membership is imposed globally, since the relations and zero column then hold everywhere.

For a nonzero column \(a\), denote its old kernel by \(K_a\) of dimension \(r+1\), and let \(\tau_a\) be its basis wedge in \(\bigwedge^{r+1}\mathbb F_2^F\). Put \(\tau_0=0\). We first show that \(a\mapsto\tau_a\) is linear. Fix a row \(z\) and a compatible refinement by the old prime residues and \(8\cdot431\). The detected kernels give \(r\)-spaces \(R_a=K_a\cap\ker z\) with wedges \(\iota_z\tau_a\). The undetected contractions and bits are zero. By Lemma 8.2 the simultaneous forms on the detected spaces run through translates of the restrictions of one alternating form on their sum. Each choice in this finite law has positive density. Hence every required bit relation holds for all values of the independent entries of that form.

In a basis of the sum, the bit of a detected space is the Pfaffian of the translated restriction. Over the binary field this equals the determinant by cancellation of inverse permutations. Its top degree \(s\) coefficients recover the wedge of the space. Indeed for any \(r\) distinct basis indices choose a perfect matching on them and take the monomial of its \(s\) distinct entries. Its coefficient is the corresponding maximal minor of the inclusion matrix. Expanding the matching sum on a basis of \(R_a\), each bijection from that basis to the chosen indices occurs once, since the chosen matching pulls back uniquely. Translates and repeated variables do not affect these coefficients after multilinear reduction. Uniqueness of multilinear Boolean polynomials thus forces the contracted wedges to satisfy the additive relations. Since every \(z\) occurs, the original wedges satisfy them too. The map is injective because every nonzero column has nonzero wedge.

Here is the needed case of the decomposable-subspace theorem of Ghorpade, Patil and Pillai, Theorem 6. For \(h\ge2\), the \(K_a\) either contain a common \(r\)-space or are all contained in one \((r+2)\)-space. To see this, any two distinct ones intersect in dimension \(r\). Otherwise the sum of their wedges would have support of dimension greater than \(r+1\), whereas it is a single basis wedge. Indeed in a basis adapted to the intersection and the two complements, contracting by the \(r\) dual indices left after deleting any one index of either wedge recovers that basis vector and kills the other wedge, as each complement has at least two indices. Fix two spaces with intersection \(U'\) and sum \(Y\). Any third missing part of \(U'\) lies in \(Y\), since its two intersections with the fixed spaces are distinct hyperplanes in it. A space containing \(U'\) but leaving \(Y\) would meet that third space in dimension less than \(r\). This proves the alternatives.

For a vertex \(i\) denote its coordinate functional by \(f_i\) and the corresponding row of \(A[F]\) by \(g_i\). A kernel \(K_a\) is cut out by choosing \(f_i=0\) outside its subset and \(g_i=0\) inside.

* In the common-space case the \(K_a/U'\) are all the lines of an \(h\)-space by linearity of the wedges, since wedging with a basis of \(U'\) is injective on the quotient. Restrict \(f_i,g_i\) to the span of the \(K_a\). At least one vanishes identically. Otherwise, if both vanish on \(U'\), the two proper kernels in the quotient cannot cover all lines. If one is nonzero on \(U'\), the other must vanish on every \(K_a\). At least \(r\) vertices have \(f_i\) nonzero on \(U'\), and they provide no equations on the quotient. Each remaining vertex provides at most one nonzero form there. Those selected to cut out each line must span its annihilator. This is precisely strong blocking in the dual \(h\)-space, requiring \(m(h,2)\) further vertices.
* In the common-ambient-space case the \(K_a\) are the hyperplanes of \(Y\) given by the nonzero forms of an \(h\)-space in \(Y^\vee\), by the identification of basis wedges with hyperplane equations using a volume form. Each equation must occur as some \(f_i\) or \(g_i\) restricted to \(Y\), since the chosen equations cut out the given hyperplane. Each vertex contributes at most one nonzero form, since two nonzero forms cannot between them vanish on all \(2^h-1\ge3\) distinct hyperplanes. At least \(r+2-h\) more vertices are needed since the \(f_i\) span \(Y^\vee\). This costs at least \(2^h-1+r+2-h\ge m(h,2)+r\). Indeed deleting \(h-2\) arbitrary nonzero vectors from the full dual still gives strong blocking, since each hyperplane difference with one of its own hyperplanes has \(2^{h-2}>h-2\) elements.

Finally for \(h=2\) a pool of \(r+3\) vertices must be edgeless by the zero column. Its nonzero wedges would be distinct coordinate wedges, which cannot satisfy the three-term relation. This proves the extra vertex is necessary and completes the proof.

### Second bit with row selection

For \(k=2\) and \(h\ge2\) the same pool minimum holds at the optimum \(3/4\) for selection by rows and fixed congruences. In the construction retain just the rows detecting \(U\), since a form on the surviving line always has radical dimension one. In the lower bound the zero column is still forced globally since \(7/16>1/4\). The contraction proof needs only the relations on selected rows, since their span is the whole dual by their density greater than \(1/2\). The rest of the lower bound is unchanged.

## Primary comparisons

* Morgan and Smith, [The Cassels–Tate pairing for finite Galois modules](https://arxiv.org/pdf/2103.08530v3#page=5), Theorem 1.3, Example 1.4 and Definition 3.2, give the radical, lift and local discrepancy rules for exact sequences with compatible local conditions.
* Morgan and Smith, [Field change for the Cassels–Tate pairing and applications to class groups](https://arxiv.org/pdf/2206.13403#page=35), Example 4.6 and §8.2, equations (8.2)–(8.4) and Theorem 8.4, identify the sum pairing for two twists and its kernel. The extra choices here concern the later split primes where a lift must vanish locally.
* Ghorpade, Patil and Pillai, [Decomposable subspaces, linear sections of Grassmann varieties, and higher weights of Grassmann codes](https://arxiv.org/pdf/0710.5161#page=5), Lemma 5 and Theorem 6, classify linear subspaces of decomposable exterior tensors over arbitrary fields. The binary case used above is proved directly. The preceding extraction of the exterior tensors from the varying pairing and the count of available coordinate equations are separate steps.
