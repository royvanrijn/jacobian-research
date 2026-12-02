# A single CM orbit detects the primitive Frey monodromy denominator

Use the [fixed-level Frey family](ABC_FREY_FIXED_LEVEL_UNWEIGHTED_MONODROMY.md).
Write \(R=\operatorname{rad}(abc)\), \(B\) for the definite quaternion
algebra of discriminant \(5D\), and \(\mathcal R\) for an Eichler order
of level \(m=M/5\) in \(B\), where \(M\) is \(110\) or \(770\).
Let \(X=B^\times\backslash\widehat B^\times/\widehat{\mathcal R}^{\times}\)
be its finite ideal class set and \(s=|X|\). The primitive integral
Frey eigenfunction \(v:X\to\mathbb Z\) has
\(\sum_x v(x)=0\), \(\gcd_x v(x)=1\), and
\(H=\sum_x v(x)^2\), with all ideal class weights one.

There is one imaginary quadratic field \(K\) of discriminant
\(|d_K|\ll R\), an auxiliary prime \(q\ll\log(3R)\) with \(q\nmid R d_K\),
and a CM orbit of conductor \(q^n\) that maps onto the whole set \(X\).
For the ring class group \(G\) of that conductor, the pullback \(u:G\to
\mathbb Z\) of \(v\) is primitive. Let
\[
 P_\chi=\sum_{t\in G}u(t)\chi(t),\qquad
 B_\chi=\frac{P_\chi P_{\chi^{-1}}}{H}\qquad(\chi\in\widehat G).
\]
If \(d_{\rm tor}\) is the least positive integer making every
\(d_{\rm tor}B_\chi\) an algebraic integer, then
\[
     d_{\rm tor}\mid H,\qquad
     H\mid d_{\rm tor}\big(h_K q^{n-1}(q-\chi_K(q))\big)^2 .
\tag{CO1}
\]
Here \(h_K=|\operatorname{Pic}(\mathcal O_K)|\) and \(\chi_K\) is the
quadratic Dirichlet character of \(K\).
Thus the full norm denominator is detected by scalar toric products
at every coefficient prime outside that explicit class number.
The coefficient array \(u(t)u(t')/H\) has exact common denominator
\(H\) at every prime. For the exact-conductor scalar denominator
\(d_{\rm prim}\), the stronger comparison (CO8) loses only
\(q(i_5h_K(q-\chi_K(q)))^2\), where \(i_5\) is a bounded component
image order. Choosing \(K\) by Burgess gives
\(H\ll_\epsilon d_{\rm prim}R^{1/4+\epsilon}\).
Equations (CO11) and (CO12) identify the Petersson and Néron
normalizations of the same central values. At sufficiently large
depth, (CO14) recovers \(H/\gcd(H,i_5^2)\) from the lcm of
two exact-conductor denominators. For prime discriminant, (CO13a)
gives an effective depth for the coefficient prime \(2\).
A varying-field construction (CO13b) also gives an effective
comparison at the coefficient prime \(3\), with an admissible
field of discriminant \(O_\epsilon(R^{2+\epsilon})\).
The level bounds (CO13c)–(CO13e) limit the direct extension of
single-graph spectral positivity to fixed-field odd torsion translates.

## An effective surjective CM orbit

Use the Chinese remainder theorem to choose a negative integer
\(d\) of size \(O(R)\) with \(d\equiv1\bmod8\), with a nonsquare unit
residue at each prime of \(5D\), and with a square unit residue at
each odd prime of \(m\). Take \(K=\mathbb Q(\sqrt d)\). Its fundamental
discriminant \(d_K\) divides \(d\), with the same splitting conditions
at all these places. The quaternion embedding criterion gives an
embedding \(K\to B\): \(K\) is imaginary and all finite ramified
primes of \(B\) are inert in \(K\). Choose \(g_0\in\widehat B^\times\)
such that \(\widehat K\cap g_0\widehat{\mathcal R}g_0^{-1}=
\widehat{\mathcal O}_K\). Locally at a ramified prime of \(B\), the
maximal order contains \(\mathcal O_{K,p}\). At a prime of \(m\)
use the diagonal maximal split order in the local Eichler order.
At the other split places of \(B\), use the action of \(K_p\) on
itself with lattice \(\mathcal O_{K,p}\).
[Voight, Proposition 14.6.7 and §30.3](sources/voight-quaternion-algebras-author.pdf).

Choose the least prime \(q\nmid Rd_K\). It is \(O(\log(3R))\) by
the lower Chebyshev bound for the product of primes up to a cutoff.
At \(q\), the split quaternion algebra gives the tree of homothety
classes of rank-two \(\mathbb Z_q\)-lattices. Based at \(g_{0,q}\),
identify the reference lattice with \(\mathcal O_{K,q}\).
At distance \(n\ge1\) the lattices have unique representatives of
the form
\[
                  \mathbb Z_q u+q^n\mathcal O_{K,q}
\]
with the line of \(u\) primitive modulo \(q\). If \(q\) is inert,
every such \(u\) is a unit of \(\mathcal O_{K,q}\). If \(q\) splits,
omit the two initial directions corresponding to the coordinate
axes of \(\mathbb Z_q\times\mathbb Z_q\). The remaining \(u\)'s
again have both components units. These lattices form a single
orbit of \(\mathcal O_{K,q}^\times\), with representative
\(\mathbb Z_q+q^n\mathcal O_{K,q}\).
Modify \(g_0\) at \(q\) only to give this representative \(g_n\).
Its optimal intersection is
\(\mathcal A_n=\mathbb Z+q^n\mathcal O_K\). The map
\[
        G=\widehat K^\times/(K^\times\widehat{\mathcal A}_n^\times)
        \ \longrightarrow\ X,\qquad
        t\longmapsto [t g_n]
\tag{CO2}
\]
therefore contains the projection of the entire allowed sphere,
by taking ideles that are units at \(q\) and one elsewhere.
[Kohel, §3.2, ideal modules and cyclic Hecke correspondences](sources/kohel-hecke-module-structure.pdf).
[Chida–Hsieh, §2.2, optimal embeddings and Gross points](sources/chida-hsieh-anticyclotomic-special-values.pdf).

To see that the allowed sphere hits every class, let \(A=T_q\)
be the symmetric adjacency operator, counting local directions
with multiplicities. Its constant row sum is \(q+1\). On the
degree-zero class module its eigenvalues have absolute value
at most \(2\sqrt q\) by the weight-two Jacquet–Langlands
correspondence and the Ramanujan bound. Let \(S_j(x,y)\) count
the endpoints \(y\) of paths of length \(j\) in the tree rooted
at \(x\) without immediate reversals. Here \(S_0=I\), \(S_1=A\),
\(S_2=A^2-(q+1)I\), and \(S_j=A S_{j-1}-qS_{j-2}\) for \(j\ge3\).
On the nonconstant space the polynomial at degree \(j\ge2\)
is the difference of the Chebyshev terms
\(q^{j/2}U_j(A/(2\sqrt q))\) and
\(q^{(j-2)/2}U_{j-2}(A/(2\sqrt q))\).
For \(j\ge1\) this gives the entrywise estimate
\[
     S_j(x,y)=\frac{(q+1)q^{j-1}}s+O((j+1)q^{j/2}).
\]
For a specified initial direction \(x\to z\), the same count
has main term \(q^{j-1}/s\) and error
\(O((j+1)q^{(j-1)/2})\). Indeed it is the whole count of length
\(j-1\) from \(z\) minus the count starting with the reverse
direction. Iterating this subtraction bounds the error by a
geometric sum of the full-sphere errors, with the \(S_0\) error
bounded by one. These counts take place in the tree before
projection, so the argument includes loops and repeated edges
in the class graph.
[Kohel, §§3.3 and 4.3, cusp module and Jacquet–Langlands description](sources/kohel-hecke-module-structure.pdf).
[Charles–Goren–Lauter, §4.2, Brandt eigenvalues and the Ramanujan bound](sources/charles-goren-lauter-ramanujan-quaternion.pdf).

Deleting at most two directions leaves main term at least
\((q-1)q^{n-1}/s\) and error \(O((n+1)q^{n/2})\), uniformly in the
target class. Every count is positive if
\(q^{n/2}\) exceeds a sufficiently large absolute constant
times \(s(n+1)\). In particular take
\[
 n=2+\left\lceil\log_q\!\big(C s^2(\log(2+s))^2\big)\right\rceil
\]
with a sufficiently large absolute \(C\). Since \(s\ll R\),
this gives \(q^n\ll R^2(\log(3R))^5\) and
\(|\operatorname{disc}(\mathcal A_n)|\ll R^5(\log(3R))^{10}\).
The orbit (CO2) is surjective and \(u\) is primitive.

## Inversion and the scalar denominators

By Skolem–Noether there is \(j\in B^\times\) implementing conjugation
on \(K\). There is \(a\in\widehat K^\times\) such that
\(w=g_n^{-1}a^{-1}j g_n\) normalizes \(\widehat{\mathcal R}\).
To verify this locally, write \(a^{-1}j\) in the \(K_p\)-linear
lattice model at each split place of \(B\), where \(j\) is
multiplication by a \(K_p\)-unit or nonzero \(K_p\)-scalar followed
by quadratic conjugation. At places outside \(5Dm\), the chosen
lattice is either \(\mathcal O_{K,p}\) or \(\mathcal A_{n,p}\), both
stable under conjugation, so remove the scalar. At primes of \(m\),
\(K_p\) is split and the two local lattices can be written as
\(\mathbb Z_p^2\) and \(\mathbb Z_p\oplus p\mathbb Z_p\) in the two
eigenlines. The interchange of the eigenlines followed by the
diagonal matrix with entries \(1,p\) exchanges the two lattice
classes and normalizes their common Eichler order. Absorb the
difference between this operation and \(j\) in \(a_p\).
At the division places the unique maximal order is normalized
by every nonzero element. The choices are units at almost all
places and define an idele \(a\).

The induced right action of \(w\) commutes with all good Hecke
operators outside a finite set. By multiplicity one it preserves
the Frey line, and being an isometry of the unweighted lattice
it acts on this line by a sign \(\sigma\).
For the image of \(a\) in \(G\), also denoted by \(a\), the identity
\(j t g_n=\bar t\,a g_n w\) gives
\[
                    u(a t^{-1})=\sigma u(t).
\]
Here \([\bar t]=[t^{-1}]\) because rational ideles act trivially
in the ring class group over \(\mathbb Q\).
Consequently \(P_\chi=\sigma\chi(a)P_{\chi^{-1}}\).
This is the finite inversion relation needed here for the
unregularized toric sums.
[Chida–Hsieh, Theorem 4.8, related inversion for their regularized theta elements](sources/chida-hsieh-anticyclotomic-special-values.pdf).

Fix a prime \(\ell\) and a place over it in a cyclotomic field containing
all character values, with \(\operatorname{ord}_\ell(\ell)=1\).
All the \(P_\chi\)'s are integral. Fourier inversion at a coordinate
\(u(t)\) that is an \(\ell\)-adic unit gives
\[
    0\le e_\ell:=\min_\chi\operatorname{ord}_\ell(P_\chi)
                            \le v_\ell(|G|).
\]
The minimum is the same at all places over \(\ell\), since Galois
permutes the characters. The inversion relation above says that
\(P_\chi P_{\chi^{-1}}\) has valuation \(2\operatorname{ord}_\ell(P_\chi)\)
at the same place. Thus
\[
 v_\ell(d_{\rm tor})=
    \max\{0,\lceil v_\ell(H)-2e_\ell\rceil\}.
\tag{CO3}
\]
The class number of \(\mathcal A_n\) is
\(|G|=h_K(q-\chi_K(q))q^{n-1}\): the additional factor is the index
of the local units of \(\mathcal A_{n,q}\) in \(\mathcal O_{K,q}^\times\),
with no global unit quotient because \(K\) has units only \(\{\pm1\}\).
In fact either \(K\) embeds in an order with that unit group, or
the split condition at \(11\) alone excludes the two exceptional
quadratic unit groups. This proves (CO1). Finally
\(\gcd_{t,t'}u(t)u(t')=1\) by primitivity, proving the exact
denominator assertion for the coefficient array.

## Characters of exact conductor

The scalar comparison can be restricted to characters of exact
conductor \(q^n\), with one additional bounded factor. For a prescribed directed edge ending at a class
\(x\), the allowed paths of length \(n-1\) ending with that edge
are counted by first reaching its tail and excluding immediate
reversal. The first count has main term at least
\((q-1)q^{n-3}/s\). The discarded paths, before imposing the
initial restrictions, have main term \(q^{n-3}/s\) by reversal
and the single-direction formula. The total error is
\(O(nq^{(n-2)/2})\). All such final directions occur with the
choice of large \(C\).
Reversal here respects individual edges: an oriented edge is
a choice of one of the \(q+1\) local neighbors at a representative,
and transport of that choice to a different representative is
independent of the transporter because every class stabilizer
acts trivially on local directions. If a transporter fixes a
local lattice class, a rational power of \(q\) first removes its
local homothety factor, after which its residual ambiguity is a
unit of the associated Eichler order, hence central.

Let \(G_n=G\) and let \(U\) be the kernel of \(G_n\to G_{n-1}\).
It has order \(q\). For the local part of (CO2), its orbits
are exactly the \(q\) children of each depth-\((n-1)\) vertex in
the allowed sphere. Indeed the torus description by the lines of
units modulo \(q^n\) reduces to the same description modulo
\(q^{n-1}\); the local unit index from these two orders is \(q\)
and the global units are the same. Therefore every pair of local
directions out of \(x\) occurs among a set of sibling children:
choose an incoming directed edge whose reverse differs from the
two specified outgoing directions. The positivity just proved
supplies that incoming edge. The class graph is connected and
nonbipartite because its only eigenvalue of absolute value \(q+1\)
is the constant eigenvalue. Thus any two classes are joined by a
walk of even length. Differences of endpoint values of consecutive
two-edge pieces generate the ideal of all coordinate differences.
We obtain the exact equality
\[
       \gcd_{t\in G,\,k\in U}\big(u(t)-u(tk)\big)
               =\gcd_{x,y\in X}\big(v(x)-v(y)\big)=i_5 .
\tag{CO4}
\]
For the second equality use the unweighted monodromy pairing
on the degree-zero lattice. Its pairing gcd \(i_5\) is the
component image order in (MN1). It has prime support at most
\(163\) and is absolutely bounded here, by (MN2).
[Integral projector and component image](ABC_FREY_MONODROMY_NORMS.md#exact-integral-projector-on-the-torus).

Fourier inversion of the differences on the left of (CO4) only
uses characters nontrivial on \(U\), which are exactly the
characters of conductor \(q^n\). Consequently for the minimum
\(e^{\rm prim}_\ell\) over those characters,
\[
  0\le e^{\rm prim}_\ell\le v_\ell(|G|)+v_\ell(i_5).
\]
The same inversion symmetry holds for this character set. If
\(d_{\rm prim}\) clears its scalar products, its valuation is
given by (CO3) with \(e^{\rm prim}_\ell\). In particular,
\[
 d_{\rm prim}\mid H,\qquad H\mid d_{\rm prim} (i_5|G|)^2 .
\tag{CO5}
\]
Thus primitive characters suffice to detect the full denominator
outside \(|G|i_5\).

## The local factor at the auxiliary prime

The characters of exact conductor give a direct local calculation
for the unregularized spherical vector, for both split and inert
\(q\). Let \(T=K_q^\times/\mathbb Q_q^\times\) and give the image
\(T_0\) of \(\mathcal O_{K,q}^\times\) volume one. Let \(f_n\) be the
unit spherical vector translated to the lattice \(\mathcal A_{n,q}\).
Use the unitary local representation of the Frey newform and write
\(\Phi_j\) for the spherical matrix coefficient at distance \(j\).
For \(t\in T_0\), the relative position of \(\mathcal A_{n,q}\) and
\(t\mathcal A_{n,q}\) has distance \(2(n-k)\), where \(k\) is the
length, capped at \(n\), of their common initial path. For \(1\le i\le n\)
the condition \(k\ge i\) holds precisely on the image \(T_i\) of
\(\mathcal A_{i,q}^\times\). Hence the matrix coefficient is constant
on each \(T_i\setminus T_{i+1}\). A character of conductor \(q^n\)
is nontrivial on \(T_{n-1}\) and trivial on \(T_n\), so integrating
over \(T_0\) leaves \((1-\Phi_2)\operatorname{vol}(T_n)\).

When \(q\) is inert, \(T=T_0\). When \(q\) is split, a coset of \(T_0\)
outside \(T_0\) translates the apartment by some \(k\ne0\) edges.
The two vertices are off the apartment by \(n\) edges, so their
distance is \(2n+|k|\) independently of the unit part. These cosets
have zero integral against the primitive character. The local integral
thus is
\[
 I_q(\chi)=\int_T \langle \pi_q(t)f_n,f_n\rangle\chi_q(t)\,dt
     =\frac{(q+1)^2-a_q^2}{q(q+1)}
           \frac{1}{(q-\chi_K(q))q^{n-1}} .
\tag{CO6}
\]
Here \(\Phi_2=(a_q^2-q-1)/(q(q+1))\) by the spherical sum on the
sphere of radius two. The split integral is absolutely convergent
by the spherical decay bound \(O((j+1)q^{-j/2})\), which follows
from the same Chebyshev polynomial divided by the sphere size.

For the usual normalized local factor with this Haar measure,
multiply (CO6) by
\[
 \frac{L(1,\chi_{K,q})L(1,\operatorname{Ad}\pi_q)}
      {\zeta_q(2)L(1/2,\pi_{K,q}\otimes\chi_q)} .
\]
The last local factor in the denominator is one because
\(\pi_q\) is unramified and \(\chi_q\) is ramified. The other factors
follow from the Satake parameters:
\[
 L(1,\operatorname{Ad}\pi_q)^{-1}
     =(1-q^{-1})\,\frac{(q+1)^2-a_q^2}{q^2}.
\]
The normalized integral is exactly
\[
                          q^{-n}(1-\chi_K(q)/q)^{-2}.
\tag{CO7}
\]
In particular the local normalization introduces no dependence on
\(a_q\) or on an ordinary stabilization.
[Chida–Hsieh, §3.4, local toric integrals for stabilized vectors](sources/chida-hsieh-anticyclotomic-special-values.pdf).

## Removing the conductor power from the denominator loss

Write \(\eta=\chi_K(q)\). The kernel of \(G_n\to
\operatorname{Pic}(\mathcal O_K)\) has a cyclic \(q\)-Sylow subgroup
\(C\) of order \(q^{n-1}\), whose subgroup of order \(q\) is \(U\).
Indeed the local unit quotient is
\(\mathcal O_{K,q}^\times/\mathcal A_{n,q}^\times\).
On its principal units the \(q\)-adic logarithm identifies the
quotient with the additive cyclic group
\[
       q\mathcal O_{K,q}/(q\mathbb Z_q+q^n\mathcal O_{K,q}).
\]
Here \(q\) is odd and unramified in \(K\), including when the local
algebra is split. The unit quotient at the first level has order
\(q-\eta\), prime to \(q\).

Put \(b=v_q(i_5)\), choose a generator \(c_*\) of \(C\), and
write \(a_*=q^{n-2}\). For \(t\in G_n\) consider
\[
                 F_t(X)=\sum_{j=0}^{q^{n-1}-1}
                                 u(t c_*^j)X^j .
\]
Reducing by \(\Phi_{q^{n-1}}(X)=1+X^{a_*}+\cdots+
X^{(q-1)a_*}\), the coefficients for \(0\le i<a_*\) and
\(0\le j<q-1\) are
\[
             u(t c_*^{i+j a_*})-u(t c_*^{i+(q-1)a_*}).
\]
They are \(q^b\)-divisible, and some \(t\) has a coefficient of
valuation exactly \(b\) by (CO4). Indeed in a sibling set
containing a pair with difference of valuation \(b\), at least
one difference with the last child has valuation \(b\).
For a primitive \(q^{n-1}\)st root \(\zeta\), the powers below
\(\deg\Phi_{q^{n-1}}\) form a \(\mathbb Z_q\)-basis of
\(\mathbb Z_q[\zeta]=\mathcal O_{\mathbb Q_q(\zeta)}\).
Thus for this \(t\),
\[
                         v_q(F_t(\zeta))<b+1 .
\]
The value \(F_t(\zeta)\) equals the \(\zeta\)-weighted character
sum over \(C\) at the coset \(tC\). Extending its character from
\(C\) to \(G_n\) and applying Fourier inversion over \(G_n/C\)
expresses \(|G_n/C|F_t(\zeta)\) as a sum of the \(P_\chi\)'s of
those extensions multiplied by roots of unity. All extensions
are of exact conductor \(q^n\). Hence
\[
                 e_q^{\rm prim}<v_q(i_5h_K)+1.
\]
At primes \(\ell\ne q\) use the previous bound
\(e_\ell^{\rm prim}\le v_\ell(i_5h_K(q-\eta))\).
In (CO3) an upper bound \(e_\ell^{\rm prim}<k+1\) for integral
\(k\) contributes at most \(2k+1\) to the valuation deficit.
We obtain
\[
        d_{\rm prim}\mid H,\qquad
        H\mid d_{\rm prim}\,q\big(i_5h_K(q-\eta)\big)^2.
\tag{CO8}
\]
The integer on the right that multiplies \(d_{\rm prim}\) is
independent of the tower depth.

## A smaller discriminant with the same splitting conditions

For every \(\epsilon>0\) the field \(K\) can be chosen with
\[
                       |d_K|\ll_\epsilon R^{1/4+\epsilon}.
\tag{CO9}
\]
To prove this, let \(R_o\) be the odd part of \(R\), and count
\(1\le a\le X\) with \(a\equiv7\bmod8\), \((a,R_o)=1\), and the
prescribed Legendre symbols for \(d=-a\) at every prime of
\(R_o\). Multiply the count by \(2^{\omega(R_o)}\) and expand
the product of the sign indicators. The empty term is
\(X\varphi(R_o)/(8R_o)+O(2^{\omega(R_o)})\) by inclusion–exclusion.
For every nonempty term let \(r_0>1\) be the product of the
odd primes whose Legendre characters occur. Their product is a
primitive character of squarefree conductor \(r_0\). The remaining
coprimality conditions are removed by inclusion–exclusion over
divisors of \(R_o/r_0\). After writing \(a=bt\) for each such
divisor \(b\), the progression modulo \(8\) becomes an interval
sum with a shifted argument, since \(8\) is a unit modulo \(r_0\).
The Burgess bound at a fixed integer \(r\ge2\) gives the combined
nonempty error, for any \(\delta>0\),
\[
       \ll_{r,\delta}
       X^{1-1/r}R^{(r+1)/(4r^2)+\delta}.
\]
Here the factors from summing over subsets and divisors are
\(R^{o(1)}\) and are absorbed in \(\delta\). Empty intervals
contribute zero. Take \(X=R^{1/4+\epsilon}\) and then take \(r\)
large enough that \(1/(4r)<\epsilon\), with \(\delta\) smaller
than the resulting power saving. Since \(R_o/\varphi(R_o)=R^{o(1)}\),
the positive main term dominates. The finite initial range can
use the original Chinese remainder construction. Passing from
\(d<0\) to its fundamental discriminant preserves the required
splitting conditions, because \(d\) is an odd unit at the specified
odd primes and \(d\equiv1\bmod8\).
[Hasanalizade–Lin–Luna Martínez–Martin–Treviño, introduction and Theorem 1.1 on cubefree Burgess bounds](sources/hasanalizade-lin-luna-martin-trevino-burgess-2511.17778.pdf).

The original proof of surjectivity works with this \(K\).
The same choice \(q\ll\log(3R)\) and depth bound give ring
class discriminant \(O_\epsilon(R^{17/4+\epsilon})\), absorbing
logarithms with a smaller discriminant slack. By the quadratic
class number formula and (CO8), with \(d_{\rm prim}\) formed for
this choice of \(K\), for every \(\epsilon>0\)
\[
                    H\ll_\epsilon d_{\rm prim}R^{1/4+\epsilon}.
\tag{CO10}
\]
In particular a uniform bound \(d_{\rm prim}\ll_\epsilon
R^{7/4+\epsilon}\) for every positive \(\epsilon\) would suffice
for abc. The loss in the reverse comparison remains explicitly
supported on \(i_5h_K q(q-\eta)\).

## Global central values and the Néron period

Write \(c_K=q^n\) for the ring conductor and \(L_\chi=L(1,f_E,\chi)\)
for the finite Rankin central value in classical normalization.
Here \(R\) is squarefree, \((d_K c_K,R)=1\), primes of \(m\) split,
and exactly the primes of \(5D\) are inert among primes of \(R\).
The definite algebra ramifies at those inert primes and infinity,
an even number of places. These are the local torus signs in
Cai–Shu–Tian, Lemma 3.1: at inert conductor primes the special
representation has an unramified quadratic twist and the local
ring character is trivial. At the other finite places the algebra
is split, and at infinity the weight is two and the torus character
is trivial. The orders \(g_n\mathcal R g_n^{-1}\) adelically
have the optimal intersections used in their formula. At level
primes the order is the diagonal split Eichler order or the
unique maximal division order. At \(q\) it is the stabilizer
order of \(\mathcal A_{n,q}\), as also checked by (CO6).
Changing from \(\widehat{\mathcal R}\) to its conjugate by \(g_n\)
takes \(t\mapsto[tg_n]\) to the natural CM map in their formula.

Theorem 1.10 of Cai–Shu–Tian now gives, with their omitted places
consisting of infinity alone and the unit factor equal to one,
\[
             L_\chi=\frac{8\pi^2(f_E,f_E)_{\Gamma_0(R)}}
                                {\sqrt{|d_K|}\,c_K}
                              \frac{P_\chi P_{\chi^{-1}}}{H}.
\tag{CO11}
\]
Indeed the test-vector norm in their ideal class pairing is
\(H\) and the class-period factor is \(P_\chi\). The relative
class group over \(\mathbb Q\) is the ordinary ring class group,
and the quadratic unit quotient is trivial.
[Cai–Shu–Tian, Theorem 1.10, its ideal class formula, Lemma 3.1 and Proposition 3.12](sources/cai-shu-tian-explicit-waldspurger.pdf).

Let \(P(E)=\frac{i}{2}\int_{E(\mathbb C)}\omega_E\wedge
\overline{\omega_E}\) be the Néron area. Put \(\mathcal V_\chi=
\sqrt{|d_K|}\,c_K L_\chi/(2P(E))\), and let \(B_E\) be the
classical modular degree divided by the square of the differential
multiplier, as in (SP1). Then
\[
 \mathcal V_\chi
       = B_E B_\chi
       = \kappa_D n_5\left(\prod_{p\mid D}n_p\right)
                                       P_\chi P_{\chi^{-1}} .
\tag{CO12}
\]
The classical optimal Manin constant is one in absolute value
because the Frey conductor is squarefree.
[Česnavičius, Theorem 1.2](sources/cesnavicius-manin-semistable.pdf).
Here \(n_p=v_p(\Delta_E)\) for odd \(p\mid R\) and
\(\kappa_D=\Gamma_D(n_5^0/n_5)/i_5^2\) in the notation of (SP2),
(SP7), and (MN1). Indeed (SP1) gives the first equality,
the degree transfer gives \(B_E=\Gamma_D\delta_{D,M}
\prod_{p\mid D}n_p\), and (MN1) gives
\(H=\delta_{D,M}i_5^2/n_5^0\). The rational correction
\(\kappa_D\) is supported on primes at most \(163\) and has
logarithmic height \(O(1+\omega(D))\).
[Classical degree and Shimura transfer](ABC_CUBIC_ADJOINT_SHIMURA_PROJECTORS.md).
[Monodromy degree identity](ABC_FREY_MONODROMY_NORMS.md#exact-integral-projector-on-the-torus).

Thus ordinary integrality of the Néron-normalized central values
away from those bounded coefficient primes follows already from
the Tate exponents and the integral period products. A bound
for \(H\) needs information about the Petersson-normalized
denominator in (CO11), or about the archimedean size of the
nonzero Néron-normalized values. For example, from (CO12) the
minimum valuation over the exact-conductor family at a prime
\(\ell>163\) outside \(h_Kq(q-\eta)\) is exactly
\[
                       v_\ell\!\left(n_5\prod_{p\mid D}n_p\right).
\]
The min applies at any fixed place over \(\ell\) because of
(CO3), (CO4) and the inversion identity.

## Removing the odd class-number loss by simultaneous CM surjectivity

The quantitative comparison (CO10) uses a bounded conductor.
For arbitrary depth there is an exact denominator comparison at
odd coefficient primes. Fix a quadratic field \(K\) satisfying the
splitting conditions above, an odd auxiliary prime \(q\nmid R d_K\)
inert in \(K\), and an odd prime \(\ell\ne q\).
For all sufficiently large \(n\) in this tower,
\[
   e^{\rm prim}_\ell=v_\ell(i_5),\qquad
   v_\ell(d_{\rm prim}(K,q,n))
      =\max\{0,v_\ell(H)-2v_\ell(i_5)\}.
\tag{CO13}
\]
There is no restriction on the \(\ell\)-part of \(h_K\).
The depth threshold here is qualitative.

Let \(A\) be the \(\ell\)-primary torsion of the inverse limit of
the ring class groups \(G_n\). The successive maps beyond
level one have kernel of order \(q\). Thus \(A\) maps
isomorphically to the \(\ell\)-Sylow subgroup at every level
\(n\ge1\), even when \(\ell\mid q+1\).
Fix one lift of every element of \(A\) to
\(\operatorname{Gal}(K^{\rm ab}/K)\).
These lifts are pairwise inequivalent modulo the \(q\)-rational
subgroup in Cornut–Vatsal. To see this, consider a difference
which has a \(q\)-rational lift. Its idele can be taken to have
component \(1\) at \(q\), by multiplying by \(K^\times\) and
\(\mathbb Q_q^\times\); neither changes its image in the ring
class tower. If its image has finite order \(r\), its \(r\)th
power at every level is a global element \(\alpha_n\) times an
order unit idele. The valuations of \(\alpha_n\) at every prime
of \(K\) are fixed, so the \(\alpha_n\)'s differ only by global
units \(\{\pm1\}\). At \(q\) it follows that their common global
generator is in
\(\bigcap_n\mathcal A_{n,q}^\times=\mathbb Z_q^\times\), and
hence is rational. The \(r\)th power of the original fractional
ideal is therefore rational, making the ideal itself invariant
under conjugation. Its square is a rational ideal, since
split exponents pair up, inert prime ideals are rational and
the square of a ramified prime ideal is rational. As the idele
at \(q\) is \(1\), its square is trivial in every ring class
group. An odd-primary element of such order is trivial.

Fix a \(\mathbb Z_q\)-basis \((1,\tau)\) of the local lattice
\(\mathcal O_{K,q}\).
In these coordinates the reference depth-\(j\) lattice has
matrix \(\operatorname{diag}(1,q^j)\).
Use the two outgoing directions given modulo \(q\) by the
lines of \((1,0)\) and \((1,1)\), and denote the two corresponding
local matrices by
\[
      b_j=\begin{pmatrix}1&0\\j&1\end{pmatrix}
                \operatorname{diag}(1,q),\qquad j=0,1.
\]
Extend \(b_j\) to an adele trivial away from \(q\).
Write \(U^* \subset \widehat{\mathcal R}^{\times}\) for the open
subgroup which at \(q\) stabilizes both specified lines and
elsewhere is unchanged. Right translation by \(b_j\) induces
a map from the finite class set \(X^*\) of \(U^*\) to \(X\).
The reduced norm of \(U^*\) is \(\widehat{\mathbb Z}^{\times}\),
since its subgroup at \(q\) is the inverse image of a split
diagonal group in a suitable basis. Thus the reduced norm
component set over \(\mathbb Q\) is a singleton.

For \(n\ge2\), put \(\kappa=1+q^{n-1}\tau\) at \(q\) and \(1\)
elsewhere. In the basis of the depth-\((n-1)\) lattice,
multiplication by \(\kappa\) reduces to
\(\begin{pmatrix}1&0\\1&1\end{pmatrix}\) modulo \(q\).
It follows that the right translates by \(b_0,b_1\) of
\([t g_{n-1}]\) in \(X^*\) map to the sibling classes
\([t g_n]\) and \([t\kappa g_n]\) in \(X\), respectively.
The same \(\kappa\) works after every idele translation, since
the torus is commutative. Its image in \(G_n\) generates
the order-\(q\) kernel of \(G_n\to G_{n-1}\).

Write \(b=v_\ell(i_5)\) and normalize the differences by putting
\(w(x)=(v(x)-v(x_0))/\ell^b\), for any fixed \(x_0\in X\).
This is integral by (CO4), with nonconstant reduction modulo
\(\ell\) on \(X\). On \(X^*\) put
\[
                   F(y)=w(y b_1)-w(y b_0).
\]
Its reduction is nonconstant: over a class \(x\), the local
group acts transitively on ordered pairs of distinct outgoing
directions. If every pair of neighbors had equal values modulo
\(\ell\), the even-walk argument of (CO4) would make \(w\)
constant. A pair with unequal values gives opposite nonzero
differences when exchanged, distinct for odd \(\ell\).

Apply Cornut–Vatsal, Corollary 2.10, with their collection of
changed ramification sets equal to \(\{\varnothing\}\), since
\(B\) is already definite. Take their compact open subgroup
\(U^*\), their translating Galois group to be the full group,
and the finite set of translations to be the lifts of \(A\).
The simultaneous map
\[
                       t\longmapsto
          ([t\sigma g_{n-1}])_{\sigma\in A}\quad\text{in }(X^*)^A
\]
is surjective for all sufficiently large \(n\). The component
constraint in the corollary is void over \(\mathbb Q\) here,
and the growing conductor makes the sequence leave every finite
exceptional set in their CM quotient, even at the larger
compact open level \(\widehat{\mathcal R}^{\times}\).
Choose a tuple so that \(\sum_{\sigma\in A}F([t\sigma g_{n-1}])\)
is nonzero modulo \(\ell\). If \(A\) is nontrivial, take a constant
tuple with one entry changed between two distinct \(F\)-values;
the constant tuple contributes zero modulo \(\ell\). If \(A\) is
trivial, take one nonzero value.
[Cornut–Vatsal, Definition 2.8, Theorem 2.9 and Corollary 2.10](sources/cornut-vatsal-cm-points-quaternion-2005.pdf).

The resulting sibling difference of traces of \(w\) over \(A\)
is nonzero modulo \(\ell\). Fourier inversion on \(G_n/A\)
now has unit denominator at \(\ell\). Only characters
nontrivial on the image of \(\kappa\) appear in that difference.
Thus some character of exact conductor \(q^n\), trivial on \(A\),
has a \(w\)-period which is a unit at the chosen place over
\(\ell\). Every exact-conductor character annihilates the constant
subtracted in defining \(w\). Its \(v\)-period is therefore
\(\ell^b\) times its \(w\)-period, and (CO3) proves (CO13).

## The coefficient prime 2 for a prime discriminant

Suppose now that \(d_K=-r\) for a prime \(r\equiv7\bmod8\),
and retain the required splitting at \(R\). Then \(h_K\) is odd
by genus theory. In ideal language, every class of order two
is fixed by conjugation, and Hilbert 90 gives a representative
ideal fixed by conjugation. Modulo rational ideals the only
possible generator of such ideals is the ramified prime over
\(r\), which is principal. Choose \(q\) inert with \(q\equiv1\bmod4\).
The \(2\)-Sylow of \(G_n\), for \(n\ge1\), has order two, by
the formula for \(|G_n|\). Its nontrivial element \(\sigma\)
is represented by a uniformizer idele of \(K\) supported
over \(r\). Indeed its square is rational up to local units.
If the idele were trivial in \(G_n\), its global generator
would have to be \(\sqrt{-r}\) up to sign, by the valuations
at all primes. The reduction of this generator at inert \(q\)
is outside \(\mathbb F_q\), so it is not an
\(\mathcal A_{n,q}\)-unit.

The effective comparison uses the class set \(Y\) of the
Eichler level \(mr\). Put \(b_r=g_n^{-1}\sigma g_n\), using the
uniformizer idele above as the representative of \(\sigma\).
This is supported at \(r\) and independent of \(n\). At \(r\)
the reference lattice and its translate by \(b_r\) are
neighbors because the quadratic uniformizer sends
\(\mathcal O_{K,r}\) into a sublattice of index \(r\).
The new level group is
\[
 U_r=\widehat{\mathcal R}^{\times}
                  \cap b_r\widehat{\mathcal R}^{\times}b_r^{-1}.
\]
It stabilizes the two lattices at \(r\) and is unchanged
elsewhere. The maps \(\pi_0,pi_1:Y\to X\), given by forgetting
the edge and by right translation by \(b_r\) before forgetting
it, give the two endpoints of every oriented \(r\)-edge.
There are \(r+1\) outgoing directions over each class of \(X\)
because the class stabilizers are central. The level at \(11\)
remains Eichler of exponent one, so the unit argument at that
prime applies on \(Y\) as well. In particular \(s_Y=|Y|=(r+1)s\)
and both class sets have weights one.
[Unit weights at the fixed Frey level](ABC_FREY_FIXED_LEVEL_UNWEIGHTED_MONODROMY.md#two-fixed-levels-with-unit-monodromy-weights).

Let \(b=v_2(i_5)\) and \(w(x)=(v(x)-v(x_0))/2^b\) for a fixed
\(x_0\in X\). This is integral with nonconstant reduction modulo
\(2\) by the coordinate-difference gcd in (CO4). On \(Y\) put
\[
                      W(y)=w(\pi_0 y)+w(\pi_1 y).
\]
The \(r\)-graph on \(X\) is connected and nonbipartite. In fact,
on degree zero its spectrum lies in \([-2\sqrt r,2\sqrt r]\)
by the same weight-two Brandt argument as at \(q\) in (CO2).
If \(W\equiv0\pmod2\), connectivity makes \(w\) constant
modulo \(2\). If \(W\equiv1\pmod2\), the two residues of \(w\)
give a bipartition. Thus \(W\) is nonconstant modulo \(2\).

The map \(t\mapsto[tg_n]\) from \(G_n\) to \(Y\) is well defined.
At \(r\), all units of \(\mathcal O_{K,r}\) preserve the two
lattices because they commute with the uniformizer, and the
optimal intersection at every other place stays the same.
Its two projections to \(X\) are \([tg_n]\) and
\([t\sigma g_n]\), so the pullback of \(W\) is the
\(\{1,\sigma\}\)-trace of the pullback of \(w\).

At \(q\) the new level is still maximal and \(q\nmid 5Dmr\).
The \(q\)-neighbor graph on \(Y\) has only the constant line
outside the degree-zero cusp spectrum. In Kohel's pairing
\(\Theta\) from §3.3, a nonzero degree-zero eigenvector pairs
with some basis vector to give a nonzero coefficient at
index one. This produces a nonzero
weight-two cusp form of trivial character and level \(5Dmr\)
with the same \(T_q\)-eigenvalue. The weight-two bound at the
good prime \(q\) therefore gives \(|\lambda|\le2\sqrt q\) on
degree zero. In particular this graph is connected and
nonbipartite.
[Kohel, §§3.2–3.3](sources/kohel-hecke-module-structure.pdf).

Because \(q\) is inert, the local \(q\)-unit orbit covers
the whole tree sphere, with no excluded initial directions.
Put \(j=n-2\ge1\). As in (CO4), the count of paths from the
CM root whose step \(n-1\) is a prescribed oriented edge is
the full sphere count of length \(j\) to its tail with the
paths ending in the reverse direction removed. The main term
of this difference is \(q^j/s_Y\). From the Chebyshev bound
in (CO2) the full sphere error is at most
\(2(j+1)q^{j/2}\). The specified-direction error after
reversing the paths is at most
\(2j q^{(j-1)/2}/(1-q^{-1/2})\), by iterating the subtraction
in (CO2), including the \(S_0\) error. Since \(q\ge5\),
the sum of the errors is at most \(4(j+1)q^{j/2}\).
Thus every prescribed final direction occurs as soon as
\(q^{(n-2)/2}>4(n-1)s_Y\).

If every pair of outgoing directions at a class of \(Y\)
had the same \(W\)-value modulo \(2\), the even-walk
argument of (CO4) would make \(W\) constant on \(Y\).
Choose a pair with different values and an incoming edge
whose reverse is neither direction. The final-edge count
places both directions in one sibling set in the local
orbit. For some \(t\in G_n\) and \(k\in\ker(G_n\to G_{n-1})\)
this yields \(W([tg_n])-W([tkg_n])\not\equiv0\pmod2\).
On the quotient \(G_n/\{1,\sigma\}\), Fourier inversion
has odd denominator and only characters nontrivial on the
image of \(k\) contribute to this difference. The Fourier
coefficient of the trace for such a character is exactly the
full \(w\)-period of its inflation to \(G_n\). Some such
period is a unit at the chosen place over \(2\), so the
corresponding \(v\)-period has valuation \(b\). All primitive
\(v\)-periods have valuation at least \(b\) because their
characters kill the constant term in \(v(x)=v(x_0)+2^bw(x)\).
Together with (CO3), this proves
\[
 \begin{gathered}
  e_2^{\rm prim}=v_2(i_5),\qquad
  v_2(d_{\rm prim})=\max\{0,v_2(H)-2v_2(i_5)\}\qquad
  \text{if } n\ge3,\quad q^{(n-2)/2}>4(n-1)(r+1)s .
 \end{gathered}
\tag{CO13a}
\]
The first depth satisfying the inequality is
\(O(1+\log_q((r+1)s))\) and it holds at every greater depth.
This gives an effective depth for the \(2\)-part of the
comparison for fixed \(r,q\). The odd coefficient primes
in (CO13) still use simultaneous CM surjectivity.

Jetchev–Kane, Theorem 6.1, gives effective single-reduction
surjectivity on the supersingular set of \(X_0(N)\) with
conductor prime to the level and the reduction prime. Its
threshold depends on the ternary theta decomposition and
the field discriminant. Equation (CO13a) uses the different
finite target of oriented \(r\)-edges in the Frey class set
and the trace of the two ring classes attached to the
endpoints. [Jetchev–Kane, Theorem 6.1](https://arxiv.org/abs/0908.3905).

## Bounded conductor at coefficient prime 3

For the fixed-level Frey class set \(X\) of size \(s\), and every
\(\epsilon>0\), there is an imaginary quadratic field \(K\) with the
splitting signs of (CO2) and with \(3\nmid h_K\) and
\(|d_K|\ll_\epsilon R^{2+\epsilon}\). There is an inert good prime
\(q\equiv1\bmod3\) with \(q\ll\log(3R)\). For every \(n\ge3\) with
\(q^{(n-2)/2}>4(n-1)s\), one has
\[
 e_3^{\rm prim}=v_3(i_5),\qquad
 v_3(d_{\rm prim})=\max\{0,v_3(H)-2v_3(i_5)\}.
 \tag{CO13b}
\]
One can take \(q^n\ll R^2(\log(3R))^5\), and then
\(|\operatorname{disc}(\mathcal A_n)|\ll_\epsilon R^{6+\epsilon}\).
This is a varying-field result at one coefficient prime.

Choose the least prime \(q\equiv1\bmod3\) with \(q\nmid R\).
The Chebyshev bound in the fixed progression \(1\bmod3\) gives the
bound on \(q\). Let \(P\) be the product of the odd primes at which
we prescribe the local type of \(K\), including \(q\). At the primes
dividing \(5Dq\) prescribe inertness and at those dividing \(m\)
prescribe splitting. In particular \(2\) must split. Put
\[
 \rho(P)=\prod_{p\mid P}\frac{p}{2(p+1)}.
\]
Write \(N_2(T)\) for the number of these fields with \(|d_K|<T\).
Writing \(d_K=-d\), they correspond to positive squarefree
\(d\equiv7\bmod8\) in the prescribed Legendre classes modulo \(P\).
There are \(\prod_{p\mid P}(p-1)/2\) allowed classes modulo \(8P\),
stable under multiplication by squares of units. Sieve for
squarefreeness by \(\mu^2(d)=\sum_{b^2\mid d}\mu(b)\).
Only \(b\) prime to \(8P\) contribute. Counting each residue
class for \(d/b^2\), and completing the main coefficient using
\(\sum_{b>\sqrt T}b^{-2}\ll T^{-1/2}\), gives
\[
 N_2(T)=\frac{\rho(P)}{\pi^2}T+O(P\sqrt T).
\]
Here the factor \(1/\pi^2\) is
\((8\zeta(2)(1-2^{-2}))^{-1}\), and at each
odd \(p\mid P\) the factor is
\(\frac{p-1}{2p}(1-p^{-2})^{-1}=\frac{p}{2(p+1)}\).

Write \(N_3(T)\) for the number of isomorphism classes of cubic
fields with discriminant one of these \(d_K\). Require a cubic
field unramified at \(2\). At each odd prime a totally ramified
cubic algebra has discriminant exponent at least two; a partially
ramified algebra is a product of the ground field and a tame
ramified quadratic extension and has exponent one. Thus excluding
total ramification gives an odd squarefree discriminant. For a
negative cubic discriminant this is fundamental and equals the
quadratic resolvent discriminant. At every prescribed place use
only unramified cubic algebras. The quadratic resolvent there is
split for cubic types \((111)\) and \((3)\), and inert for type
\((21)\), by the sign of the permutation of the three embeddings.
This applies at \(2\) as well.

Use Bhargava–Taniguchi–Thorne, Theorem 1.3, equations (3)–(7)
and Table 1, with the baseline restriction to algebras that are
not totally ramified at all places. The baseline negative cubic
main coefficient is \(3/(2\pi^2)\). At a prescribed \(p\), either
specified set of types has \(C_p=p^2/(2(p^2+p+1))\).
The baseline local factor is \(p(p+1)/(p^2+p+1)\), so the ratio
is \(p/(2(p+1))\). At \(p=2\) this gives \(1/3\), accounting
for the split, unramified quadratic condition. The secondary
local factors are positive and decrease under restriction. The
error factor \(E_p\) is \(p^{2/3}\) for the union of prescribed
splitting types, and one at unprescribed places. It follows that
\[
 N_3(T)=\frac{\rho(P)}{2\pi^2}T
       +O_\eta\!\left(T^{5/6}+P^{2/3}T^{2/3+\eta}\right)
 \qquad(\eta>0).
\]
The Hasse correspondence used in their equation (3) counts the
cubic fields of discriminant \(d_K\) by
\((|\mathrm{Cl}(K)[3]|-1)/2\). Thus each field with
\(3\mid h_K\) contributes at least one cubic field, and at least
\(N_2(T)-N_3(T)\) quadratic fields have \(3\nmid h_K\).

Since \(\rho(P)^{-1}\ll_\delta P^\delta\) for all \(\delta>0\),
choosing \(T=C_\epsilon P^{2+\epsilon}\) makes \(N_2(T)-N_3(T)>0\).
Indeed the quadratic counting error relative to \(T\rho(P)\)
is \(O_\delta(P^{1+\delta}T^{-1/2})\), the cubic error is
\(O_\delta(P^\delta T^{-1/6}
 +P^{2/3+\delta}T^{-1/3+\eta})\), and one first takes
\(\eta,\delta\) small in terms of \(\epsilon\), then \(C_\epsilon\)
large. As \(P\le qR\), reducing the exponent slack absorbs the
logarithm in \(q\). This gives the stated discriminant bound.
[Bhargava–Taniguchi–Thorne, arXiv:2107.12819v2](sources/bhargava-taniguchi-thorne-2107.12819v2.pdf).

For the resulting \(K,q\), the ring class order
\(h_K(q+1)q^{n-1}\) is prime to \(3\). The field has only units
\(\pm1\), since it splits at \(11\). The inert sphere has every
initial direction, so the final-edge bound in (CO13a), with \(X\)
in place of \(Y\), supplies every sibling difference in (CO4)
at the stated depths. Fourier inversion of (CO5) and
\(3\nmid |G_n|\) give \(e_3^{\rm prim}\le v_3(i_5)\).
Every primitive character kills the constant subtracted from
the eigenvector, giving \(e_3^{\rm prim}\ge v_3(i_5)\).
Now (CO3) gives (CO13b). As in (CO2), one may take
\(n=2+\lceil\log_q(C s^2\log^2(2+s))\rceil\) with absolute
\(C\), so \(q^n\ll q^3s^2\log^2(2+s)\). The ring class
discriminant is \(q^{2n}d_K\).

## The level cost of marking odd torsion translates away from \(q\)

Fix \(K,q\) as in (CO13). Suppose an integral \(\mathcal O_K\)-ideal
\(\mathfrak a\) prime to \(q\) represents a nontrivial element of
odd order \(r\) in \(G_n\). The ideal power is \((\alpha)=\mathfrak a^r\)
with \(\alpha\in\mathcal A_{n,q}^\times\). A rational \(\alpha\)
would make \(\mathfrak a\) conjugation-invariant by unique ideal
factorization, so that \(\mathfrak a^2\) would be a rational ideal
prime to \(q\) and the ring class would be trivial. Therefore
\(\alpha\) is nonrational. Its coefficient of an integral basis
element \(\omega\) of \(K\), where \(1,\omega\) is an integral
basis, is a nonzero multiple of \(q^n\). This gives
\[
 (N\mathfrak a)^{r/2}=|\alpha|
 \ \ge\ \frac{|\alpha-\bar\alpha|}{2}
 \ \ge\ \frac{q^n\sqrt{|d_K|}}{2}.
 \tag{CO13c}
\]
Here \(|\cdot|\) is the complex absolute value.

Consider the refinement that uses one common compact open
subgroup to mark right translations by away-from-\(q\) ideal
representatives of every element of a cyclic subgroup of order
\(\ell\). Choose representatives supported away from \(q\), the
ramified primes of \(K\), and the discriminant and level of the
quaternionic order. Such representatives can be obtained by weak
approximation, requiring the principal multiplier to be scalar
modulo \(q^n\). Remove rational ideal factors. At a split prime
\(p\), the translations in local apartment coordinates have
signed displacements \(v_{p,j}\), the differences of the two
prime-ideal valuations. The common stabilizer must stabilize
the two extreme vertices and hence their connecting path of
length \(\delta_p=\max_j v_{p,j}-\min_j v_{p,j}\).
The corresponding level gain is at least \(p^{\delta_p}\)
in index. In the fixed-level Frey class set the stabilizers
are central, so the number of refined classes is at least
\[
                     s_Y\ge s L,\qquad
                 L=\prod_p p^{\delta_p}.
\]
Indeed each fibre of the forgetful map has cardinality equal to
the compact-open index, since the base class stabilizer acts
trivially on its cosets. The local index for \(\delta_p>0\)
is \((p+1)p^{\delta_p-1}\), from counting paths with the base
vertex at its specified position, and is one at \(\delta_p=0\).
[Voight, Lemma 23.5.15](sources/voight-quaternion-algebras-author.pdf).

A nontrivial difference of two of these \(\ell\) classes has a
primitive integral representative of norm
\(\prod_p p^{|v_{p,j}-v_{p,k}|}\). By (CO13c) its log norm is
at least \(\frac{2}{\ell}\log(q^n\sqrt{|d_K|}/2)\).
For \(\ell\) real numbers in an interval of length \(\delta\),
the sum of the \(\binom{\ell}{2}\) distances is at most
\(\lfloor\ell^2/4\rfloor\delta\). This follows by maximizing a
convex function over the interval in each variable and then
counting cross-pairs at the two endpoints. Sum the pair bounds
with weights \(\log p\). Since \(\ell\) is odd, this gives
\[
                  L\ \ge\
          \left(q^n\sqrt{|d_K|}/2\right)^{4/(\ell+1)} .
 \tag{CO13d}
\]
In particular the sufficient condition
\(q^{(n-2)/2}>4(n-1)s_Y\) for the single-graph spectral
argument of (CO13a) fails on such a refinement for
\(\ell=3,5,7\). The argument concerns a common stabilizer
built from these away-from-\(q\) representatives.

For fixed \(K,q,r\) with \(q\nmid r\), Ridout's \(q\)-adic Roth
theorem improves (CO13c) asymptotically to
\[
                  N\mathfrak a\gg_{K,q,r,\epsilon}q^{(1-\epsilon)n}.
 \tag{CO13e}
\]
To see this, choose a fixed integral ideal \(\mathfrak c\)
prime to \(q\) for each possible image of the ring class in
\(\mathrm{Cl}(K)[r]\), and write
\(\mathfrak a=(\beta)\mathfrak c\),
\(\mathfrak c^r=(\delta)\).
Since \(\delta\beta^r\in\mathcal A_{n,q}^\times\),
Hensel's lemma applied at the \(q\)-adic unit
\(z=\beta/\bar\beta\) gives
\[
 \zeta^r=\bar\delta/\delta,\qquad
 |z-\zeta|_q\le q^{-n},\qquad \zeta\in K_q.
\]
The derivative is a unit. The norm
\(\zeta\bar\zeta\) is an \(r\)-th root of unity congruent to
one modulo \(q\), hence equals one.

This root \(\zeta\) cannot be in \(K\). Otherwise Hilbert 90
gives \(\zeta=\gamma/\bar\gamma\) with \(\gamma\in K^\times\),
which can be made a unit at \(q\) by multiplying by a rational
power of \(q\). Then \(\delta\gamma^r\) is rational, and as in
(CO13c) the ideal \((\gamma)\mathfrak c\) represents the
trivial ring class. But
\((\beta/\gamma)/\overline{(\beta/\gamma)}\equiv1\bmod q^n\)
says that \(\beta/\gamma\) is scalar modulo \(q^n\),
since \(\omega-\bar\omega\) is a \(q\)-unit. Thus
\(\mathfrak a\) represents that same trivial class.

Write \(\beta=(x+y\omega)/C\) with fixed \(C\) clearing the
denominators of \(\mathfrak c^{-1}\).
Then the heights of \(x/y\) and \(y/x\) when defined are
\(O_{K,\mathfrak c}(\sqrt{N\mathfrak a})\), by the norm
formula in the imaginary quadratic field. For \(n\) large
enough in each of the finitely many root branches the
Möbius relation between \(z\) and \(x/y\) gives
\[
 \left|x/y-\frac{\omega-\zeta\bar\omega}{\zeta-1}\right|_q
 \ll_{K,q,r}q^{-n}.
\]
Here \(y\ne0\) since \(z=1\) would otherwise, and
\(\zeta\ne1\). The displayed limiting number is fixed by
\(q\)-adic conjugation because \(\zeta\bar\zeta=1\).
It is algebraic irrational in \(\mathbb Q_q\), since
rationality would imply \(\zeta\in K\). Ridout's theorem
bounds the left side below by a positive constant times
the height of \(x/y\) to the power \(-2-\eta\) for each
\(\eta>0\). There are finitely many \(\mathfrak c,\zeta\)
for fixed \(K,q,r\); this yields (CO13e) after shrinking
\(\eta\). The bound is ineffective. It shows that the
stated sufficient spectral inequality fails at all
sufficiently large depths even for one nontrivial marked
odd torsion translation of fixed order.
[Ridout, The p-adic generalization of the Thue–Siegel–Roth theorem](https://doi.org/10.1112/S0025579300001339) ·
[Bugeaud–Kekeç, Theorem 1.3, precise height formulation](sources/bugeaud-kekec-mahler-p-adic.pdf).

## An exact comparison using two auxiliary primes

Choose \(K\) of prime discriminant \(-r\), with
\(r\equiv7\bmod8\), preserving the prescribed splitting at
all primes of \(R\). This is possible by the Chinese remainder
theorem and Dirichlet's theorem, choosing \(r\nmid R\).
Choose two distinct inert auxiliary primes \(q_1,q_2\nmid Rr\),
both \(1\bmod4\); Dirichlet's theorem supplies them from the
nonsquare residues modulo \(r\).
For sufficiently large \(n_1,n_2\) put
\[
                   d_*=\operatorname{lcm}\big(
                     d_{\rm prim}(K,q_1,n_1),
                     d_{\rm prim}(K,q_2,n_2)\big).
\]
Every odd coefficient prime is covered by (CO13) in at least
one tower, and \(2\) is covered in both. In either tower the
lower bound \(e^{\rm prim}_\ell\ge v_\ell(i_5)\) holds by the
constant subtraction argument. For
\(\ell\nmid h_K q_j(q_j+1)\) the elementary Fourier bound
already gives equality. Thus beyond the coefficient prime
\(2\), only odd primes dividing \(h_K(q_j+1)\) other than
\(q_j\) require a depth threshold from (CO13). Therefore
\[
                      d_*=\frac{H}{\gcd(H,i_5^2)} .
\tag{CO14}
\]
The factor \(\gcd(H,i_5^2)\) is absolutely bounded for the
fixed-level Frey family. Hence the sharp \(R^{2+\epsilon}\)
bound for this lcm at sufficiently large depths is equivalent
to full rational abc. There is also a one-orbit version if one
permits the choice of \(q\) to depend on \(H\), by choosing
one inert \(q\nmid RHr\) with \(q\equiv1\bmod4\).
At sufficiently large depth the individual \(d_{\rm prim}\)
then satisfies (CO14) in place of the lcm.

This removes the class-number loss for the unbounded-depth
comparison. The effective comparison (CO10) still bounds the
discriminant and depth in terms of \(R\). Equation (CO13a)
controls the depth at \(2\) in terms of the chosen \(r,q\)
and \(s\). The general depth in (CO14) and the sharp
Petersson-normalized denominator bound remain open. An
unbounded ratio of \(d_*\) to
\(R^{2+\epsilon}\) at a fixed positive exponent slack would
disprove abc because \(d_*\mid H\).

## What unmarked Hecke power traces can determine

The full sequence of power traces of a regular adjacency
operator can fail to determine even the prime support of a
primitive eigenline's projector denominator. The failure
persists for symmetric integral adjacency matrices with the
same Ramanujan bound and nonbacktracking recurrence as (CO2).

Let \(\ell=173\), \(v_0=(1,-1,0,0)^t\) and
\(v_1=(165,-165,52,-52)^t\). These are primitive integral
vectors of coordinate sum zero with
\[
                    v_0^t v_0=2,\qquad v_1^t v_1=2\ell^2 .
\]
Choose a prime \(q\equiv7\pmod 8\) with \(q>4\ell^4\), and put
\(m_0=(q+1)/4\). With \(J\) the all-ones matrix of size four,
define
\[
             A_0=m_0 J+2\ell^2 v_0 v_0^t,\qquad
             A_1=m_0 J+2v_1 v_1^t .
\]
Both matrices are positive and symmetric with row sum \(q+1\)
and even diagonals. They are adjacency matrices of connected
regular multigraphs, counting each loop twice on the diagonal.
Each has spectrum \(q+1,4\ell^2,0,0\), and
\(4\ell^2<2\sqrt q\). The line for \(4\ell^2\) is spanned by
\(v_i\) for \(A_i\).

Every polynomial in the adjacency operator has the same
trace for the two graphs. This includes the sphere
polynomials and the polynomials giving the sums of powers of
the roots of \(T^2-\lambda T+q\), since the latter satisfy
the recurrence \(p_0=2\), \(p_1=\lambda\),
\(p_j=\lambda p_{j-1}-q p_{j-2}\). However the projectors
\(v_iv_i^t/(v_i^tv_i)\) have respective denominators \(2\)
and \(2\ell^2\) on the integral coordinate lattice.
On the integral degree-zero lattice both coordinate-difference
gcds are one, so integral degree-zero vectors pair with each
\(v_i\) to give every integer. The two projector denominators have
different \(173\)-parts even on degree zero.

This abstract multigraph example concerns unmarked traces
of one good operator and its recurrence. For Frey modules,
integral Hecke structure or toric periods can supply arithmetic
information beyond those traces.
