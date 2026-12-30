# Translation and jets in the Kummer order estimate

**Lemma (Auxiliary curve below the square root).**
Fix \(0<\delta<1/2\) and an even integer \(r\ge48\) large enough that
\[
           (1/2-\delta)(2+9/(5r))<1.
\]
Use the first abscissae of \(T^i\), \(1\le i\le r\), as in
[Independent maps on a fixed surface](HECKE_KUMMER_SMALL_ORDERS.md#independent-maps-on-a-fixed-surface).
Suppose \(H\to\infty,\ H\le p^{1/2-\delta}\). For a specified list
of integers \(H^{0.999}\le n_i\le H\), consider ordinary input pairs
of abscissae whose indicated translates are ordinary and whose
first points there are killed by the respective \(n_i\). All but
\(O(H^{2\theta})\) of these pairs lie on a plane curve of degree
\(O(H^\theta)\), where
\[
                 \theta=11/10+9/(5r)\le91/80 .
\]
Constants and the finite prime exclusions may depend on the fixed
\(r\). There is no uniform bound as \(\delta\to0\) and no estimate
here on the number of possible lists.

The proof replaces the inseparable-degree test in the
[small-order graph argument](HECKE_KUMMER_SMALL_ORDERS.md#a-graph-nonvanishing-estimate).
A family tangent to the horizontal fields after translation is
defined over the field of \(p\)-th powers. We test this family by the
original equation near the zero section. Its coefficients, through
enough orders to detect a whole component, can be put in a single
space of sections of degree less than \(p\) on a curve in the base.
Independence over \(p\)-th powers then forces a fixed family of
translates in the original equation.

## The graph and a maximal family of translates

Work over \(k=\overline{\mathbb F}_p\). Keep \(S,D,A_0=E^r,Q\)
and \(g=([n_i]f_i)_i:S\to A_0\) from the linked proof, with this
fixed \(r\) in place of 48. The construction there uses only a
fixed finite list of powers. In particular the distinct translated
trisections give independent signs and the pair projections are
dominant. Put
\[
 b=\lfloor H^{9/(5r)}\rfloor,\quad a=b^{r/2},\qquad
 L=aD+bQ\quad\text{on }V=S\times A_0.
\]
Here \(a\asymp H^{9/10}\), and
\[
                    b^{r+1}+a+bH^2=o(p).                       \tag{1}
\]
We prove that no nonzero section \(P\) of \(L\) vanishes along the
graph of \(g\).

Suppose such a section exists. Define the closed set
\[
 I=\{w\in A_0:P(s,g(s)+w)=0\ \text{for all }s\in S\}.
\]
It is an intersection of closed sets, contains zero and is proper
since \(P\ne0\). Choose a component \(W\) of largest dimension among
the components of \(I\) containing zero. Write
\(\Phi(s,y)=(s,g(s)+y)\) and \(B=\Phi(S\times W)\). Both lifted
fields in the graph argument are tangent to \(B\).

Apply the induction of
[Cutting the limiting tangent planes](HECKE_KUMMER_SMALL_ORDERS.md#cutting-the-limiting-tangent-planes)
starting with \(P\), requiring each selected component to contain
\(B\) in place of the graph. This gives an integral \(Z\) containing
\(B\), tangent to both lifted fields at its generic point, of
codimension \(1\le c\le r-\dim W\). With \(d=r+2-c\) it satisfies
\[
 Z\cdot D^u Q^{d-u}\ll a^{2-u}b^{c+u-2}
       \quad(0\le u\le2,\ 0\le d-u\le r).                       \tag{2}
\]
Moreover \(P\) vanishes on \(Z\), since the first perturbed equation
specializes to \(P\) throughout the nested complete intersections.

Here are the changes in that induction. In the first perturbation
choose a component through the generic point of \(B\). For the
second assertion on limiting planes, over generic \(s\) prescribe
the \(A_0\) coordinate \(g(s)+w\) for generic \(w\) of \(W\), extending
the field to \(k(S\times W)\). The chosen special Gauss component
surjects onto the selected component by properness. The fibre of
planes is still cut out by linear equations prescribing that
coordinate in the fixed embedding, so the closed point and the
lifting branch each have degree \(O(b^r)<p\) in their respective
steps by (1). The coefficientwise derivatives now give all tangent
directions of \(B\), since \(S\times W\) is generically smooth and
the residue extension is separable. Thus the same Plücker test
vanishes over the generic point of \(B\) while being generically
nonzero on the Gauss component if a lifted field is not tangent.
The perturbation of that test and projection give a new component
containing \(B\). At equality of dimensions the component is \(B\)
and the induction stops. These steps use the generic-base degree
bound \(O(b^r)\), with no factor from the degree of \(g\).

## Descent on the base

Put \(Z_0=\Phi^{-1}Z\). Its generic fibre over \(K=k(S)\) has
dimension \(r-c\) and degree \(O(b^c)\) against \(Q\), by (2)
with \(u=2\) and translation invariance of degrees. It is defined
over \(K^p\). Indeed the ideal of \(Z_0\) over \(K\) is stable
under derivations of \(K\) acting on coefficients alone. The
two horizontal fields span these derivations, and vanishing
of a derivative at the generic point suffices by integrality.
In a fixed projective embedding take the reduced echelon basis
of each degree of the homogeneous ideal. Differentiating a row
gives another member of that space with all pivot entries zero,
so every entry is killed by the derivations. The common constant
field is \(K^p\), by a separating transcendence basis over the
perfect field \(k\). This proves the assertion, including for
scheme-theoretic equations before taking geometric components.

We will show that every geometric component of this generic
fibre through zero lies in \(I\) after scalar extension. Use a
general smooth integral hyperplane curve \(C\) in \(S\) of fixed
sufficiently ample class. Take the geometric generic member of this
system, extending the algebraically closed constant field accordingly.
Denote the constants again by \(k\) and use \(K_C=k(C)\). The
generic point of this curve maps to the generic point of the
original surface by dominance of the incidence variety, so the
fibre over \(K_C\) is obtained by field extension and retains the
equations over \(K_C^p\). The genus and all degrees on \(C\) of
fixed classes are bounded independently of \(H,p\).

## Translating a section through finitely many orders

Restrict \(\Phi^*L\) to \(C\times A_0\), and denote its restriction
along \(C\times\{0\}\) by \(M\). Thus
\(\deg M=O(a+bH^2)\) by the degrees of the fixed maps and of
multiplication on \(E\). Write the bundle on the product as
\({\rm pr}_C^*M\otimes F\), so \(F\) is trivialized along zero.
Let \(\mathfrak m\) be the maximal ideal at zero on \(A_0\).
Choose an effective divisor \(D_C\) on \(C\) of fixed degree
greater than \(2g(C)\). For
\[
                  J=\lceil C_1 b^{r+1}\rceil
\]
with a sufficiently large fixed \(C_1\), the inverse frame at
zero lifts to a section of \(F^{-1}(J D_C)\) on
\(C\times\operatorname{Spec}(\mathcal O_{A_0,0}/\mathfrak m^{J+1})\),
with poles interpreted on the base. Indeed at step \(j\) include
the preceding lift into the twist by \(jD_C\) and lift it one
order further. The obstruction lies in
\[
        H^1(C,\mathcal O_C(jD_C))\otimes_k
                        \mathfrak m^j/\mathfrak m^{j+1}=0
                  \qquad(1\le j\le J).
\]
Off \(D_C\) this section is a frame because it is a unit modulo
the nilpotent ideal. This procedure charges only \(O(J)\)
additional pole degree, even for the translated bundle.

Multiplying \(\Phi^*P\) by this section gives a truncated expansion
\[
                  \sum_\nu e_\nu(t) R_\nu(y),                   \tag{3}
\]
where the \(e_\nu\) form a basis of \(H^0(C,M(JD_C))\) and
\(R_\nu\in\mathcal O_{A_0,0}/\mathfrak m^{J+1}\) have constant
coefficients. The bundle has degree less than \(p\) by (1).
The \(e_\nu\) are linearly independent over \(K_C^p\) in the
generic fibre of this line bundle. Choose the basis adapted to
vanishing at a point of \(C\). Its distinct orders lie between
zero and the degree, hence are distinct modulo \(p\).
Nonzero coefficients from \(K_C^p\) preserve these distinct
residues, preventing cancellation of the least order.

On the jet at zero of the generic fibre of \(Z_0\), expression
(3) vanishes. The quotient defining this jet is obtained from
a vector space over \(K_C^p\) by extension to \(K_C\), by the
descent above. In a basis over \(K_C^p\) the independence just
proved forces every \(R_\nu\) to vanish on the jet separately.
Consequently for a second generic point \(t'\) of the same curve,
independent over its constants, the section
\[
                     y\longmapsto P(t',g(t')+y)
\]
vanishes through order \(J\) on the fibre at \(t\), since the
frame used at \(t'\) is invertible in the jet algebra at zero.

Consider a geometric component of that fibre through zero. Its
degree is at most \(C_2 b^c\) with fixed \(C_2\). If its dimension
is positive and this section is nonzero on it, slice the component
by general hyperplanes through zero to a curve through zero
on which the section is nonzero. Indeed the hyperplanes through
zero cut the proper zero set to dimension at most zero after
these slices, and some curve through zero remains by dimension.
On a normalized branch above zero the vanishing order is at
least \(J+1\), whereas the degree of the restricted bundle is
at most \(C_2 b^{c+1}\). This contradicts the choice of \(C_1>C_2\).
A zero-dimensional component through zero satisfies the conclusion
directly.

The incidence of a hyperplane member with two points on it
dominates \(S\times S\), since general distinct points impose
two independent linear conditions and the system is sufficiently
ample. Off the diagonal the hyperplanes through the pair form a
projective bundle, whose generic member with the two marks is
obtained by taking the generic hyperplane and two generic points
on it. Hence \(t,t'\) above give a generic pair on the original
surface. Vanishing on every component through zero descends from
the extension field to this generic pair. Fixing a geometric generic
first point, the second is still generic over its algebraic closure,
so closedness gives vanishing for every second point. This proves
the asserted containment in \(I\).

## Conclusion and degree bound

The generic fibre contains \(W\), so it has a geometric component
containing \(W\) and in particular zero. All geometric components
have dimension \(r-c\). By containment in \(I\) and maximality,
\(r-c\le\dim W\). Thus \(Z=B\). Now the addition-cycle calculation
in [Excluding an invariant component](HECKE_KUMMER_SMALL_ORDERS.md#excluding-an-invariant-component)
applies directly. For \(c\ge2\) it gives
\(Z\cdot Q^d\gg H^{4-0.004}\) against
\(O(a^2 b^{c-2})=O(H^{3.6})\) in (2). For \(c=1\) it gives
\(Z\cdot DQ^{d-1}\gg H^{2-0.002}\) against \(O(a)\).
This proves nonvanishing.

Finally apply [From the graph to a plane curve](HECKE_KUMMER_SMALL_ORDERS.md#from-the-graph-to-a-plane-curve).
The section space has dimension \(\gg a^2 b^r=a^4\) and the
derivative conditions through order less than \(m=\lfloor\kappa a\rfloor\)
cost \(O(m^2(a+m)^2)\) for small fixed \(\kappa>0\), with \(m<p\).
The resulting plane divisor has degree \(N=O(a+bH^2)\), with
multiplicity at least \(m\) at the indicated points off fixed curves.
Its components of multiplicity at least \(m/2\) and the fixed curves
have total reduced degree \(O(1+N/m)=O(H^\theta)\). The polar
and intersection estimate there leaves \(O((N/m)^2)\) other
points, as claimed. \(\square\)

This is an internal written argument. The limiting-plane construction,
the finite-jet descent and the use of two generic marks require
mathematical review. No finite computation is used to establish them.
