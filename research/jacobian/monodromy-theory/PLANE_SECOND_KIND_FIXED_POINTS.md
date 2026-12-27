# Nonzero periods of the second kind from fixed points

A differential of the second kind has zero residues. A primitive
would still have to take compatible values at its regular points.
For an eigenform of a finite automorphism, fixed points can force
too many zeros of a putative primitive. The automorphism need only
act on a **single completed level**. It need not extend to an
automorphism of the source plane.

We use this to give smooth plane submersions for which the time
form has a genuine pole of unbounded order, all the residues of
both \(y\,dx\) and the time form vanish, and the time form belongs
to a space of arbitrarily many independent second kind classes on
**every** level. The pole itself precludes the argument by
holomorphicity of the time form.

## A point count on the completed curve

**Lemma PlaneEigenformZeros.**
Let \(C\) be a smooth connected complete complex curve,
\(\sigma\) an automorphism of finite order \(r\), and \(\eta\ne0\)
a meromorphic differential of the second kind with
\(\sigma^*\eta=\chi\eta\). Let \(S\) be any set of regular points
of \(\eta\) such that at each \(p\in S\) some power \(\sigma^i\)
fixes \(p\) and \(\chi^i\ne1\). If
\[
          \sum_{p\in S}(1+\operatorname{ord}_p\eta)
               > \sum_{p\ {\rm pole}}(-1-\operatorname{ord}_p\eta),
                                                                    \tag{1}
\]
then \(\eta\) has a nonzero class in \(H^1_{\rm dR}(C)\).

If \(dQ=\eta\), replace \(Q\) by
\(r^{-1}\sum_{i=0}^{r-1}\chi^{-i}(\sigma^i)^*Q\).
This preserves its derivative and imposes \(\sigma^*Q=\chi Q\).
Each point in \(S\) forces \(Q(p)=0\), with the order on the left
of (1). Its pole degree is precisely the right side, impossible.
The identification with nonvanishing of the complete curve class
uses the [second kind criterion](KELLER_LEADING_PAIR_DE_RHAM_OBSTRUCTION.md#the-affine-and-complete-curves).
In particular some period is nonzero. Distinct eigenvalues give
independent classes whenever each passes (1), by projection to the
separate characters.

## A family with a single pole and many independent classes

**Theorem PlaneSecondKindFamily.**
For integers \(r\ge4,\ k\ge2\) put
\[
 b=k r(r-1)-1,\qquad N=r+b,\qquad d=N-1,\qquad
 w=x^d+x^{d+r}y .
\]
Define
\[
       P=\frac{w^r(w-1)^b}{x^{rN}}+
                         \frac{1-(N/b)w}{x^r}.                   \tag{2}
\]
This is a complex polynomial submersion with every fibre
irreducible. On the smooth completion \(C_t\) of each fibre
\(P=t\), all residues of \(y\,dx\) vanish. Put
\(dP\wedge\omega=dx\wedge dy\). On **each** \(C_t\), the forms
\[
           \eta_j=x^j\omega,\quad 0\le j\le b-3
\]
have zero residues and linearly independent de Rham classes.
Each has just one pole, of order
\[
                       1+b(d-1-j)-rd .                          \tag{3}
\]
In particular the unweighted time class is nonzero on every level.
The corresponding polynomial equations \(J(P,Q)=G(x)\) are
impossible for all nonzero linear combinations of these \(x^j\).

### The affine curves

Use \(w=x^d(1+x^r y)\) and \(b\) odd. The bracket after factoring
\(x^{-r}\) from (2) is
\((1+x^r y)^r(w-1)^b+1-(N/b)w\). Since \(d>r\), its constant
terms cancel and \(P(0,y)=-ry\). On \(x\ne0\) put
\[
 z=x^{-r},\qquad U=w/x^r,\qquad V=U-z,\qquad
 H(U,V)=U^r V^b-(r/b)U-V,\qquad F(U,z)=H(U,U-z).
\]
Then \(P=H(U,V)\), and \(U,V\) are local coordinates because
\(z_x=-r x^{-r-1}\), \(U_y=x^d\). At any critical point of \(H\)
both variables are nonzero and the two derivative equations give
\(U^{r-1}V^b=U^r V^{b-1}=1/b\). This would require \(U=V\), outside
the chart. Together with the restriction at zero this proves
smoothness.

We verify irreducibility of \(H-t\) for all \(t\). Recall that
Newton polygons of factors add as Minkowski summands, since initial
forms in each direction multiply without cancellation. Each oriented
side in a summand contributes a nonnegative portion of the matching
side of the sum. A segment summand requires parallel opposite sides,
absent here. A point summand gives only a monomial factor and neither
variable divides \(H-t\).

For \(t=0\) the polygon is a triangle with a side of lattice length
one between \((1,0),(0,1)\). Any two-dimensional summand would
require all three directions, so there is no nontrivial splitting.
For \(t\ne0\) the oriented sides are
\[
   (1,0),\quad (r-1,b),\quad (-r,1-b),\quad (0,-1).
\]
The two unit sides must go intact to summands, and a polygon cannot
close using just the two oblique directions. Hence a splitting
would include a summand with the first side but not the last.
If its portions of the oblique sides are \(p,q\) respectively,
closure gives
\[
          1+(r-1)p-rq=0,\qquad bp=(b-1)q,
          \qquad p=(b-1)/d,\quad q=b/d.
\]
The height \(bp=b(b-1)/d\) must be integral. But
\(b(b-1)\equiv r(r-1)\pmod d\), with \(0<r(r-1)<d\).
This proves irreducibility.

The polynomial \(F(U,0)=U^N-(N/b)U\) has simple critical points
with distinct values, so \(F(U,0)-t\) has at most one multiple
root, necessarily double. A simple root gives a point of the base
curve with local parameter \(z\). Hence adjoining \(1/x\) with
\((1/x)^r=z\) has degree \(r\) by Eisenstein. The pullback on
\(z\ne0\) is irreducible, since the monic equation defines a free
algebra injecting into its generic localization. No component is
supported on \(x=0\).

### Fixed points above the diagonal

We have
\[
                   \eta_j=-x^{j-d}\frac{dx}{F_U(U,z)} .
\]
At a simple root over \(z=0\) the cover has one point, with \(x\)
of pole order one. At a double root \(U_0\) both derivatives of
\(H\) vanish on the diagonal. Its Hessian has determinant
\[
              rb(1-N) U_0^{2N-4}\ne0 .
\]
Also \(F_{UU}\ne0\) there. Thus there are two branches with parameter
\(z\) and \(F_U\) of order one on each. Indeed substituting
\(U=U_0+zv\) and dividing by \(z^2\) gives two distinct simple
roots in \(v\) at zero, and implicit lifting gives these branches.
Together they account for the double root. The cover again has one
point per branch with \(x\) of pole order one.

The resulting \(N\) points are fixed by the deck action
\(\sigma:x\mapsto\zeta x\) fixing \(U,V\), with \(\zeta\) a primitive
\(r\)-th root. On the completed curve this is an automorphism by
the function field description. We have
\[
 \sigma^*\eta_j=\zeta^{j+1-d}\eta_j,\qquad
 \operatorname{ord}\eta_j=
 \begin{cases}
       d-j-2 &\text{over a simple root},\\
       d-j-r-2 &\text{on either branch of a double root}.
 \end{cases}
\]
Both orders are nonnegative in the indicated range. The character
is nontrivial exactly for \(j\not\equiv r-3\pmod r\), since \(d\equiv-2\bmod r\).
At these points \(y=x^{-d}U-x^{-r}\), so \(y\,dx\) is regular.
The relation \(F(U,z)=t\) is monic in \(U\), so over finite nonzero
\(x\) there are no other points at infinity.

### The pole over zero

At \(x=0\) the equation for \(w\) is
\[
       w^r(w-1)^b+x^{rd}\big(1-(N/b)w-tx^r\big)=0 .              \tag{4}
\]
At \(w=0\) set \(w=x^d h\). Dividing by \(x^{rd}\) gives the
\(r\) distinct initial roots \(h^r=1\), lifting as series in
\(x^d,x^r\). Thus \(x\) is a local parameter and
\(y=x^{-r}(h-1)\) has no \(x^{-1}\) term. Here \(P_y\) is a unit
by the same simple root equation, so all \(\eta_j\) are regular.

At \(w=1\) use \(x=s^b,\ w=1+s^{rd}h\). After division by
\(s^{brd}\) in (4), the initial equation is
\(h^b=r/b\). Its simple roots lift as series in \(s^{rd},s^{br}\).
Since \(\gcd(b,rd)=\gcd(b,r(r-1))=1\), rotating \(s\) by \(b\)-th
roots of unity permutes all these expansions transitively. They
give one point with uniformizer \(s\). These branches and the
preceding \(r\) branches exhaust the degree \(N\) equation in \(w\).

In \(P_y\) the first summand from differentiating (2) is a unit
times \(x^{d-rd/b}\) and the other summand has order that of
\(x^d\). This proves (3) by \(\eta_j=-x^j dx/P_y\).
The order in (3) exceeds one since \(b(d-1-j)-rd\ge b-r(r-1)>0\). There is
only one pole, so its residue is zero by the residue theorem.
All other residues of \(y\,dx\) were seen to vanish, hence its
residue here vanishes as well.

### Reduction of an entire character

It suffices to prove independence within each character. Use
\[
  \Omega=\frac{dU}{H_V}=\frac{dz}{F_U},\qquad
  \eta_j=\frac1r z^{(b-2-j)/r}\Omega,\qquad
  z^{1/r}=1/x .
\]
The first equality follows from \(F_z=-H_V\) and \(dF=0\)
on the curve. A nonzero combination in one character thus has the
form
\[
                   z^\nu p(z)\Omega,\qquad
    0\le\nu<1,\quad r\nu\in\mathbb Z,\quad h=\deg p,\quad
          1\le r(h+\nu)\le b-2 .                                  \tag{5}
\]
Its character is \(\zeta^{-r\nu}\). In the case \(\nu=0\) the
constant term of \(p\) vanishes. The reduction will subtract exact
differentials without introducing poles away from the single point
over \(w=1\), denoted by \(D\).

Set \(c=r/b\) and \(Y=H_V\partial_U-H_U\partial_V\). For any
polynomial \(Q\) in \(U,V\), \(dQ=(YQ)\Omega\) along the curve.
For integers \(i,l\ge1\) put \(M=ib-lr,\ A=c(M+l),\ B=M-i\).
Using \(U^r V^b=cU+V+t\) gives
\[
        Y(U^i V^l)= U^{i-1}V^{l-1}(A U+B V+Mt).                   \tag{6}
\]
At \(D\) the orders of \(U,V,z,\Omega\) are respectively
\[
                  -rb,\quad r(r-1),\quad -rb,\quad r(r-1)-1 .
\]
Indeed \(w-1\) has order \(rd\) and \(H_V\) has order \(-rd\).
At the \(r\) points over \(w=0,x=0\), the orders of \(U,V,z\)
are \(b-1,-r,-r\). Thus each function \(z^\nu U^i V^l\) with
\(i,l\ge1,\ l\le h\) is regular there, as
\(b-1-r(h+\nu)\ge1\). It is regular everywhere else off \(D\)
as well. At the \(N\) fixed points its order is at least \(r\nu\).

### The trivial character

For \(\nu=0\), use (6) to eliminate all positive powers of \(U\)
from \(p(U-V)\), proceeding in descending total degree and then
descending \(U\)-degree. For \(U^i V^{l-1}\) of degree at most \(h\)
we have \(l\le h\), \(M\ge b-rh\ge2\) and
\(B=i(b-1)-lr\ge1\), so \(A,B>0\). Up to terms of lower degree
this replaces the monomial by \(-(B/A)U^{i-1}V^l\). In degree \(h\)
the terms of \((U-V)^h\) therefore all give the same sign at \(V^h\).
The resulting form is \(q(V)\Omega\) with \(\deg q=h\), nonzero
since \(V\) is nonconstant. It is regular at \(D\) by the displayed
orders. Elsewhere it is regular by (5) and regularity of all
subtracted primitives there. In particular this reasoning also works
above a node of \(H=t\), where \(\Omega\) alone may have poles.
The resulting nonzero holomorphic form cannot be exact.

### Nontrivial characters

For \(\nu>0\), factor out \(z^{\nu-1}\Omega\), so the initial
polynomial is \(z p(z)\) of degree \(h+1\). The exact differential
\(d(z^\nu U^i V^l)\) contributes in this expression
\[
        zY(U^i V^l)+\nu U^i V^l Yz .
\]
After the same substitution as in (6), the homogeneous terms of
degree \(i+l\) are
\[
 U^{i-1}V^{l-1}
 \left((A+\nu r)U^2+
       (B-A+\nu(b-1+(r-1)c))UV-(B-\nu r)V^2\right).                 \tag{7}
\]
Indeed \(Yz=H_V+H_U\), and the quadratic part contributed after
extracting \(U^{i-1}V^{l-1}\) from \(U^iV^l Yz\) is
\((bU+rV)(cU+V)-(1+c)UV\). All remaining terms have lower degree.

For \(i+l\le h+1\), the three coefficients in (7) have signs
\(+, +, -\). We have \(B-\nu r\ge b-1-r(h+\nu)\ge1\).
For \(B-A\), it suffices to take \(i=1,\ l=L=(b+1)/r-1\),
since \(h\le L\), increasing \(i\) increases \(B-A\) and increasing
\(l\) decreases it. There \(B=r-2\) and
\(A=1+(r-1)^2/b<2\). This proves the signs.

Eliminate every power \(U^a\) with \(a\ge2\), using (7) with
\(i=a-1,\ l\) one more than the accompanying \(V\)-exponent,
in the same descending order. In degree \(h+1\) the original top
part cannot lie in the span of the eliminated rows. To see this,
write a linear functional as values \(s_a\) on
\(U^a V^{h+1-a}\). Start with \(s_0=1,\ s_1=-1\).
For \(i=1,\ldots,h\), with \(l=h+1-i\), annihilate the row by
\[
 (A+\nu r)s_{i+1}
  =-(B-A+\nu(b-1+(r-1)c))s_i+(B-\nu r)s_{i-1}.
\]
The signs alternate strictly, so evaluation on
\((U-V)^{h+1}\) is nonzero. This also covers \(h=0\).

We are left with a differential
\[
                  z^{\nu-1}\big(U a(V)+b_0(V)\big)\Omega
\]
whose polynomial factor has degree \(h+1<N\) and is nonzero.
It remains nonzero on the curve by irreducibility of \(H-t\)
of degree \(N\). At \(D\), the orders above bound the pole degree
of any primitive by
\[
                      \max(0,rb\nu-r(r-1)).
\]
There are no other poles. At each fixed point the original form
has order at least \(r\nu-1\), even over a double root, since
\(d-j-r-2=b-3-j\) there. Every subtracted differential satisfies
the same bound. The remaining form is still in the nontrivial
character. Consequently (1) would require a primitive with zero
degree at least \(Nr\nu>rb\nu\), impossible. This proves independence
for every character and finishes the theorem.

The family has an affine linear restriction on a source line.
[Gwoździewicz's one-line theorem](../../hessian/hc4-triangular-graphs/sources/gwozdziewicz-alg-geom-9305008v1.pdf)
already rules out a Keller counterexample here. The conclusions
about every completed level and the independent second kind classes
concern the differentials themselves. For a general plane submersion
there is no assumption that a completed fibre carries a nontrivial
automorphism or that its time form is an eigenform.
