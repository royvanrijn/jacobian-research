# Twisted periods for positive discriminants split at three

The auxiliary discriminant \(5\) puts the periods for split \(D\) on
the nonsplit surface of [M78](MAEDA_TWIST_THREE.md). The coefficient
at index one is a unit after period normalization. Every other
fundamental split index has zero residue. Its next term depends
on **two** Hecke eigenvalues. Neither division by three nor changing
to a split reference such as 13 always recovers a class number.

## The comparison

**Theorem M80 (Twisted comparison at all precisions).**
Let \(D>1\) be positive fundamental with \(D\equiv1\bmod3\).
Let \(f\) be a normalized level-one cusp eigenform of weight
\(k=2w\ge12\) divisible by four, and \(c_f(n)\) the coefficients
of a nonzero corresponding plus eigenform. Put \(m=w-1\).
At any prime over three use the completed Hecke field with ring
\(\mathcal O\), uniformizer \(\pi\), and \(v(3)=1\). Set
\[
 x=2^{-m}a_2(f)-3,\qquad y=7^{-m}a_7(f)-8,\qquad
 I_f=(x,y)\mathcal O,\qquad R_D=c_f(D)/c_f(1).
\]
Then \(0\ne I_f\subseteq3\mathcal O\). There is an explicit
\(b_D\in\mathbb F_3\) given by one fixed table on forms modulo 27
and genus-weighted edges of discriminant \(5D\), such that
\[
 R_D\equiv h(-3D)x+b_D y\pmod{3 I_f}.                         \tag{153}
\]
Any integral lift of the residue gives the same congruence.
In particular if \(3\nmid h(-3D)\) and \(v(x)<v(y)\),
the valuation is \(v(x)\) and \(R_D/x\) reduces to \(h(-3D)\).
A zero first term requires further precision.

More precisely let \(s_\delta\in1+3\mathbb Z_3\) solve
\(s_\delta^2\delta=-4\) for \(\delta=5,5D\).
There are series \(F_D\in(X,Y)\mathbb Z_3[[X,Y]]\), independent of
the weight, with
\[
 (s_{5D}/s_5)^m R_D=F_D(x,y),\qquad
 F_D\equiv h(-3D)X+b_DY\pmod{(3,X,Y)(X,Y)}.                  \tag{154}
\]
For \(3\nmid h(-3D)\) there is a series \(g_D\in Y\mathbb Z_3[[Y]]\)
such that \(v(R_D)=v(x-g_D(y))\), including infinity. The value
in (154) modulo \(\pi^j\) for any \(j\ge1\) is uniquely recovered
by the period equations on forms modulo \(3^{2j+1}\). This gives
a uniform way to take more digits when (153) cancels.

For every such \(f\), at least three of the four twists
\[
                         73,\quad85,\quad97,\quad193
\]
have nonzero central value. At each prime over three any two of
their ratios generate \(I_f\). All four lie outside
[Xue's (1.10)](https://arxiv.org/pdf/2612.44072#page=2).
The possible exception can depend on the eigenform.

## The auxiliary cycle and its normalization

Keep the half-cross convention \(Q=[a,b,c]\), the right action
\(Q*g=(Q\circ g)/\det g\), the period polynomial \(P\), and the
equations (A) of [M78.1](MAEDA_TWIST_THREE.md#a-period-congruence-at-three).
Write \(\mathcal Q=\{ac-b^2=1\}\) over \(\mathbb Z_3\).
For \(D\) as above or \(D=1\), put \(\delta=5D\).
On integral forms \(Q=aX^2+BXY+cY^2\) of discriminant \(\delta\),
let \(\omega(Q)=(r/5)\) for any represented integer \(r\) prime
to five, and zero if five divides all coefficients. This is
well-defined since a nonzero such form modulo five is a scalar
times a square. All contributing forms are primitive. Indeed
\(\delta\) is fundamental unless \(5\mid D\), in which case
\(\delta/25=D/5\) is fundamental and content five is killed.
The discriminant is always nonsquare.

For a function \(H\) on \(\mathcal Q\) write
\[
 \mathcal C_D(H)=\sum_{[Q]}\omega(Q)
        \sum_{e\in E(\gamma_Q\infty)} H(s_\delta Q\circ e).
\]
Use proper primitive classes, with the primitive Pell matrix and
edges from [M78](MAEDA_TWIST_THREE.md#passing-from-edges-to-shintani-cycles),
now using \(t^2-\delta u^2=4\). Fix the representatives and paths
when applying this notation to arbitrary functions. For \(D=1\)
this is evaluation at the single form
\(q_* = s_5[1,3/2,1]\equiv[19,15,19]\bmod27\), using the
translation by one on the form \(X^2+XY-Y^2\).

In [Bringmann–Guerzhoy–Kane (1.1), (3.1), (3.5)](https://www.mi.uni-koeln.de/Bringmann/Shintani.pdf#page=2)
the two discriminant powers cancel. For the precise relation use
[Kohnen, Math. Ann. 271 (1985), (7)](https://gdz.sub.uni-goettingen.de/iiif/image/gdz:PPN235181684_0271:00000246/full/1200,/0/default.jpg)
and [Theorem 3, (12)](https://gdz.sub.uni-goettingen.de/iiif/image/gdz:PPN235181684_0271:00000247/full/1200,/0/default.jpg).
At squarefree level 1 with even parameter \(w\), second index 5
fundamental and first index \(D\equiv0,1\bmod4\), the cycle sum
is proportional to \(c_f(D)\overline{c_f(5)}\) with the same
nonzero factor for all \(D\). No coprimality is required.
Kohnen orients towards \((-B+\sqrt\delta)/(2a)\), the attracting
point of \(\gamma_Q\), so our reversal changes all signs together.
See also [Casazza–de Vera-Piquero, §2.2, (9)–(13)](https://arxiv.org/pdf/1912.05655#page=7)
with trivial character and level 1. The reflected form represents
the same integers, and \(R\gamma_QR=\gamma_{Q\circ R}^{-1}\).
Hence the odd projection and cusp limit in M78 apply unchanged.

By M78.1 the projected polynomial has a unit at \(q_*\), since
\(\phi(15)=2\). Normalize \(P(q_*)=1\). Its residue is now
\(-\phi(b)\). The ratio of cycle sums is in the Hecke field by
[Xue (1.4)–(1.5) and Theorem 1.2](https://arxiv.org/pdf/2612.44072).
It survives the linear period projection. Homogeneity, applied
after projection, gives
\[
                     R_D=(s_5/s_\delta)^m\mathcal C_D(P).       \tag{155}
\]
In particular the denominator is the coefficient at **one**.
The extra unit on the right is 1 modulo three.

## An exact solution with zero twisted traces

At eigenvalues \(3,8\) there is a continuous integral solution
\(P_0\) of (A) on \(\mathcal Q\) with \(P_0(q_*)=1\).
To construct it work over \(\mathbb Z_3[i]\), \(i^2=-1\), and put
\[
 L_\pm(v)=a v_1+(b\pm i)v_2,\qquad
 A_Q(v)=\frac{1}{3i}\log\frac{L_+(v)}{L_-(v)},\qquad
 H_0(Q)=A_Q(\infty)-A_Q(0).
\]
Both factors are units on primitive vectors, by reduction modulo
three. The logarithm kills roots of unity and is the ordinary
series on principal units (equivalently take one eighth of the
logarithm of the eighth power). Conjugation fixes \(A_Q\), which
is integral and depends only on the line. In particular
\(H_0(Q)=-\log((b+i)/(b-i))/(3i)\), odd in \(b\). At \(b=3\)
the ratio after changing sign differs from one by an element of
valuation one, so \(H_0\) has a unit value.

For \(g\in\mathrm{GL}_2(\mathbb Z_3)\) the forms \(L_\pm\) for
\(Q*g\) are proportional to \(L_\pm\circ g\), respectively.
Indeed the ratio of second to first coefficient for the latter
is \((b'\pm i)/a'\) if \(Q*g=[a',b',c']\), by multiplication
by the conjugate of the first coefficient. The constants cancel
in a difference of potentials. Thus \(H_0(Q*g)\) evaluates the
potential difference from \(g0\) to \(g\infty\). This gives the
Manin relations and the exact Hecke eigenvalues \(1+\ell\)
by telescoping along the \(\ell+1\) paths in (A). The signs at
\(R\) and under negation also follow from the formula in \(b\).
The uniqueness calculation of M78.1 now makes \(H_0(q_*)\) a
unit. Divide by it to obtain \(P_0\).

For \(s_\delta Q\), the two linear forms are left eigenvectors
of \(\gamma_Q\) with respective eigenvalues
\(t/2\pm iu/s_\delta\). Hence the potential difference on the
path from \(\gamma_Q\infty\) to \(\infty\) is independent of
the class. For \(D>1\) the sum of the genus signs is zero, so
\[
                              \mathcal C_D(P_0)=0.              \tag{156}
\]

Here is a direct proof of the sign cancellation including shared
factors. The two nontrivial primitive characters \(\chi_5,\chi_D\)
are distinct. On units modulo \(20D\) their joint map is onto
\(\{\pm1\}^2\). By Dirichlet's theorem choose an odd prime \(p\)
away from \(5D\) with both signs negative. Each primitive form of
discriminant \(\delta\) has two isotropic lines modulo \(p\).
On the inverse image lattice of either line take an oriented
basis matrix \(g\) of determinant \(p\) and pass to \(Q*g\).
This is integral and primitive, since the discriminant is
unchanged and \(g\) is invertible away from \(p\). Its genus
sign is reversed, by the division by \(p\).
The construction permutes classes with a marked isotropic line.
The reverse line is the image of \(\operatorname{adj}(g)\) modulo
\(p\), isotropic since \((Q*g)\circ\operatorname{adj}(g)=pQ\).
Basis changes and changes of representative transport the reverse
line, and reversing twice returns the marking. Both markings
are distinct even modulo proper automorphisms, since exchanging
the two lines in a split binary form over \(\mathbb F_p\) has
determinant \(-1\). This proves cancellation.

## Solving the period equations to higher precision

Let \(V=C(\mathcal Q,\mathbb Z_3)\) with the uniform norm.
Let \(A:V\to W\) collect the oddness equation under negation,
the three Manin and reflection equations, the two Hecke differences
\(T_\ell^*-(1+\ell)\) in (A), and evaluation at \(q_*\).
Here \(T_\ell^*\) is the edge sum using the star action and
\(W=V^6\oplus\mathbb Z_3\). All maps have norm at most one.
Write \(B_2,B_7:V\to W\) for insertion in just the respective
Hecke slot. Then
\[
                 A(P-P_0)=(xB_2+yB_7)P.
\]

The reduction of \(A\) is injective on **all** locally constant
functions by the degree descent and final rank in M78.1.
It has an integral continuous left inverse \(L\) before reduction.
Indeed lift an \(\mathbb F_3\)-basis of \(V/3V\) and extend its
images modulo three to a basis of \(W/3W\). Use the actual images
of the lifts in \(W\) and lift the additional vectors arbitrarily.
Each lifted system is a topological basis with coefficients tending
to zero. Reduction gives a unique finite expansion for the first
digit, and subtracting and dividing by three constructs the successive
digits by completeness. A nontrivial relation would survive after
dividing by a coefficient of least valuation and reducing. Sending
the extra vectors to zero gives \(L\) of norm at most one.
Here the reductions are the full spaces of locally constant
functions since all such functions have lifts. These maps extend
to \(\mathcal O\) by a finite free \(\mathbb Z_3\)-basis and preserve
\(\pi^j\) by \(\mathcal O\)-linearity.

By (A) both \(x,y\) are in the maximal ideal. Hence
\[
 P=\sum_{r\ge0}\big(xLB_2+yLB_7\big)^r P_0.
\]
Define \(F_D\) by applying \(\mathcal C_D\) to the same series
with formal variables \(X,Y\). Equations (155) and (156) prove
the value and constant-term assertions. This construction needs
no family of eigenforms through arbitrary parameter values. The
extension off the actual eigenvalues can depend on \(L\).
If \(x=y=0\), (156) would give \(c_f(13)=0\), contrary to Xue's
Theorem 1.2. Thus \(I_f\ne0\).

Here is a finite alternative for computing actual values. Modulo
\(\pi^j\) impose (A) with the actual eigenvalues and oddness,
with value one at \(q_*\). There is at most one continuous solution
by subtracting and reducing the first differing digit. We prove
that the actual solution factors modulo \(3^{2j+1}\) on the forms.
The case \(j=1\) is M78.1. Suppose the previous modulus was
\(3^N\), \(N=2j-1\). Lift those values arbitrarily at this same
level, subtract from \(P\), divide by \(\pi^{j-1}\), and reduce
modulo \(\pi\). On the group of M78.1 the resulting function
\(H\) is still left \(\tau\)-invariant. Its right equations have
errors factoring through \(3^N\). Such errors have augmentation
degree at most \(d=3(3^{N-1}-1)\) by the three ordered exponents
in [the degree proof](MAEDA_TWIST_THREE.md#why-the-modulus-is-bounded).

If \(H\) has degree \(r\ge d+5\), apply an element of \(J^{r-4}\)
giving exact degree four. It kills every error. Graded commutativity
and \((\tau-1)H=0\) give the same top stabilizer relation as in
M78.1. Its rank 186 test excludes this. Hence the degree is at
most \(d+4=3^N+1<3^{N+1}\). The binomial expansion therefore
depends only on the three coordinates modulo \(3^{N+1}\), giving
group modulus \(3^{N+2}\) and the same modulus on forms by the
triangular representatives. This proves the asserted bound.
The finite system may be large, but existence and uniqueness are
uniform in the weight and in the ramification. Summing its values
with the genus weights gives (154) at that precision.

There is even a stopping bound for an individual \(f,D\).
Regard (A) as polynomial identities in the
\(n=\binom{m+2}2\) monomials of degree \(m\), clearing denominators.
Normalize at the **unscaled** form \([1,3/2,1]\) to one. The system
has full column rank. A homogeneous solution with zero anchor, if
nonzero, could be scaled to have nonzero reduction on \(\mathcal Q\)
by the open-set argument of M78.1, contradicting uniqueness there.
Select \(n\) independent rows with integral matrix \(M\) and right
side \(b\) over the number field. Let \(c\) be the integral row
obtained by taking \(2^m\) times the unscaled genus sum, so that
\[
             2^m\det(M)R_D=c\,\operatorname{adj}(M)b.
\]
If all conjugate entries of \(M,b,c\) have absolute value at most
\(B\ge1\), the numerator has absolute norm at most
\(((n+1)! B^{n+1})^{[K_f:\mathbb Q]}\) by the bordered determinant.
Such a bound is computable from the rows by root bounds for the
two integral Hecke polynomials. If \(R_D\ne0\), its valuation is
at most the base-three logarithm of this bound since the denominator
is integral. Thus it suffices to take \(j\,v(\pi)\) strictly above
that number. This coarse bound only addresses termination. It
gives no uniform exclusion of zeros.

## The first two derivatives

Write \(H_2,H_7\) for the reductions of \(LB_2P_0,LB_7P_0\).
These can be computed without choosing a left inverse. Impose
all the homogeneous sign and triangle equations, value zero at
\(q_*\), and
\[
 (T_\ell^*-1-\ell)H_j=-{\bf1}_{j=\ell}\phi(b),
              \qquad j,\ell\in\{2,7\}.                          \tag{157}
\]
On the 243 variables of M78.1 modulo 27 the coefficient matrix
before the anchor has rank 242 even with both right sides appended.
The anchor raises the rank to 243. Thus both systems have solutions
already at this level. They solve the equations on \(\mathcal Q\)
by inflation, so applying the reduced left inverse proves they
are precisely \(H_j\). Define \(b_D=\mathcal C_D(H_7)\). The
linear coefficient of \(X\) is \(\mathcal C_D(H_2)\).

To identify it take \(f=\Delta\) in weight twelve. Here
\(x=-24/32-3\equiv3\bmod9\) and \(y\equiv0\bmod9\)
using \(a_7=-16744\). The bracket and split Bernoulli calculation
of [M78](MAEDA_TWIST_THREE.md#what-changes-when-three-splits)
give \(c_\Delta(1)=1\) and \(c_\Delta(D)/3\equiv h(-3D)\bmod3\).
Hence \(\mathcal C_D(H_2)=h(-3D)\bmod3\).
This gives (154). For a unit \(X\)-derivative, solving
\(F_D(g_D(Y),Y)=0\) successively in the \(Y\)-degree divides only
by this unit. Subtract the value at \(X=g_D(Y)\) to factor out
\(X-g_D(Y)\). The remaining series has unit constant term.
The same reasoning exchanges \(X,Y\) when \(b_D\ne0\).
By the [Hecke congruences below](#two-hecke-congruences),
\(I_f\subseteq3\mathcal O\). Thus the nonlinear terms are in
\(3I_f\), as is the correction from the unit in (155), proving
(153). In particular
\[
                R_D\equiv h(-3D)x\pmod{9\mathcal O}
\]
since \(y\in9\mathcal O\).

Here are six [exact cycle calculations](check_maeda_twist_split.py).
For each \(\delta=5D\) the first form has \((a,B)=(1,1)\).
The second column gives the other form, with \(c=(B^2-\delta)/(4a)\).
Their genus signs are \(+1,-1\) respectively.

| \(D\) | Second \((a,B)\) | First Pell \(u\) | \(\mathcal C_D(H_2)\) | \(\mathcal C_D(H_7)\) |
|---:|---:|---:|---:|---:|
| 13 | \((-2,1)\) | 32 | 1 | 2 |
| 37 | \((2,-1)\) | 1360 | 2 | 0 |
| 73 | \((5,5)\) | 19 | 1 | 0 |
| 85 | \((2,1)\) | 13936 | 0 | 2 |
| 97 | \((5,5)\) | 88 | 1 | 2 |
| 193 | \((5,5)\) | 31 | 2 | 2 |

For completeness, minimizing \(|a|\) and translating to
\(|B|\le|a|\) gives \(4a^2\le |B^2-\delta|\), hence
\(1\le |a|\le\sqrt\delta/2\). The checker takes \(a>0\),
\(-a<B\le a\) and both overall signs, excluding content.
It verifies an actual determinant-one change to the listed form
of the appropriate sign for every candidate. Thus the bound on
the search for matrices affects only whether a witness is found.
It tests every smaller positive \(u\), then uses the continued
fraction edges and checks the common trace of \(\phi\) is zero.
The last four rows are pairwise independent over \(\mathbb F_3\).
Equation (153) implies each pair generates \(I_f\), by taking
a combination of minimal valuation modulo \(\pi I_f\).
At most one of the four can therefore vanish. This proves M80.
\(\square\)

## Why a single ratio fails

For \(a=4,8\) take the first bracket
\[
 \tfrac12 E_a(q^4)\mathcal D\theta
       -\tfrac1{4a}\theta\mathcal D(E_a(q^4)),\qquad
                   \mathcal D=q\,d/dq.
\]
These generate the one-dimensional plus cusp spaces for \(k=12,20\)
as in M78. The coefficients at \(1,5,13\) are
\((1,120,-1320)\) and \((1,360,266760)\). Thus \(c_f(13)/c_f(5)\)
is \(-11\) and \(741\), respectively. The second residue is zero
despite \(h(-39)=4\), and even \(R_{13}\) vanishes modulo nine.

There is also a prime above three in weight 200 at which some
\(c_f(37)/c_f(13)\) is **nonintegral**. Here are the details of
the finite certificate. For \(1\le r\le16\), put \(a=100-2r\)
and use the \(r\)-th bracket of \(G_a(q^4)\) and \(\theta\),
scaled by \(r!2^r\). Here \(G_a\) is the weight \(a\) Eisenstein
series with positive-index coefficients \(\sigma_{a-1}\).
The coefficient of \(\mathcal D^i G_a(q^4)\mathcal D^{r-i}\theta\),
where the derivative acts on the composite, is
\[
 r!2^r(-1)^i\binom{a+r-1}{r-i}\binom{r-1/2}{i}.
\]
For clarity, under slash at any cusp the \(j\)-th derivative
of a weight \(u\) form transforms as the sum of derivatives
of orders \(j-l\) of the slashed form, with coefficients
\(\binom jl(u+j-l)_l(c/(2\pi i(cz+d)))^l\) for \(0\le l\le j\)
and rising factorial \((\cdot)_l\), by differentiation.
In the bracket, for fixed remaining orders \(p,q\) with
\(l=r-p-q>0\), the terms with \(i=p+t\) have common factors
times \((-1)^t/(t!(l-t)!)\), and sum to zero. The order-zero
correction leaves the bracket of the slashed forms, with zero
constant term. Thus these are plus cusp forms by their weight
and support.

For row \(r\) with coefficients \(C_r(j)\), take the first
16 Shimura coefficients
\[
 U_D(r,n)=\sum_{b\mid n}\chi_D(b)b^{99}C_r(D(n/b)^2),
                \qquad D=13,37.
\]
By [Kohnen (6)](https://gdz.sub.uni-goettingen.de/iiif/image/gdz:PPN235181684_0271:00000246/full/1200,/0/default.jpg)
and (11), including even \(n\), on an eigenform these are
\(c_f(D)a_n(f)\). The leading and next coefficients of
\(\det(zU_{13}-U_{37})\) have valuations 401 and 399.
The [checker](check_maeda_twist_split.py) uses the divisor sums
through \(37\cdot16^2/4\), since all requested indices are
nonsquare, and computes the two coefficients by row multilinearity
and fraction-free elimination. The nonzero leading term proves
the brackets form a basis, since the dimension is 16. Changing
to an eigenbasis shows the roots are the 16 ratios. Their sum
has valuation \(-2\), which proves the assertion. This says
nothing about actual vanishing in weight 200.

## The weight classes and density

**Corollary M81 (Seven classes of weights).**
Suppose \(3\nmid h(-3D)\) for \(D\) as in M80. Then every
\(f\) there has \(L(f\otimes\chi_D,w)\ne0\) provided
\(k\not\equiv0,2\bmod9\). The lower proportion among **all**
positive fundamental discriminants outside Xue's list and giving
complete nonvanishing simultaneously in these weights is at least
\(3/8\), including arbitrary compatible fixed local conditions
away from three. The bound rises to \(7/16\) on adjoining
[the ramified family of M85](MAEDA_TWIST_RAMIFIED.md#density).

### Two Hecke congruences

At a place over three put \(v(3)=1\) and \(s_\ell=1+\ell^{k-1}\).
We need these special cases of
[Giraudin v1, Theorem K, Corollary L and Theorem N(a), (a′)](https://hexagonmath.org/pdf/2611.00035v1#page=10):
\[
\begin{array}{ll}
 a_2(f)\equiv \pm s_2\pmod{27} & (k\not\equiv1\bmod3),\\
 a_2(f)\equiv0\pmod9 & (k\equiv1\bmod3),\\
 a_7(f)\equiv s_7\pmod{81} & \text{in every case}.
\end{array}
\]
Here the moduli are full powers of three, also at ramified places.
We give a self-contained verification using the polynomial test of
his Lemma 7, with the edge matrices of M78.1.

Put \(n=k-2\). On binary forms \(F\) of degree \(n\), take
\[
  \mu(F)=\tfrac12\int_0^{i\infty} f(z)
         \big(F(z,1)-F(-z,1)\big)\,dz .
\]
Apply the same linear map as in M78.1 to its values, extending
it if necessary, and divide by a nonzero monomial value of least
valuation. The central monomial \(X^{n/2}Y^{n/2}\) had nonzero
image before this scaling. Use \(\mu\) for the resulting integral
functional. Write \(\mu[g](F)=\mu(F\circ g)\) and extend linearly
in matrices. The argument for (A), before determinant normalization,
gives
\[
  \mu[S]=\mu[R]=-\mu,\qquad \mu[1+U+U^2]=0,\qquad
  \mu[T_\ell]=a_\ell(f)\mu,\quad T_\ell=\sum_{g\in\mathcal E_\ell} g .
\]
Indeed the edge substitution only uses homogeneity of degree
\(k-2\), and here reflection changes the sign for the unnormalized
substitution \(F\circ R\). Since \(\mu[gh](F)=\mu[h](F\circ g)\),
every \(g(1+U+U^2)\) annihilates \(\mu\), and \(T_2^2\) gives
eigenvalue \(a_2(f)^2\).

Let \(r=n\bmod3\) in \(\{0,1,2\}\) and
\(E_\ell=1+\ell(\ell I)\) in the semigroup ring,
so \(\mu[E_\ell]=s_\ell\mu\). The following pairs annihilate
\(\mu\) modulo 81:
\[
 \begin{cases}
  T_2^2-E_2^2,\quad T_7-E_7 & r=0,1,\\
  T_2^2+9T_2,\quad T_7-E_7-18T_2 & r=2 .
 \end{cases}
\]

Here is the finite test. Choose the six lexicographically first
representatives \(h\) of the right orbits of \(1,S,R,SR\) in
\(\mathrm{PGL}_2(\mathbb F_3)\), lifting entries to \(0,1,2\)
after making the first nonzero entry one. For each matrix \(g\)
of determinant prime to three write
\[
   g\equiv\pm\kappa h d\bmod81,\qquad
   \kappa=\begin{pmatrix}p&q\\u&v\end{pmatrix}\equiv I\bmod3,\quad
   d\in\{1,S,R,SR\}.
\]
The overall sign disappears by parity and the right factor \(d\)
contributes the sign \(\epsilon_d=1,-1,-1,1\), respectively.
On \(X^iY^j\), \(j=3t+r-i\), the coefficient shifted to
\(X^{i+\delta}Y^{j-\delta}\) by \(\kappa\) is, modulo 81,
\[
   \sum_{\substack{a,b\ge0,\ b-a=\delta\\a+b\le3}}
       \binom ia\binom jb p^{i-a}q^a u^b v^{j-b}.
\]
For each \(h,\ -3\le\delta\le3\), record this expression times
\(\epsilon_d\) at \(i,t\ge0,\ i+t\le3\), putting zero in the
other representatives' slots. This gives a vector of length 420
over \(\mathbb Z/81\), extended linearly to formal sums.
These ten samples suffice even though some use negative \(j\)
or odd test degree. After expanding the unit powers about one
and discarding terms of total order at least four in
\(q,u,p-1,v-1\), the expression agrees modulo 81 with an
integer-valued polynomial in \(i,t\) of total degree at most
three, by the generalized binomial theorem. This uses the
chosen overall sign only for actual even degrees. The samples
determine all its forward differences at zero through degree
three, hence all values modulo 81 by Newton interpolation.
In particular a zero vector suffices for annihilation, since
the coefficients cancel separately before substitution by \(h\).

For each \(r\) take the 120 vectors of \(g(1+U+U^2)\) with
\(g=(I+3A)b\), where \(A\) is zero or one matrix unit and \(b\)
runs through all 24 normalized projective lifts. The checker
reduces both claimed vectors to zero by subtracting multiples
of combinations of these rows, with 44, 49, 49 retained pivots
respectively. It inverts only units. At a nonunit pivot it
subtracts a multiple only if the coordinate is divisible by
the pivot. This proves membership without requiring a complete
echelon algorithm. Adding \(27[I]\) to each target as a negative
control fails reduction in all six tests.

Evaluate on a monomial of unit value. For \(r=0,1\) one has
\(v(s_2)=1\) by expanding \(2=-1+3\), since \(3\nmid k-1\).
Thus \(a_2^2\equiv s_2^2\bmod81\) implies \(v(a_2)=1\), and
one of \(a_2\pm s_2\) has valuation one, the other at least
three. For \(r=2\), \(a_2(a_2+9)\equiv0\bmod81\) forces
\(v(a_2)\ge2\), since otherwise both factors would have the
same valuation below two. Hence \(18a_2\equiv0\bmod81\),
as needed for the last congruence.

### Proof of M81

Write \(e_\ell=\ell^{-m}s_\ell=\ell^{-m}+\ell^{m+1}\) and
\(t=v(m(m+1))=v(k(k-2))\). The identity
\[
 e_\ell-(1+\ell)=(\ell^m-1)(\ell^{m+1}-1)/\ell^m
\]
gives \(v(y)\ge\min(4,2+t)\). For \(\ell=2\), as \(m\) is odd,
\[
 v(e_2-3)=1+v(m+1),\qquad v(e_2+3)=1+v(m).
\]
For the second identity replace both minus signs in the product
by plus signs. These valuations follow by expanding powers of
\(7,4,-2\), each congruent to one modulo three but not nine.
A power prime to three preserves the valuation of the difference
from one, and cubing increases it by one.

If \(k\equiv1\bmod3\), then \(v(x)=1\) by the congruence
modulo nine for \(a_2\). Otherwise \(x\equiv\pm e_2-3\bmod27\).
For \(t=1\) this gives \(v(x)\le2<v(y)\). This proves the
required inequality throughout the seven classes and gives
\(I_f\subseteq3\mathcal O\) in every weight. Hence (153) proves
the nonvanishing assertion by the plus correspondence.

Among positive fundamental \(D\equiv1\bmod3\), the map
\(D\mapsto-3D\) gives the imaginary quadratic discriminants
ramified at three with unit part \(2\bmod3\). Removing the prime
discriminant \(-3\) inverts it. The single \(D=1\) is immaterial.
By [Bhargava–Varma, Corollary 4(a) and §5.4](sources/bhargava-varma-1401.5875v1.pdf#page=3)
the mean size of the 3-torsion group in that local family is two.
Thus at least half in lower density have \(3\nmid h(-3D)\).
The counting argument of [M79](MAEDA_TWIST_THREE.md#identifying-the-residue-and-counting-discriminants)
applies with three of the eight allowed lifts modulo nine now
giving \(D\equiv1\bmod3\). Further fixed local conditions away
from three again transport by multiplication by \(-3\).
Removing the zero-density list in Xue and adding the disjoint
inert contribution of M79 gives \(3/16+3/16=3/8\).
The \(1/16\) from M85 has \(3\mid D\) and works in every weight.
This gives \(7/16\) with the same seven weight classes. \(\square\)

[The paired twist result M89](MAEDA_TWIST_IWASAWA.md#paired-twists-and-the-three-lower-bounds)
adds the other ramified family, raising this bound to \(1/2\).

### Remaining weights and checks

If \(3\nmid h(-3D)\) and vanishing occurs, every prime over
three must satisfy \(x=g_D(y)\). In particular \(k\equiv0,2\bmod9\),
\(v(x)\ge v(y)\ge4\), and when \(b_D\ne0\) the valuations
are equal with \(x/y\equiv-b_D/h(-3D)\bmod3\).
These are necessary conditions. Excluding the equality on actual
Hecke eigenforms, including eventual exclusion for each fixed
\(D\), remains open. The density \(3/8\) in **all** admissible
weights does not follow.

Run from the repository root with CPython 3.12.3 and the standard
library.

~~~sh
python3 research/arithmetic/check_maeda_twist_three.py
python3 research/arithmetic/check_maeda_twist_split.py
python3 research/arithmetic/check_maeda_twist_eigenvalues.py
~~~

Internal runs passed the [original ranks](check_maeda_twist_three.py),
[forced systems, six cycles, brackets and determinant](check_maeda_twist_split.py)
and [six operator tests and their controls](check_maeda_twist_eigenvalues.py).
The all-precision assertion uses the written descent and lifting
arguments. Independent review remains open.
