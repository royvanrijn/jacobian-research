# The second marked layer at discriminant −31

**Theorem (The length-six comparison).**
At level 431 over \(F=\mathbb Q(\sqrt{-31})\) the good-trace class
on \(A_{1,3}=(\mathbb Z/8)[t]/(t^2)\) has defect vector
\[
             000\mid00\mid00\mid000\mid000.
\]
It matches both quotient signs and both ordered ordinary roots.
Thus the marked comparison holds on \(T/J_2\), with
\[
       \mathfrak o\subseteq J_2=2\mathfrak m_T^2 L,\qquad
       \ell(\mathfrak o)\le 8,\qquad L=T_{\rm tors}.
\]
The next
[separating tests](HECKE_BIANCHI_MARKS.md#six-small-quotients-for-the-integral-test)
have lengths \(9,18,16,18\).

**Proof.** By the [two small quotients](HECKE_BIANCHI_EIGHT.md)
it remains to compute three scalar bits. We pass to the quartic
extension of \(F\) where the three eighth-root exponents have the
same parity. The remaining common coefficient then has a signed
addition law. Twelve Hecke traces determine it up to a multiple of
permutation parity. At 431 we need two different embeddings of
the quartic field. We subtract the readings on two transpositions,
keeping track of the change of frame, to eliminate that multiple.

We use the same local tests and quadratic norm method as in the
[mod-four comparison](HECKE_BIANCHI_RECIPROCITY.md). Its discussion
of the hypotheses of Hevesi's Theorem 1.4 applies here too. The
calculation below gives the scalar lift in this specific quotient.

## The common coefficient

Use the notation of [the dual numbers](HECKE_BIANCHI_EIGHT.md#the-dual-numbers).
In particular the representation with the prescribed spherical traces
exists before imposing the local tests. Write it as \((I+tX)M\),
where \(M\) acts on \(E[8]\) for \(E=[1,0,0,0,-1]\), and \(X\) is
traceless. We use its alignment with (17) modulo four and the
projective readings (5)–(6) of that calculation. Put
\[
 z=e_8(P,Q),\quad j=z^2,\quad \zeta_{16}^2=z,\qquad
 s=4\prod_i D_i,\quad s^2=431 .
\]
Here \(D_i\) are the offsets on the *doubled* basis. Use
\(\chi\) for the cyclotomic character, \(c=\chi_{-1}\),
\(b=\chi_{431}\) for binary characters and \(p=c+b\) for
permutation parity. Write \(\epsilon=(-1)^b\).
For \(r^3-r-8=0,\ o^2-o+8=0\) put
\[
 \begin{split}
 v&=69r^2+149r+255,\quad A=9r^2+4r-19,\quad C=2r^2+11r-8,\\
 w&=-182144295+97425486r-6122862r^2\\
   &\hspace{12mm}+o(-42619712-24236305r+20282807r^2).
 \end{split}
\]
Choose \(V_i^2=v_i\) with product 31. Put \(T_0=\sum V_i\) and
\(H=F(T_0)\). Then
\[
 T_0^4-1806T_0^2-248T_0+810325=0,\quad
 V_i=\frac{T_0^2+2v_i-903}{2T_0+62/v_i}.
\]
Indeed \((T_0-V_i)^2=903-v_i+62/V_i\). The field has absolute
degree eight. Thus on \(G_H\) the \(V_i\) are carried by permutation.

Take \(Q_i^4=V_iw_i,\ W_i=\zeta_{16} Q_i,\ H_i^2=A_i+jV_i\).
The \(W_i\) are the eighth roots in (5). For \(g\in G_H\) and
\(g(i)=h\), set \(gQ_i=j^{l_h}Q_h\) and
\(gD_i=(-1)^{d_h}D_h\). The exponents in (5) are
\[
              k_h=a+2l_h,\qquad a=(\chi-1)/2\bmod8.
\]
Use \(S=\sum N_i\) and \(K=2\sum l_i N_i\). For a traceless
matrix \(Y\) define
\[
 P_0(Y)=3(Y_{12}-Y_{21}-Y_{22})\pmod8.
\]
This is three times the sum of its coordinates in the \(N_i\)
basis. It takes \(S\) to one. Write
\[
 X=K+nS+4E_0,\qquad n=P_0(X-K),                         \tag{1}
\]
where \(E_0\) is a binary even triple. This follows from (17)
since \(X-K\) is a multiple of \(S\) modulo four. In particular
\(n\equiv c\bmod2\).

Let a prime on an indexed quantity denote transport from the
second argument by the permutation of the first. Then
\[
 n(gg')=n(g)+(-1)^{p(g)} n(g')
                 +4\sum_i d_i(g) l'_i(g')\pmod8 .             \tag{2}
\]
Indeed \(\operatorname{Ad}(M)S\equiv(-1)^p S\bmod4\) and
\(P_0(\operatorname{Ad}(M)S)=(-1)^p\bmod8\). The checker verifies
these two identities on all four-entry arrays modulo eight of
odd determinant. The odd permutations are the nonidentity
reductions of trace zero. The transport of \(2N_i\) is
\(2\chi N_h+4d_h I\) by (17), and \(4E_0\) stays in the even
plane. This gives (2).

## Two norms and a square root fixing the signs

The [certificate](hecke-slice-profiles/data/bianchi-marks/six.json)
gives the following identities. In \(H\) take \(B_0,B_1\) and in
\(J_0=F(r,V)\) take \(U,E_1\), where \(V^2=v\). Write
\(d_r=3((r^2-1)/4)^2+(r^2-1)/8\). Then
\[
 \begin{split}
 \beta&=B_0+sB_1,\qquad B_0^2-431B_1^2=-1,\\
 U^2-d_r E_1^2&=Vw,\\
 B^2\prod_i(A_i+jV_i)&=\beta,\qquad
 B=B_2+jB_3+s(B_4+jB_5),\quad B_2,\ldots,B_5\in H .           \tag{3}
 \end{split}
\]
The four arrays are the first pair, thirteen units away from
\(2,31,431\) in \(H\), the second pair, then the four coefficients
of \(B\). Each row starts with a denominator. The numerators
use \(T_0^i o^k\) with \(i<4,k<2\), or \(r^i o^k V^m\) with
\(i<3,k,m<2\), first index varying fastest. The checker uses
the cubic norm over \(H\) for the product in (3). The cubic remains
irreducible by coprime degrees.

One way to find the pairs is to take units away from the three
rational primes in \(H(s)\) and \(J_0(\sqrt{d_r})\), solve for
their norms modulo squares, and divide out the square roots.
In the first pair one may multiply \(\beta\) by
\(x^2/N_{H(s)/H}(x)\) to adjust its squareclass. Match the mod-four
rotation traces below, then take the square root in the last
identity of (3) by successive quadratic extensions. Only the exact
identities and support checks enter the proof.

Choose radicals
\[
 Z^4=j\beta,\qquad Z^2=zB\prod H_i,\qquad
 Y_i^2=U_i+E_{1,i}D_i,\qquad Y_0^2=1+j.
\]
Here \(U_i,E_{1,i}\) mean evaluation at \(r_i,V_i\).
Define \(n_0\) by
\[
       gZ=z^{\epsilon(g)n_0(g)}Z^{\epsilon(g)}.
\]
The ratio raised to the fourth power is \((-1)^c\) by the
norm \(-1\), so \(n_0\bmod2=c\). Define the sign bit \(F_i\)
at destination \(i\) on \(Y\) using \(Y_i\) if \(d_i=0\)
and \(Q_i^2/Y_i\) otherwise. Similarly use \(Y_0\) or
\((z+z^{-1})/Y_0\) according to \(c\), with sign bit \(F_0\).
Put
\[
        n_*=n_0+4\left(F_0+\sum_i(F_i+d_i l_i)\right).         \tag{4}
\]
This satisfies (2). In detail \(n_0\) composes with multiplier
\(\chi\epsilon=(-1)^p+4\chi_2\bmod8\), where \(\chi_2\)
is the sign bit on \(\sqrt2=z+z^{-1}\). The two substitutions
on \(Y_0\) give the extra bit \(\chi_2(g)c(g')\). Those on \(Y\)
give \(\sum l_i(g)d'_i(g')\), since \(Q_i^2\) has sign
\((-1)^{l_i}\). Adding the pointwise products \(d_i l_i\)
reverses this order, proving (4).

The reference is unramified outside \(2,31,431\). The two norm
pairs are integral away from these primes and their norms are units
there by the checker. The field \(H\) has the same support by
the cubic and \(v\). The extra choice of \(Z^2\) only selects a
root of \(Z^4=j\beta\). The radicals of (17) have the support
verified there.

## Twelve rotations

The difference \(D=(n-n_*)/2\bmod4\) is a cocycle with multiplier
\((-1)^p\). We claim that for a single constant \(k\bmod4\)
\[
                 n=n_*+4\chi_\xi+2kp,\qquad \xi=u_6u_{13},    \tag{5}
\]
where \(u_i\) are the supplied units numbered from one, and \(p\)
on the right is the integer zero or one.

Use in order the inert prime 3, \(5_2,5_4\), the inert prime 11,
and \(19_{14},19_6,59_{49},59_{11},97_{78},97_{20},149_{111},157_{140}\).
Frobenius cycles the cubic roots. It has a unique fixed choice
of triple \(V_i\) with product 31, since its permutation on the
even plane has no nonzero fixed vector. This gives the degree-one
continuation relative to \(F\). We use \(q=9,121\) at the inert
primes and \(q\) equal to the rational prime elsewhere.

The replay computes the \(t\) coefficient of the trace from the
symbol action and Smith projection. The reference column uses
\(\operatorname{tr}((K+n_* S)M)\).
\[
 \begin{array}{c|rrrrrrrrrrrr}
 \text{Hecke}&4&4&4&4&5&7&3&1&6&2&0&2\\
 \text{reference}&0&0&4&4&5&3&7&1&6&6&0&6\\
 \text{difference}/4&1&1&0&0&0&1&1&0&0&1&0&1
 \end{array}
\]
Compute \(M\bmod4\) by powering the halves and lift its trace using
the rational elliptic curve. This suffices since the coefficient
against \(M\) is scalar modulo two. For a three-cycle each
\(\operatorname{tr}(\bar N_i M)\) is one modulo two. Thus the
even plane drops out and the difference reads \(n-n_*\) times
an odd number.

Here is why local choices in this computation give the same
reference trace. Work modulo four times the even plane, which
is stable under conjugation. In this quotient \(K+n_* S\) has
the adjoint cocycle law by (2). The law also holds for a transition
between frames with the same \(V\) after relabelling. Use the
matrix transporting the source basis into the target basis, its
determinant as exponent on \(z\), and the offset signs as before.
The formula for \(2N_i\) is exactly the half-basis calculation
in (17). The sum of the offset bits is \(c+p\), also obtained
by applying the formula to \(2S\) and using the transport of \(S\)
modulo four. Thus \(s\) has the required sign. The substitutions
on \(Q,Y,Y_0,Z\) compose as above with these bits. Comparing a
transition followed by Frobenius with Frobenius followed by the
transition therefore changes the reference by conjugation and an
adjoint coboundary. The trace against \(M\) kills the latter by
cyclicity. In particular \(Z\) can be any fourth root at these
primes. We can fix the global frame first to suit any one local
argument below.

The octic has nine primes in the support and trivial class group
after inverting them, checked with certified class group computation.
By Kummer theory the space of quadratic characters with this support
has dimension \(4+9=13\). Indeed an even divisor off the support
can be halved there and made principal, leaving a unit, and the
ordinary unit rank is three with one torsion bit. The readings
on the thirteen units have rank twelve. The kernel on all characters
is exactly the line of \(p=\chi_{-431}\), nonzero by an unramified
prime above 431 of ramification index one.

Consequently \(D\bmod2\) is zero or \(p\). Subtract that multiple
of the integer \(p\), itself a signed cocycle, and divide by two.
The resulting quadratic character has exactly the last row of
the table. The unit readings give \(\chi_\xi\) with this row,
again up to \(p\). This proves (5). The term \(2kp\) will either
vanish or cancel between two readings.

## Inertia at 31

On inertia all \(V_i\) are fixed since the valuations of \(v_i\)
over \(F\) are even. The two coefficients of \(\beta\) and \(\xi\)
are units at every prime there, so \(n_0=\chi_\xi=0\) by (3).
The triples of valuations of \((U,E_1,Vw)\) are \((0,0,0)\)
on the simple orbit and \((1,1,2)\) on the other two indices.
The offsets are units. By the norms the valuations of \(Y_i^2\)
are respectively \(0,1,1\), giving zero total bit. The other
terms in (4) vanish. Thus \(n=0\). The fourth-root exponents
give \(K=4(N_2+N_3)\), with \(P_0(K)=0\). The projective test
already gives scalar inertia, so (1) gives \(X=0\).

## The dyadic generator

Use the [linear frame and third-generator criterion](HECKE_BIANCHI_EIGHT.md#coefficients-and-local-conventions)
at each embedding. Write \(g=\sqrt5,\ o'=(1+g)/2,\ \eta=1+4o'\)
and \(L_0=\mathbb Q_2(j,g)\). Use \(jV_i\) equal to the three
square roots of \(-v_i\) chosen in that calculation, so
\(\prod V_i=31\). We will choose inertia \(\sigma\) with
cyclotomic value 5 fixing an eighth root \(R_5\) of 5 with
\(R_5^4=g\). The other two generators can be kept as in that
criterion. On \(\sigma\) all offsets and all \(V_i\) are fixed.
The eighth-root exponents \(k_i\) are
\((0,2+4[o\text{ odd}],0)\) by the earlier calculation.
In particular
\[
 P_0(K)=3\sum k_i-a,\qquad
 X_{\rm required}=(6+4[o\text{ odd}])N_2.
\]
Since the projective reading already agrees, it suffices to show
\(n-a=4\bmod8\).

In \(L_0\) take \(R^2=\beta/(g\eta)\), which exists at both
places by the square test below. Extend by \(\nu^2-\nu=o'\),
and put \(e=2\nu-1\), so \(e^2=\eta\). This extension is
unramified quadratic by the binary trace of the residue of \(o'\).
We may take
\[
 Z=\zeta_{16}R_5\sqrt{eR}.
\]
Indeed this gives the right fourth power, and changing the fourth
root has no effect on \(n_0(\sigma)\). Then
\(n_0-a=4\chi_{eR}(\sigma)\). The sign on \(\sqrt j\) is one.
By (4)–(5) the desired equality is equivalent to trivial action
on a square root of
\[
          e y,\qquad
 y=\frac{j(1+j)R\,\xi\prod_i(U_i+E_{1,i}D_i)}{(1+j)^4}.
\]
The two units \(y\) reduce modulo 8, for even and odd \(o\)
respectively, to
\[
       7+3o'+(j-1)(6+4o'),\qquad 5+6o'+(j-1)6o'.
\]
Here the replay uses the same halves as in the length-eight
calculation. It starts with 180 binary digits, checks the relative
square error for \(R\) to valuation above 100 with \(v(2)=2\),
and retains absolute precision above 50 in each unit. Hensel at
one corrects the root and shows that either residue determines
the squareclass, since \(v(8)=6>2v(2)\).

To obtain a single generator with the required actions put
\[
 c_0=(1+j)^{-1},\quad b_0=o'\nu,\quad a_0=-c_0-b_0,\qquad
 u=(a_0^2+gc_0^2)^2-g(2a_0c_0-b_0^2)^2 .
\]
This is the product of \(a_0+b_0R_5+c_0R_5^2\) over all four
roots of \(X^4-g\). Hence it is a norm from \(L_0(\nu,R_5)\)
over \(L_0(\nu)\), even if the polynomial factors, since \(j\)
is present. In the degree-eight number field defined by the
same equations there is one prime above two of residue degree
four. The absolute norm of \(u\) is 553901 and the local Hilbert
symbols of \(u\) against \(j\) and the two \(e y\) are
\(-1,+1,+1\). These are exact checks with the displayed residues.

By [local reciprocity, Milne III, Theorem 3.4](https://www.jmilne.org/math/CourseNotes/CFT.pdf#page=117)
applied over \(L_0(\nu)\), a lift of the Artin image of this unit
is in inertia and fixes \(R_5\) and the two square roots of \(e y\).
Here the quartic splitting field is abelian by the fourth roots
of unity, and the quadratic norm conditions are precisely the
Hilbert symbol tests. The lift negates \(\sqrt j\), so its cyclotomic
value is \(5\bmod8\). Taking an odd profinite power gives value
exactly 5, since such a unit topologically generates \(1+4\mathbb Z_2\) by the 2-adic logarithm. This retains all the stated actions
and supplies \(\sigma\). Thus both dyadic tests pass.

## The two transpositions at 431

It suffices by [pairing the readings](HECKE_BIANCHI_EIGHT.md#pairing-the-remaining-readings)
to work at \(o=226\bmod431\). Take the
[Tate frame](HECKE_BIANCHI_EIGHT.md#at-431) and abbreviate
\[
 M(\tau)=M_0=I+N_1,\qquad M(\Phi)=\operatorname{diag}(-431,-1),
 \qquad G=M(\tau\Phi).
\]
Choose \(V_i\) with residues \(123,-367j,-367j\), with paired
residues for \(Q_i,H_i\) at the last two indices. Then \(\tau\)
acts by permutation on \(V\), whereas \(\Phi\) changes the last
two signs. Put \(h=(1,0,1)\). On the triple
\(V'_i=(-1)^{h_i}V_i\) it is \(\tau\Phi\) that acts by permutation.
Use
\[
 Q'_i=z^{h_i} Q_i,\qquad
 H'_i=\begin{cases}H_i&h_i=0,\\ C_iD_i/H_i&h_i=1,\end{cases}
 \qquad A_0=N_1+N_3 .
\]
In each frame take \(Z^2=zB\prod H_i\) as above, evaluating
\(B\) at the corresponding sum.

### Transport of the unknown constant

For this change of triple, (5) holds with the **same** \(k\)
when the new \(n\) is computed using
\[
                    X'=X+(\operatorname{Ad} M-1)A_0.          \tag{6}
\]
Here and below the notation means a coboundary evaluated at the
group element under consideration. We give the verification since
an arbitrary extra sign on just one of the two evaluations of
\(Z^2\) could change the result.

There is a global element \(\rho\) fixing \(E[8]\) and
\(\zeta_{16}\) and flipping exactly \(h\) on the \(V_i\).
Indeed the prime 83921 splits in \(F\), is \(1\bmod16\), has
three cubic roots and the elliptic group over the prime field has
invariants \(10504,8\). Exactly two \(v_i\) are nonsquares.
Conjugate Frobenius by the transitive cubic action to choose the
pair. Thus we can first transport all choices by \(\rho\).
For \(g\) in the new subgroup, \(X(\rho^{-1}g\rho)\) equals
\(X(g)+(\operatorname{Ad}M(g)-1)X(\rho)\) by the cocycle law.
Equation (5) therefore holds with identical \(k\) and transported
units and radicals.

Write \(\rho Q_i=z^{h_i+2m_i}Q_i\),
\(\rho H_i=(-1)^{f_i}H'_i\), \(f=\sum f_i\bmod2\). By (17),
\[
 X(\rho)\equiv A_0+2\sum m_iN_i+2f S\bmod4 .
\]
A further multiple of four times a traceless matrix contributes
zero under \(P_0\) on taking the coboundary. The \(2f S\) term
contributes \(4fp\). On the reference side
\((\rho Z)^2=(-1)^f z B'\prod H'_i\). Multiplying \(Z\)
by \(j\) changes \(n_0\) by \(2(\chi\epsilon-1)=4p\bmod8\).
Thus the two sign effects cancel. This is the use of the last
identity in (3).

Finally changing \(Q'_i\) to \(j^{m_i}Q'_i\) changes \(l\) by
\(\chi m'-m\), with \(m'\) the transported triple. In (4) the
replacement signs change by \(d_i m_i\) and the pointwise terms
by \(d_i(m'_i+m_i)\). The net change \(4\sum d_i m'_i\) is
exactly the contribution of the coboundary of \(2\sum m_i N_i\)
after removing the change in \(K\). Extra choices of signs of
the \(Y_i\) cancel in their sum. Removing these changes proves
(6) with the claimed constant.

### Evaluation

Use \(K_0,K_1\) for the two values of \(K\) and \(u_0,u_1\)
for \(n_*+4\chi_\xi\), in order \(\tau,\tau\Phi\), each with
its specified triple. Both permutations are odd. Subtracting
(1) and (5) gives
\[
 P_0\left(\operatorname{Ad}(M_0) X(\Phi)
     +\operatorname{Ad}(G) A_0-A_0-K_1+K_0\right)
                    = u_1-u_0 .                              \tag{7}
\]
The earlier [projective reading (6)](HECKE_BIANCHI_EIGHT.md#the-dual-numbers)
at this place gives
\[
             X(\Phi)=X_0+4\lambda I,\qquad
             X_0=X_*(\Phi)+4(N_2+N_3).
\]
Indeed the fixed-index bit for the tame generator is zero
and the third-index bit on \(\Phi\) is one. The second agrees
with the third by the tame relation on the even-plane cocycle,
as \(\Phi\) has trivial permutation and 431 is odd. The scalar
contribution in (7) is \(4\lambda\).

For reproducibility use \(w_2=r_2+12,\ \varpi^4=w_2\) with
\(\Phi\varpi=\varpi\) and \(\tau\varpi/\varpi\) reducing to
\(z\), by the Tate calculation. In fact the ratio
\(q_E^{1/4}/\sqrt{w_2}\) reduces to \(36=6^2\), so one may
compare \(\varpi\) to the eighth root of the Tate parameter
by a unit in the ramified quadratic field. For a quantity of
order \(m\) in \(\varpi\) with leading coefficient \(a'\), the
leading coefficient after the two actions is \(z^m(a')^q\),
\(q=1,431\) respectively. Use the same rule with no \(z^m\) for
\(\Phi\). The offsets have orders \(0,2,2\) and leading coefficients
\(108,-36,-36j\). In particular \(s/w_2\) reduces to \(3j\).

All \(w_i,Q_i\) are units. The initial \(H_i\) are units, and
switching the third replaces its leading coefficient using
\(C_3D_3/H_3\) of order two. The two orders of \(Z\) are
\(0,-3\) and those of \(\xi\) are both zero. If \(z_2\) denotes
the leading coefficient of \(zB\prod H_i\) in the relevant
frame, the exponents \(n_0\) are the logarithms to base \(z\)
of \(z_2^{-1}\) and \(z^{-3}z_2^{215}\). Indeed \(\epsilon=-1,+1\)
respectively, and in the second calculation \(430=2\cdot215\).
The orders of the three \(Y_i\) are \(0,0,0\) and \(4,0,0\).
On the ramified pair the term \(U_i\) is a unit and the
offset term has positive order. Applying the same leading rule
to \(Y_i,Q_i,Y_0\) gives (4), with signs tested by the stated
replacement formulas. This only uses nonzero leading residues.
The checker starts with 85 digits at 431, verifies the phase
identity to relative valuation above 50 in units of \(w_2\)
and requires more than twelve digits on the leading readings.

For example, one compatible choice gives
\[
 \begin{gathered}
 K_0=0,\quad K_1=4N_1,\qquad (u_0,u_1)=(6,5),\\
 k_i(\Phi)=(5,0,0),\qquad f_i(\Phi)=(0,1,1),\qquad
 X_0=\begin{pmatrix}4&5\\0&4\end{pmatrix}.
 \end{gathered}
\]
Here the \(k_i,f_i\) use the original (5) of the projective
calculation. Substituting \(X_0\) in the left side of (7)
gives 3, while the right side is 7. Thus \(4\lambda=4\)
and the bottom right entry of \(X(\Phi)\) vanishes. The replay
also tests the opposite choice of \(j\), solving (7) again
because the intermediate entries can change.

The normalised coinvariant row reduces to \((0,1)\) modulo
\(t\) by the constant tame matrix. Its first entry times the
upper right Frobenius entry vanishes since \(t^2=0\). This gives
the prescribed quotient sign \(-1\) at 226. Pairing gives the
other sign as well. Together with the inertia and dyadic
calculations this completes the vector. The
[previous obstruction containment](HECKE_BIANCHI_EIGHT.md)
leaves only the class of \(4e_4\) modulo \(J_2\), which maps
to \(4t\) here. The largest marked quotient criterion therefore
gives the assertion, including the length bound since
\(\ell(J_2)=4+2+2=8\) by the separating rows. \(\square\)

## Replay and next precision

From the [replay directory](hecke-slice-profiles/replay/check_bianchi_six.py)
with the [symbol prerequisites](hecke-slice-profiles/replay/check_bianchi_31.py)
run

    OPENBLAS_NUM_THREADS=3 sage -python check_bianchi_six.py

The checker uses Sage 10.9 and PARI/GP 2.15.4. It rebuilds the
twelve traces, checks the earlier Smith table, the adjoint
identity, (3), support, the class group and the character readings,
then performs the local calculations. As negative controls, adding
one to the first numerator of either norm pair or of \(B\), or
changing the \(t\) coefficient by four at 11 or \(157_{140}\),
fails the respective test. The signed addition law, comparison of
frames and local interpretation are written arguments. The
[length-nine calculation](HECKE_BIANCHI_ORDERED.md) verifies
both sets of dyadic minors and reduces the integral comparison
to three trace tests. The absolute defects, higher precisions
and derived action remain open.
