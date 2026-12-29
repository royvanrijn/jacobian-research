# One transcendental limit from three sequences of eigenforms

At each weight there are two signed newforms and a level-one form.
The comparison goes **one weight ahead**. Both signs lie on a single
analytic branch containing a stabilization of the next level-one
form. The entire unit circle of this branch approaches the same
system, uniformly in the Fourier index.

## The three choices at each weight

Fix \(v=v_2,\ v(2)=1,\ v(0)=+\infty\) and the embedding of
[KR4](EIGENFORM_LIMIT.md#the-sequence). Write \(L_n/\mathbb Q_2\)
for the unramified extension of degree \(2^n\) and
\(E=\widehat{\bigcup_n L_n}\subset\mathbb C_2\).
Fix \(e\in\{0,1\}\) and either choice at every step of
\[
 r_1=1,\quad p_n=2r_n,\quad r_{n+1}=r_n+2^{p_n},\qquad
 x_0=1,\quad x_n+x_n^{-1}=x_{n-1}^{-1}
       \quad\text{in }\overline{\mathbb F}_2 .
\]
For \(n\ge1\) put
\[
 K_n=3r_{n+1}+2-2e,\qquad k_n=4K_n+2e,\qquad
 c_n=k_n/2-1,\qquad s_n=6r_n+3-3e .
\]
Take normalized cusp eigenforms of weight \(k_n\) and trivial
character as follows. In each residue condition the reduced element
must be a unit.

| Form | Level and local data | Label |
|---|---|---|
| \(f_n^{\rm crys}\) | level one, \(v(a_2)=s_n\) | \(\overline{2^{-s_n}a_2}=x_n\) |
| \(f_n^{\rm st,\sigma}\) | new on \(\Gamma_0(2)\), \(a_2=\sigma2^{c_n}\), \(\sigma=\pm1\) | \(\overline{2^{p_{n+1}+2}\mathcal L_f}=x_n^{-1}\) |

Use the Fontaine–Mazur invariant with logarithm zero at two.
The Fricke sign is \(-\sigma\). Existence and uniqueness in all
three choices, with full local field \(L_n\), follow from KR4 and
[LF2](L_INVARIANT_FIELDS.md#unbounded-degrees-in-each-sign).
Indeed \(x_n^{-1}\) is also a root of the simple reciprocal factor
\(\phi_n\). The three forms are distinct since \(s_n<c_n\).

**Theorem CL2 (Common limit).**
For every such chain the three sequences converge to the **same**
normalized \(U_2\)-null system \(f_\infty\) of KR4. With
\(d(f,g)=\inf_{j\ge1}v(a_j(f)-a_j(g))\), one has
\[
 \begin{aligned}
 d(f_n^{\rm crys},f_\infty)&\ge p_n+4,\\
 d(f_n^{\rm st,\sigma},f_\infty)
   &=v(a_\ell(f_n^{\rm st,\sigma})-a_\ell(f_\infty))
     =p_{n+1}+4\qquad(\ell=3,5).
 \end{aligned}                                                    \tag{1}
\]
Each of \(a_3,a_5\) generates \(L_n\) on each of the three forms.
In the limit each is transcendental over \(\mathbb Q_2\) and
generates \(E\) topologically. The lower bound \(p_{n+1}+4\)
holds uniformly on the whole unit circle of the branch (3).
[Corollary CL2.1](#the-common-representation) gives the common
absolutely irreducible Galois representation, even on inertia at two.

For example, the signed forms at 62 compare to the crystalline form
at 12350. Here \(p_1=2,\ p_2=10\) and \(c_1=s_2=30\). If the
second label is a primitive fifth root \(\xi\), the first signed
label is \(\xi+\xi^{-1}\), and the first crystalline label is
\((\xi+\xi^{-1})^{-1}\). The signed precision in (1) is 14.
The other weight sequence begins at 68 and 12356.

[Chenevier, main theorem, p. 2](https://arxiv.org/pdf/0708.2046#page=2)
relates the directions at special points to the invariants in tame
level one for \(p=2,3,5,7\). [Conti–Gräf, Conjecture 1](https://arxiv.org/pdf/2602.15211#page=2)
concerns two signs at a fixed weight under complete splitting.
Here the local degrees already exceed one. The step needed for (1)
is to place a specified oldform on the branch and bound its entire
odd system there. We use the internal dyadic proofs of KR4, LF2 and
[CG2.1](CONTI_GRAF_TWO.md#lifting-a-branch-and-comparing-every-odd-hecke-operator).

## The crystalline specialization of the signed branch

Write \(K=K_n,\ k=k_n,\ c=c_n,\ P=p_{n+1}\) and use weight
\(k+4t\). Then
\[
             s_{n+1}=c,\qquad K_{n+1}-K=3\cdot2^P .             \tag{2}
\]
The invariant depth is admissible in CG2.1. Indeed for
\(r=r_{n+1}\ge5\), \(k-2\le12r+6<2^{2r-3}\) by induction, so
\(\lfloor\log_2(k-2)\rfloor+5<P+2\).
The scaled invariant has a simple residue in its sign by LF2.
Consequently the reciprocal coordinate
\[
       V_f=-\sigma/(2^{P+2}\mathcal L_f)
\]
has residue \(x_n\) and derivative loss \(\delta=0\) in CG2.1.
This holds even when the polynomial has repeated roots elsewhere.

Use [CG2 (3)–(5)](CONTI_GRAF_TWO.md#an-annulus-with-the-two-signs-removed).
On the unit circle \(v(X)=0\), its divided determinant \(G(X,V)\)
has reduction independent of \(X\). The simple root \(x_n\)
lifts uniquely to a Laurent analytic function \(V(X)\) reducing
to \(x_n\), also uniquely pointwise over any complete extension.
Thus both signed forms occur on
\[
                    t(X)=2^P(X^{-1}-X)V(X)                    \tag{3}
\]
at \(X=\sigma\). The spectral convention is \(U_2=2^c/X\).

Now put \(f=f_{n+1}^{\rm crys},\ k'=k_{n+1}\). Let \(\alpha\)
be the smaller-slope root of
\[
                Y^2-a_2(f)Y+2^{k'-1}=0 .
\]
Dividing by \(2^{2c}\) after setting \(Y=2^c y\) gives simple
residual roots \(0,x_{n+1}\) since \(k'-1>2c\). Thus
\(\alpha/2^c\) is a unit reducing to \(x_{n+1}\).
For \(\alpha'=2^{k'-1}/\alpha\), the oldform
\(f(q)-\alpha'f(q^2)\) has \(U_2\)-eigenvalue \(\alpha\)
by the level-one recursion. It retains all the odd eigenvalues.
It is a classical level-two cusp form, hence has finite support
in the [KR1 basis](KRW_TWO.md#odd-hecke-matrices).

Take \(X_*=2^c/\alpha\). Its residue is \(x_{n+1}^{-1}\ne1\),
so \(X_*^{-1}-X_*\) and both sign factors are units. By (2) the
oldform gives a zero of \(G\) at
\[
        (X_*,V_*),\qquad V_*=\frac{3}{X_*^{-1}-X_*},\qquad
        \overline{V_*}=\frac{1}{x_{n+1}+x_{n+1}^{-1}}=x_n .      \tag{4}
\]
Uniqueness gives \(V_*=V(X_*)\) **exactly**. This explains the
inverse in the signed label. It also distinguishes the level-one
\(T_2\)-value from the \(U_2\)-value used in the determinant.

## Uniform precision and the leading difference

Let \(b_h(X)\) be the odd Hecke scalar on (3) from the proof of
CG2.1. That proof gives analyticity across both signs with the
classical values there. Away from the signs, \(G_V\) is a unit
and the partial weight derivative of the undivided determinant
is nonzero, so the kernel has dimension one. In particular (4)
gives \(b_h(X_*)=a_h(f_{n+1}^{\rm crys})\) for **every** odd \(h\).

Use \(v_G\) for the least Laurent coefficient valuation on this
circle. Before the final gain from evaluating at opposite signs,
CG2.1 gives
\[
 v_G\big(b_h(X)-b_h(X_*)\big)\ge P+4 .                          \tag{5}
\]
In detail, for independent unit Gauss variables \(X,Y\) the rank-one
projectors \(Q(X),Q(Y)\) of that proof are integral since \(\delta=0\).
Each has valuation zero by nonzero idempotence. Their product has
valuation zero too, by specializing \(Y=X\) after clearing the two
scalar denominators, whose product retains its valuation. In the
identity
\[
 (b_h(X)-b_h(Y))Q(X)Q(Y)
   =Q(X)\big(D_h(K+t(X))-D_h(K+t(Y))\big)Q(Y)
\]
the right side has valuation at least \(P+4\) by CG2 (7).
Each nonconstant coefficient occurs separately on the left in
the scalar difference. This proves (5) after specializing \(Y\)
in the scalar functions alone.

For \(\ell=3,5\) put \(b_3^*=7,\ b_5^*=9\) and
\(C_\ell(Z)=1+\ell^{4Z+2e-1}\). Apply the same argument to
\(2^{-b_\ell^*}(D_\ell(Z)-C_\ell(Z)1)\).
[KR2 (8)–(10)](KRW_TWO.md#the-two-normalized-odd-operators)
gives integral divided differences in \(Z\), also over the Gauss
field by convergence of the falling products. The scalar is analytic
by the same subtraction and division. Hence
\[
 v_G\big(b_\ell(X)-b_\ell(X_*)-C_\ell(K+t(X))
                           +C_\ell(K_{n+1})\big)\ge P+b_\ell^*. \tag{6}
\]
At either sign \(t=0\). Since \(v(\ell^4-1)=4\) for both primes,
successive squaring and the odd multiplier 3 in (2) give
\(v(C_\ell(K_{n+1})-C_\ell(K))=P+4\). Thus the signed difference
from the next crystalline form has **exactly** this valuation at
each of 3 and 5.

We spell out the two extra bits in the uniform crystalline bound
beyond [KR4 (2)](EIGENFORM_LIMIT.md#the-sequence). For offset \(d\)
and difference orders \(a,b\) of positive total \(m\), [KR1 (4)](KRW_TWO.md#odd-hecke-matrices)
bounds the falling-product coefficient valuation below by
\[
         \max(6|d|,4a+6d,4b-6d)-v(a!b!)\ \ge\ 4 .
\]
For \(m\ge3\) use \(2m-(m-1)\). For \(m\le2\) a nonzero offset
gives at least five, and at zero offset the bound is at least four
even for \((1,1)\). Hence changing both arguments by multiples of
\(2^p\) changes each entry by a multiple of \(2^{p+4}\).
In [KR4 (3)–(5)](EIGENFORM_LIMIT.md#translating-a-finite-column)
this applies to both the translated and unshifted comparisons,
including the zero rows by (3) there. All left-row pairings used
there are units. With \(p=p_n\) this gives precision \(p+4\)
between consecutive crystalline forms at every odd index. At even
indices use \(s_n\ge3p_n\ge p_n+4\) and the level-one recursion.
Passing to the limit proves the first line of (1).

In fact the analytic systems with coefficients
\[
       A_{2^a h}(X)=(2^c/X)^a b_h(X)\qquad(h\text{ odd},\ a\ge0)
\]
satisfy \(\inf_j v_G(A_j(X)-a_j(f_\infty))\ge P+4\).
For odd indices use (5) and the first line of (1) at \(n+1\).
This makes the \(b_h\) integral, so for even indices use
\(c\ge3P\) and \(U_2 f_\infty=0\). These are the normalized
coefficients along the branch by the \(U_2\) recurrence and the
first coefficient of \(T_h\). A simultaneous eigenvector with
first coefficient zero would vanish by the same formulas.
The bound is sharp at the signs since KR4 gives precision
\(P+b_\ell^*+1\) from \(f_{n+1}^{\rm crys}\) to the limit at
\(\ell=3,5\). This proves (1).

The leading error at these two primes comes entirely from the
weight. In fact, writing \(K_\infty=\lim K_n\) in \(\mathbb Z_2\),
\[
 v\big((a_\ell(f_n^{\rm st,\sigma})-C_\ell(K_n))
       -(a_\ell(f_\infty)-C_\ell(K_\infty))\big)=P+b_\ell^* .
\]
The lower bound follows from (6) and KR4 since the scalar change
after \(K_{n+1}\) has valuation \(p_{n+2}+4\). A higher precision
would approximate \(a_\ell(f_\infty)\) by an element of \(L_n\)
through its digit of degree \(2^{n+1}\) at \(P+b_\ell^*\), impossible
by KR4. The same equality holds with the next crystalline form and
its own weight in place of the limit by the strict inequality in
the KR4 error bound at that stage.

Finally \(P-p_n=2^{p_n+1}\ge8\), so the signed forms retain the
KR4 digit of degree \(2^n\) at \(p_n+b_\ell^*\). Each of their two
coefficients therefore generates \(L_n\), as for the crystalline
forms by KR2. Even within an entire signed LF2 orbit this identifies
the choice uniquely at precision \(P+4\). A nonidentity conjugation
must move that full-degree digit. The transcendence and completed
fields follow from KR4.

## The common representation

**Corollary CL2.1 (Uniform convergence and inertia).**
Write \(G\) for the Galois group of the maximal extension of
\(\mathbb Q\) unramified at every odd prime. Use arithmetic
Frobenius traces \(a_\ell\) and determinant \(\chi^{k_n-1}\).
The level-one stages are crystalline at two and both signs
are semistable noncrystalline there. After changes of basis over
\(L_n\), the three sequences converge uniformly on \(G\) to the
KR6 representation over \(E\). It has determinant
\(\chi^{k_\infty-1}\), where \(k_\infty=\lim k_n\) in \(\mathbb Z_2\).
The twists by \(\chi^{1-k_n/2}\) converge to its twist by
\(\chi^{1-k_\infty/2}\). In either case the image of inertia at two
is the global image, so even the inertia restriction is absolutely
irreducible and has no model over \(\overline{\mathbb Q}_2\).

*Proof.* The crystalline stages are those of
[KR5–KR6](EIGENFORM_LIMIT.md#crystalline-trace-fields). For the
signed stages use [Chenevier, arXiv:0708.2046v2, §5, Proposition
5.2(i)](https://arxiv.org/pdf/0708.2046#page=12) and the
[paragraph before Lemma 6.3 and that lemma](https://arxiv.org/pdf/0708.2046#page=16).
Here \(p=2\), the tame level is one, the weight character is
\(x\mapsto x^{k_n}\) and \(\lambda=\sigma2^{c_n}\) has
\(0<v(\lambda)<k_n-1\) and \(\lambda^2=2^{k_n-2}\).
These are special points, with semistable noncrystalline local
representation and field of definition
\(\mathbb Q_2(\lambda,\mathcal L_f)=L_n\) by LF2.
Chenevier uses geometric Frobenius and determinant \(\chi^{1-k_n}\).
Dualizing gives our conventions. Duality and integral Tate twists
preserve semistability and preserve whether the monodromy is nonzero.

By (1) every signed trace differs from the KR6 limiting trace \(T\)
by valuation at least \(P+4\) on every odd Frobenius and hence on
all of \(G\) by [the density argument in KR6](EIGENFORM_LIMIT.md#a-representation-over-the-completed-tower).
One can thus interleave the three sequences. To see directly that
the same bases for the limit work, diagonalize complex conjugation
\(c_0\) as \((1,-1)\) at each stage. For any stage trace \(T_i\) put
\[
 A_i(g)=\tfrac12(T_i(g)+T_i(c_0g)),\qquad
 R_i(g,h)=A_i(gh)-A_i(g)A_i(h).
\]
These converge uniformly to the functions \(A,R\) formed from
\(T\). The division by two costs a fixed bit and all traces are
uniformly bounded. The diagonal entries are \(A_i,T_i-A_i\).
The product of the upper entry at \(g\) and the lower at \(h\) is
\(R_i(g,h)\). Use the same \(g_0,h_0\) with \(R(g_0,h_0)\ne0\)
as in KR6. Eventually one can set the upper entry at \(g_0\) to
one by diagonal conjugation over \(L_n\). The lower and upper
entries at \(g\) are then respectively
\[
                  R_i(g_0,g),\qquad R_i(g,h_0)/R_i(g_0,h_0).
\]
The denominators stay bounded away from zero. This proves uniform
convergence to the KR6 matrices. The determinant and twisting
claims follow by uniform continuity of unit powers in the exponent.

Finally [Chenevier, §1.1 and Proposition 1.8(ii)](https://arxiv.org/pdf/0708.2046)
gives equality of the global and inertia images for each finite
stage, also after twisting. The coefficient algebra here is a finite
extension \(L_n\) of \(\mathbb Q_2\). To pass to \(E\), fix \(g\in G\)
and choose \(u_i\) in the image \(I_2\subset G\) of inertia with
\(\rho_i(u_i)=\rho_i(g)\). Uniform convergence implies
\(\rho_\infty(u_i)\to\rho_\infty(g)\), and \(\rho_\infty(I_2)\)
is compact. This proves the image assertion without applying a
finite-algebra theorem to \(E\). KR6 now gives both conclusions
on inertia, using the transcendental trace at 3. No assertion
about semistability or crystallinity of the limits is needed.
\(\square\)

## Checking the first two centres

The following check tests the label independently of (4). It
computes the invariant and both odd eigenvalues on **one line**
at a time. Run the [checker](check_three_family_limit.py) from the
root with CPython 3.12.3 and python-flint 0.9.0.

~~~sh
.venv/bin/python -B research/arithmetic/check_three_family_limit.py
~~~

For \(k=62,68\) and both signs the internal run gave the following
valuations against the next crystalline form at \(k+12288\).
Here \(\beta=\xi+\xi^{-1}\) as in the example above.

| Residue of \(2^{12}\mathcal L_f\) | \(T_3\) difference | \(T_5\) difference |
|---|---:|---:|
| \(\beta\) | 14 | 14 |
| \(\beta\), subtracting the respective \(C_\ell\) | 17 | 19 |
| \(\beta^2\) | 9 | 11 |

Here is the precision argument. Use the same \(64F\) sequence
space as CG2.1, with \(F=\Delta(q^2)/\Delta(q)\), and the matrix
\(C(Z)\) of [BC1 (2)](BUZZARD_CALEGARI.md#the-matrix-and-its-reflected-boundary).
At \(Z=K\) partition it after the classical indices \(1,\ldots,K-1\)
as
\[
           C(K)=\begin{pmatrix}U&B\\0&D\end{pmatrix}.
\]
Write \(U',J'\) for the upper and lower blocks of the **first
block column** of \(C'(K)\). For \(\lambda=\sigma2^c\) take
right and left bases \(V,W\) at \(\lambda\) on \(U\), with
\(WV=1\). Direct rational arithmetic gives dimension three,
\(v(V)=0,\ v(W)=-1\), using the identity on rows \(d+1,d+2,d+3\)
of \(V\), where \(d=\lfloor(K-e)/3\rfloor\).

The scaled invariant operator in this basis is
\[
 H_{\rm true}=-\sigma2^{11-c}
            W\big(U'+B(\lambda-D)^{-1}J'\big)V .               \tag{7}
\]
Indeed the full left basis is \((W,WB(\lambda-D)^{-1})\) and
the right basis is \(\binom{V}{0}\).
Differentiating a Coleman eigenline and applying this left basis
kills the derivative of the vector. The eigenvalue derivative is
\(-2\lambda\mathcal L_f\) by [BP2 (10)](L_INVARIANTS_TWO.md#the-dyadic-derivative).
To justify differentiating in this sequence space, use CG2.1.
The three germs in one sign have distinct first derivatives by
LF2 and BP2 (the two unit residues differ and the third is zero
after scaling). On a small punctured disc they are simple, with
no further factors there by BP2.3. Along each germ take a nonzero
column of the analytic Fredholm adjugate of CG2.1 at its reciprocal
spectral value and cancel its finite order of vanishing at zero.
This gives an analytic eigenvector nonzero at zero. The embedding
in the overconvergent space identifies its odd scalars with the
germ, also at zero by continuity. The three resulting eigenvectors
of (7) are independent by their distinct eigenvalues. Thus the
restrictions \(WT_\ell V\) have the desired simultaneous labels.

At integral \(K\) an entry of \(C\) costs at least \(2i+2j-1\)
in valuation. For a derivative one loses at most
\(\lfloor\log_2(2i)\rfloor\), by differentiating the power of
\(1+z\) in BC1 (2). Therefore \(v(B)\ge3K-1\) since \(j\le2i\)
on the support, \(v(D)\ge4K-1>c\), and
\(v(J')\ge2K+1-5\) for \(K=15,17\) by monotonicity of the row
bound. The inverse in (7) costs at most \(c\) by geometric series.
Omitting the tail changes (7) by valuation at least
\[
              11-c-1+(3K-1)-c+(2K+1-5)\ \ge\ 20 .
\]
This justifies using the finite derivative square.

The resulting integral matrix \(H\) reduces to
\(\operatorname{diag}(M_1,0)\), with \(M_1\) of LF2. Its three
residue roots \(0,\beta,\beta^2\) are simple. Hence \(H_{\rm true}\)
has an integral eigenbasis over \(L_1\) by simple lifting and
independence on reduction. Modulo \(2^{20}\), \(D_0=H^{4^{10}}\)
replaces each eigenvalue by its Teichmüller lift, since each
squaring gains at least one bit on principal units. For either
unit label, let \(z\) be the lift of the *other* one. Then
\(D_0(D_0-z)\) is a unit multiple of the desired projector at this
precision. The checker verifies integrality of each
restricted odd operator. It compares the quotient of traces
\(\operatorname{tr}(WT_\ell V D_0(D_0-z))/\operatorname{tr}(D_0(D_0-z))\)
by cross multiplication, checking the denominator is a unit.
The larger-weight values come from the
[KR2 classical adjugate calculation](KRW_TWO.md#replay-and-scope)
with the [KR4 inputs](EIGENFORM_LIMIT.md#checks-and-review-scope),
using \(x_2=\bar X\) in \(\mathbb Z_2[X]/(\Phi_5)\).
Those values have precision 21, enough for all rows of the table.

The table only tests the first step. The general proof uses the
KR2 difference table through KR4 and (6), and inherits the review
limits of KR4–KR6, LF2 and CG2.1. Independent review should check
the specialization (4), the Gauss projector estimate before taking
signs, both uniform bounds, the inertia passage and the tail in (7).
No independent replay, formal verification, external review or
priority claim is recorded.
