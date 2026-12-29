# Approximate agreement of K3 point counts in short prime intervals

The [exact agreement theorem](K3_MULTIPLICITY_ONE.md) counts primes
where two point counts agree modulo \(p\). There is a stronger test if
we assume a prime sum estimate from GLn. Even if we only measure the
residues to within \(p/\log p\), we get the same limiting agreement
fraction in every interval \((x,x+x^{0.51}]\). The test works with
arbitrarily slowly improving relative precision.

## The statement

Fix two projective K3 surfaces \(X,Y/\mathbf Q\). Use common good primes,
write \(n_Z(p)=\#Z(\mathbf F_p)\) and form the point of the circle
\[
       r_p=(n_X(p)-n_Y(p))/p\bmod\mathbf Z .
\]
Let \(D\) be the agreement density in
[(1)–(2) of the exact theorem](K3_MULTIPLICITY_ONE.md).
Write \(I=(x,x+h]\), let \(N_I\) count the common good primes in \(I\)
and assume
\[
     0<h\le x,\qquad h/(\sqrt x\log^2 x)\longrightarrow\infty .    \tag{1}
\]

**Theorem (Conditional short-interval agreement).**

Under the integral trace hypothesis below, \(N_I\sim h/\log x\). For every nonnegative
\(\epsilon(x)\to0\),
\[
 \frac{\#\{p\in I:\|r_p\|_{\mathbf R/\mathbf Z}\le\epsilon(x)\}}{N_I}
     \longrightarrow D.                                         \tag{2}
\]
Here and below the counts use only common good primes. In fact
\[
 \sup_{a\in\mathbf R/\mathbf Z}
 \frac{\#\{p\in I:r_p\ne0,\ \|r_p-a\|_{\mathbf R/\mathbf Z}\le\epsilon(x)\}}{N_I}
     \longrightarrow0.                                          \tag{3}
\]
Thus a limsup above \(39/40\) in (2) forces isomorphic rational
transcendental Galois representations at every \(\ell\) and exact
agreement at every common good prime. Equality in the limit has the
same degree-20 and period-ratio classification as in the
[sharp threshold theorem](K3_MULTIPLICITY_ONE.md#the-endpoint).
The pair with \(y^2=x^3-t(t^{11}+1)\) and its twist by 2 still attains
the threshold. No uniformity in the surfaces or rate in (2)–(3) is asserted.

## Which GLn input is needed

Use the prime sum in
[IntegralRep.Riemann and ObeysRiemann](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L18584-L18592)
together with
[Purity](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L18558-L18570).
Both are projections of
[IntegralRep.Main](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L18669-L18678).
This is a different hypothesis from the partial Euler product used for
[Delta prime sums](GLN_TRANSFER.md#weighted-primes-for-delta).
The [Lean argument](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Results/Clauses/IntegralRepresentations/RiemannHypothesis.lean#L130-L195)
counts cyclotomic composition factors with multiplicity when it transfers
a trace estimate. We use this count to recover each mixed moment separately.

Here is the precise specialization we assume. For each fixed nonzero
continuous finite-dimensional \(\overline{\mathbf Q}_\ell\)-representation
\(R\) of \(G_{\mathbf Q}\) unramified outside finitely many primes with
integer traces and pure Weil-integer eigenvalues of weight \(2d\) at
all but finitely many primes, where \(d\) is a nonnegative integer, assume
\[
 \sum_{p\le z} \operatorname{tr}R(\mathrm{Frob}^{\rm ar}_p)\log p
     =m_R\frac{z^{d+1}}{d+1}+O_R(z^{d+1/2}\log^2 z),              \tag{4}
\]
omitting those exceptions and \(\ell\). Here \(m_R\) is the multiplicity
of \(\chi_\ell^d\), where arithmetic Frobenius acts on \(\chi_\ell\) by \(p\).
Indeed the trace bound gives the density-one exponent \(d\) in
[HasExponent](https://github.com/constantterm/gln/blob/9924a353b78b2920c20fdf585ae0e302d6206451/Challenge.lean#L18498-L18519).
Purity assigns each simple factor a weight. At any good prime outside the
exceptions, its roots occur among those of \(R\), so its weight must be
\(2d\). The least-exponent clause now gives exactly \(d\), the hypothesis
needed for Riemann. The good-prime conventions change only finitely many
terms. This explains the specialization without claiming a local Lean
replay or an independent verification of GLn.

## From tensor powers to distributions

Fix \(\ell\). Take the normalized transcendental modules \(V_Z\)
in \(H^2_{\rm et}(Z_{\overline{\mathbf Q}},\mathbf Q_\ell)(1)\) as
in the exact theorem. Put \(t_Z(p)=\operatorname{tr}V_Z(\mathrm{Frob}_p)\).
The symmetric pairing makes the traces of Frobenius and its inverse
equal, so we may use arithmetic Frobenius. The trace formula gives
\[
 n_Z(p)=1+p^2+p(b_Z(p)+t_Z(p)),
\]
where \(b_Z(p)\) is the integral trace on the divisor lattice.
In particular \(p\,t_Z(p)\) is integral. The eigenvalues of
\(V_Z\otimes\chi_\ell\) are the usual weight-two geometric roots
by the same inverse symmetry, hence Weil integers.

Let \(G\) be the joint algebraic monodromy group on \(V_X\oplus V_Y\)
over \(\mathbf C\) via a choice of coefficient embedding. It is reductive
by the [joint monodromy calculation](K3_MULTIPLICITY_ONE.md#why-the-components-suffice).
Take a maximal compact \(K\) of \(G(\mathbf C)\) with probability Haar
measure. It meets every component, with the same component group, and
is Zariski dense there by the polar decomposition and compact form
theorem [Bergeron, §2.4, Theorem 2.4](https://msp.org/gt/2015/19-3/gt-v19-n3-p07-s.pdf#page=8).
Write \(T_Z\) for the corresponding trace function on \(K\).
Compactness and self-duality give real traces in \([-21,21]\).

For fixed \(a,b\ge0\), use \(d=a+b\) and
\[
 R=(V_X^{\otimes a}\otimes V_Y^{\otimes b})\otimes\chi_\ell^d .
\]
Its arithmetic trace is \(p^d t_X(p)^a t_Y(p)^b\), so (4) applies.
The normalized tensor is semisimple by reductivity. Thus \(m_R\)
is its invariant dimension, the same for the Galois group, \(G\)
and \(K\) by Zariski density. Integrating a representation over \(K\)
projects onto invariants. Consequently
\[
 m_R=\int_K T_X^a T_Y^b,\qquad
 \sum_{p\le z}t_X(p)^a t_Y(p)^b\log p
       =m_R z+O_R(\sqrt z\log^2 z).
\]
The second formula is partial summation of (4) against \(u^{-d}\).
The endpoint error has the displayed order and the integral error is
\(O_R(\int_2^z u^{-1/2}\log^2 u\,du)\). The case \(a=b=0\) counts primes.
Subtract the two endpoints of \(I\) and use (1). Replacing \(\log p\)
by \(\log x\) costs \(O_{a,b}(N_I)\) since \(h\le x\). This proves the
claim on \(N_I\) and convergence of all mixed moments. Polynomial
approximation on the compact square gives joint weak convergence to
the trace law of \(K\). The argument also works for the full normalized
second cohomology by adjoining the finite divisor representation, giving
the degree-two K3 trace prediction of
[Elsenhans–Jahnel, Conjecture 2.6](https://wwwuser.gwdguser.de/~jjahnel/Arbeiten/histo_2u.pdf#page=6)
in these windows. The joint law need not be a product.

## Locating the atom and controlling near misses

The law of \(r_p\) therefore converges weakly to the law of \(T_X-T_Y\)
modulo one. On a component of \(K\) where the difference is constant it
is constant on the algebraic component by Zariski density. The
[matrix coefficient separation](K3_MULTIPLICITY_ONE.md#why-the-components-suffice)
forces the constant to be zero. On every other component each real
level set has Haar measure zero. Indeed the difference is real analytic,
and at each zero of a nonidentically zero analytic function on a connected
component some finite directional derivative is nonzero. On a sufficiently
small coordinate box that derivative stays nonzero. Slicing along that
direction and applying Rolle's theorem gives measure zero by Fubini.
Only finitely many levels represent any one residue. Hence the only
possible atom is zero, of mass \(D\) by the component calculation.

Weak convergence alone would not ensure exact hits of the atom.
For each fixed finite Galois field \(F/\mathbf Q\) take the regular
representation of its Galois group in (4), with \(d=0\). Its invariant
dimension is one and its trace is \([F:\mathbf Q]\) times the complete
splitting indicator at unramified primes. Thus the split fraction in
\(I\) tends to \(1/[F:\mathbf Q]\). With no common Hodge block, both
transcendental traces vanish outside the union of the two complete
splitting sets for \(E_X,E_Y\). Use inclusion-exclusion with \(E_XE_Y\).
With common blocks, the traces agree outside the complete splitting
set for \(E\) and on the complete splitting set for the period field
\(L\). All these fields are Galois by the exact theorem. In both cases
the forced primes give liminf at least \(D\). The closed-set upper bound
from weak convergence at zero gives limsup at most \(D\).

Subtracting the mass of the exact hits leaves measures converging weakly
to an atomless finite measure. If (3) failed, pass to a subsequence
with convergent centers. Each fixed closed neighborhood of their limit
would carry a fixed positive mass by the closed-set bound, contradicting
atomlessness as the neighborhoods shrink. This proves (3) and then (2).

The center in (3) may depend on the interval. A center chosen separately
at each prime is outside its scope. The proof uses fixed tensor powers
before passing to the limit. It supplies no power saving for individual
trace values or the moving Fourier modes in the threefold ordinarity test.
