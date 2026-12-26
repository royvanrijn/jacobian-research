# Algebraic relations of degree one between Laurent exponential averages

For a one-variable Laurent polynomial \(P\) over
\(\overline{\mathbb Q}\subset\mathbb C\), put
\[
  F_P(t)=[z^0]\exp(tP(z))
        =\frac{1}{2\pi i}\int_{|z|=1}\exp(tP(z))\,\frac{dz}{z}.
\]
It is entire in \(t\). We allow constants and both signs of exponents.

**Theorem LE (specialization of the unmarked averages).** For any finite
list of such polynomials and algebraic numbers \(a_i\),
\[
 \sum_i a_i F_{P_i}(1)=0
 \quad\Longleftrightarrow\quad
 \sum_i a_i [z^0]P_i^n=0\quad\text{for all } n\ge0.               \tag{1}
\]
In particular no \(F_P(1)\) vanishes. It is transcendental unless
\(F_P(t)\) is identically 1. In that exceptional case \(P\) is zero
or all its exponents are strictly of the same sign.

The step beyond lifting a relation is important. A polynomial relation
linear in a larger vector of marked functions may have coefficients
that vanish at 1 on every marked entry. We show that this cannot
produce an extra relation of the form on the left of (1). The argument
uses a differential on a finite cover of the \(s\)-sphere. It does not
require linear independence of a chosen vector of marked functions.

## A system regular at the chosen point

If \(P\) has support in either closed half-line through zero, use
\(F_P(t)=\exp(t[z^0]P)\) as a one-entry block. Otherwise write
\(P(z)=\sum_{j=-a}^b p_j z^j\) with \(a,b>0\) and
\(p_{-a}p_b\ne0\). Use
\[
 F_{P,k}(t)=[z^0]z^k\exp(tP(z)),\qquad -a<k\le b .
\]
These include \(F_{P,0}=F_P\). For any integer \(m\), taking the
constant term of \(z\,d/dz\) applied to \(z^m e^{tP}\) gives
\[
             mF_{P,m}+t\sum_j j p_j F_{P,m+j}=0 .
\]
For an index above \(b\) solve for \(m+b\) with \(m>0\), reducing
to smaller indices still greater than \(-a\). For an index at or
below \(-a\) solve for \(m-a\) with \(m\le0\), raising the minimum
index and staying at most \(b\). Thus the equations
\(F_{P,k}'=\sum_j p_j F_{P,k+j}\) close over
\(\overline{\mathbb Q}[t,t^{-1}]\). These are E-functions. In a
fixed number field all conjugates of their divided-power coefficients
are bounded exponentially by the coefficient sums of the corresponding
conjugates of \(P\) raised to the \(n\)-th power. A fixed integer
clearing the coefficients of \(P\), raised to \(N\), clears the first
\(N+1\) divided-power coefficients. This also covers the one-entry
blocks.

Concatenate the blocks. At 1 the system is ordinary and the point
is nonzero. By [Beukers, Theorem 3.2 and the proof of Theorem 1.3](https://annals.math.princeton.edu/2006/163-1/p08)
a linear relation at 1 lifts to a polynomial-coefficient linear
relation specializing to it. In particular, if the left side in
(1) holds, there is an identity
\[
              \sum_i a_i F_{P_i}(t)=(t-1)G(t) ,                \tag{2}
\]
where \(G\) is a polynomial linear combination of entries of the
system. Indeed subtract the coefficients at 1 from the lifted
coefficients and divide their differences by \(t-1\), adjusting
the common sign.

## Only simple poles remain after transformation

Apply the linear transformation \(t^n/n!\mapsto s^{-n-1}\).
Multiplication by \(t\) becomes \(-d/ds\). The transforms of the
entries are convergent germs at infinity by the coefficient bounds.
For a two-sided block they are algebraic, since
\[
 L_{P,k}(s)=\frac{1}{2\pi i}\int_{|z|=1}
                \frac{z^k}{s-P(z)}\,\frac{dz}{z}
\]
is a sum of residues at algebraic roots. The index range gives
regularity of the integrand at zero, and for large \(|s|\) the
enclosed poles are the \(a\) simple roots \(z_j(s)\) of \(P(z)=s\)
tending to zero. This count follows by multiplying by \(z^a\)
and using Rouché on the unit circle. For the unmarked entry,
\[
                     L_{P,0}(s)\,ds=-\sum_j dz_j/z_j .
\]
For a one-entry block the differential is \(ds/(s-[z^0]P)\).
In particular all these **unmarked** differentials have at most
simple poles on any common smooth compact algebraic cover where the
roots are single-valued.

The transform \(U\) of \(G\) is algebraic, since derivatives preserve
the finite algebraic function field containing the entries. On the
connected compact curve of a common such field, chosen with the
germs above, (2) reads
\[
                \sum_i a_i L_{P_i,0}(s)\,ds=-dU-U\,ds ,        \tag{3}
\]
with the same convention for one-entry blocks. Over finite \(s\)
a pole of \(U\) would give a pole of order at least two from
\(dU\), strictly higher than that of \(U\,ds\). Above a pole of
\(s\) of order \(e>0\), a nonzero \(U\) of local order \(l\le0\)
gives order \(l-e-1<-1\) from \(U\,ds\), strictly below the order
of \(dU\). Both contradict the left side. Hence \(U\) is regular
everywhere and vanishes above infinity. It is zero by compactness.

Now all coefficients of the transformed left side vanish at infinity
in its Laurent expansion, proving the forward implication of (1).
The converse follows by summation. The \(n=0\) identity excludes a
single vanishing value. Adjoin \(P=0\) to see that an algebraic
value forces \(F_P\equiv1\). If a two-sided \(P\) had this property,
\(L_{P,0}\,ds=ds/s\) would have a pole over zero. The roots \(z_j\)
can neither vanish nor have poles above finite \(s\), because \(P\)
has poles at zero and infinity. This contradicts the logarithmic
differential formula. The one-sided case follows from its exponential.

This internal argument concerns a single Laurent variable and the
unmarked values. In particular it applies when the spatial quadratic
coefficient in the [Gaussian residue problem](GAUSSIAN_W_SQUARE_SCALAR_REDUCTION.md)
is exactly a constant times \(Z^2\).
