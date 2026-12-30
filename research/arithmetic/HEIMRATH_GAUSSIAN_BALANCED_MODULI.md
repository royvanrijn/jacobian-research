# A power saving for balanced joint moduli in the Gaussian third moment

The modulus that matters after extracting a prime can be much smaller
than the modulus before reducing the fraction. Keeping the **whole
divisor** at one site as the variable in the inverse sum avoids this
loss. It also permits changing sites. This removes a range of the
actual signed errors, including moduli larger than the length of the
counting interval.

## Range removed from the signed error

Use the [signed divisor comparison and (D5)](HEIMRATH_GAUSSIAN_MULTIPLIER_CANCELLATION.md#a-signed-divisor-test-with-the-two-represented-neighbours),
including its prime bands, \(1-a<\beta<1\), \(L=\log X\),
\(z=\exp(L^\beta)\), \(\delta=L^{-1/2}\) and fixed \(\tau>0\).
For \(k=2,3\) we estimate restrictions of
\[
 E_k^*=\frac1X\sum_{\mathbf j}
  \sum_{\substack{\mathbf a\in\mathcal I^k,\ U=[a_0,\ldots,a_{k-1}]>X/L^{20}\\
                  P^+(a_0)>z}}
 \beta(a_0)\prod_i f(a_i)W(a_i)\,R_X(\mathbf a,\mathbf h).
\]
Here \(P^+\) is the largest prime factor, \(h_i=j_i-j_0\) for distinct
sites in \([1,H]\), and \(H\ll_\tau\sqrt L\). The odd divisors \(a_i\)
are supported on primes \(3\bmod4\) and are at most \(Xe^{-\sqrt L}\).
The discrepancy counts \(n\in I=(H,X-H]\) with \(a_i\mid n+h_i\)
and all odd parts \(1\bmod4\), minus \(|I|d_2(\mathbf h)/U\) for
compatible odd congruences. Incompatible tuples contribute zero.
The factor \(d_2\) is the joint probability of the odd-part tests
on the 2-adic integers.

**Theorem (balanced moduli).**
Fix \(0<\epsilon<1/1000\). Put
\(A=\max_i a_i\), \(V=U/A\). Remove the union
\[
 \boxed{\quad V\le X^{1/2-\epsilon}
     \qquad\text{or}\qquad U^{69}\le X^{54-\epsilon}A^{31}.\quad}       \tag{B1}
\]
Its signed contribution to each \(E_k^*\) is \(O(e^{-c\sqrt L})\)
for some \(c>0\). On imposing also \(A\le X^{1-\kappa}\) for
any fixed \(\kappa>0\), it is \(O(X^{-c'})\) for some \(c'>0\).
The assertions hold as well with \(A=a_j\) for any specified site
\(j\) in place of the maximum. All bounds include the ordered shifts.
The second range uses the external estimates below.

In particular, for fixed \(C\ge1\) and \(0<\sigma<1/107\), the same
two savings hold on
\[
 A\ge C^{-1}\sqrt U,\qquad X/L^{20}<U\le X^{108/107-\sigma}.           \tag{B2}
\]
Indeed \(U^{69}/A^{31}\le C^{31}U^{107/2}\). Choose \(\epsilon\)
smaller than \(107\sigma/2\). This includes **all** pairs in that modulus band. For the proposed prime extraction, write
\(a_0=Pr\) with \(P>z\) prime and \(Q=[r,a_1,\ldots,a_{k-1}]\).
The estimates hold for the restriction \(C^{-1}Q\le P\le C Q\)
in the same band, taking \(A=a_0\) for the extra cutoff.
In fact \(U\le PQ\) gives \(P\ge\sqrt{U/C}\). Since
\(a_0\le Xe^{-\sqrt L}<U/C\) eventually, \(P\) is simple and is
uniquely the largest prime of \(a_0\). It divides no neighbour by
compatibility, so \(U=PQ\). The exact ratio restriction is handled
below. With the restriction \(r\le R(X)=X^{o(1)}\), the power saving
applies throughout this band, since \(a_0\le R(X)\sqrt{CU}\).
Balance of \(P,Q\) alone puts no upper bound of this kind on \(r\).

If \(E_k^{\rm rem}\) retains just the complement of (B1) for the
largest divisor, then
\[
 M_3-\tau^3=E_3^{\rm rem}+\tau E_2^{\rm rem}+o(1).                   \tag{B3}
\]
The remaining signed comparison is open. The \(o(1)\) already present
in (D5) is unchanged in strength.

## What the free numerator buys

We use Brice Pouly, [*Kloosterman fractions with a free numerator and
convolutions in arbitrary residue classes*, Hexagon 2612.06619v2](https://hexagonmath.org/2612.06619v2),
23 December 2026, [p. 4 and §§4–8](sources/pouly-2612.06619v2.pdf).
The [version record](https://doi.org/10.5281/zenodo.25615716) is also
linked from Hexagon. The retained PDF is unchanged under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
The author reports substantial AI assistance. The following are
scoped external inputs. We have inspected the argument
and its use here, without independent verification of the preprint.

Write \(e_q(x)=\exp(2\pi i x/q)\), \(x\sim N\) for \(N<x\le2N\),
and \(\preceq\) for bounds allowing \(X^\xi\) for every fixed
\(\xi>0\) on our polynomial scales. For one common sequence
\(\|\alpha\|_2\le\sqrt N\) let
\[
 K_q(b;J)=\sum_{x\sim N,\ x\in J,\ (x,q)=1}\alpha_x e_q(b\bar x).
\]
Theorem 2.1 gives, for \(D\ge2,\ N\ge1,\ 1\le D_0\le2D\),
\[
 \left(\sum_{q\sim D}\max_{b,J:\ q/(b,q)\ge D_0}|K_q(b;J)|^2\right)^{1/2}
 \preceq N\sqrt D\left(D^{3/16}N^{-1/5}+N^{-1/34}+D_0^{-1/2}\right). \tag{B4}
\]
The interval and numerator may depend on \(q\). In Proposition 2.2
take translation zero, choose a unit \(c_q\bmod q\) and retain only
\(1\le h\le F\). With amplifier \(T\) satisfying
\[
 (\log(2DN))^4\le T\le(2DN)^4,\qquad
 1\le F\le\min(T,4DT/N,\sqrt D),
\]
we have
\[
 \sum_{q\sim D}\sum_{h=1}^F\max_J |K_q(hc_q;J)|
 \preceq DNF\left\{
 \left(\frac{1+N/D}{T}\right)^{1/2}
 +\left(\frac{D}{NTF^3}\right)^{1/8}
 +\left(\frac{DT}{N}\right)^{1/2}D^{-1/16}F^{-1/8}\right\}.          \tag{B5}
\]
Choose outer weights one and inner weights of modulus at most one
aligning the phases. The support test \((h,q)\le F\) holds throughout.
Here one unit must serve the **whole** block at each modulus.

For the proof dependence, (4.4)–(4.9) sample the second numerator
before summing a fourth moment in the second modulus. Lemma 5.1
selects roots before the admissibility tests in that modulus. Lemma 5.2
counts selected coincidences after fixing it. This order leaves the
other terms available for completion in Lemma 6.1, including repeated
prime factors. Section 7 sums shared prime powers. Section 8 first
uses the one-frequency case and an additive large sieve for unit
numerators, then (8.5) treats multiples of a reduced denominator.
We use (B5) directly for the wider range. Pouly's convolution
discrepancy relative to the average over units has a different main
term from \(R_X\).

## The prime and the full divisor

For the prime extraction first ignore the power of two. At compatible
tuples with \(P\) simple the remaining congruences prescribe
\(n\equiv b\bmod Q\), with \(r\mid b\). Setting \(n=P m\) gives
\(m\equiv b\overline P\bmod Q\). Equivalently, if one starts by
inverting \(Q\bmod P\), reciprocity gives
\[
 e_P(-h b\overline Q)=e_Q(h b\overline P)e(-h b/(PQ)),
 \qquad e(t)=\exp(2\pi i t).
\]
The last phase cancels the translation factor \(e(hb/(PQ))\)
from the Fourier transform on \(n=b+Q\ell\). Since \((b,Q)/r\) divides
\(\prod_{i>0}|h_i|\), the reduced denominator at frequency \(h\ne0\)
is between \(Q/(r|h|H^{k-1})\) and \(Q/r\). Treating it as \(Q\)
can therefore be expensive. At fixed \(r\) there are at most
\(\tau_2(Q)^{k-1}\) neighbour choices per \(Q\), with at most
\(L^{O(1)}\) dyadic valuation patterns as below. The prime coefficient
is common, since \(\beta(Pr)=\beta(r)\) and \(f(Pr)=-f(r)\).
For \(r\le X^{o(1)}\) one can sum the prime estimates over \(r\)
at subpower cost. Larger \(r\) can lose both multiplicity and
denominator size even at frequency one.

Instead take \(y=n+h_j\) at the site chosen for \(A=a_j\). Write
\(B=[a_i:i\ne j]\). Fix the other divisors. Their congruences give
one class \(y\equiv b\bmod B\), if consistent. For each prime power
exactly dividing \(B\), some other divisor contains that power, so
\[
 (b,B)\mid\prod_{i\ne j}|h_i-h_j|\le H^{k-1}.
\]
Fix a vector of exact valuations \(v_i=v_2(n+h_i)\) through
\(2^{v_i}\le X^\eta\) for a small fixed \(\eta>0\). Together with
the odd-part tests this prescribes at most one class modulo
\(s=2^{2+\max v_i}\), since \(n+h_i\equiv2^{v_i}\bmod 2^{v_i+2}\).
Extend \(b\) to the joint class modulo \(sB\). Set
\[
 g=(A,B),\quad d=(b,sB),\quad t=d/g,\quad
 x=A/g,\quad q=sB/d,\quad c_q=b/d\bmod q .
\]
Compatibility requires \(g\mid b\). For fixed \(g\mid d\) impose
\((x,t)=1,\ (x,q)=1\), exactly the condition \((A,sB)=g\) since
\(A\) is odd. The original count becomes
\[
 y=d x m\in I+h_j,\qquad m\equiv c_q\bar x\bmod q.
 \qquad d x q=sU,\qquad V=B/g .                                   \tag{B6}
\]
Indeed \(y=A m_0\) forces \(t\mid m_0\), and \(m=m_0/t\).
The main term for this vector is precisely \(|I|/(d x q)\).
The reduced numerator \(c_q\) is a unit. At fixed \(s,d,g\), the
extra coprimality with \(t\) belongs in the common sequence.

Here are the bookkeeping details for both estimates.

* The discarded 2-adic tail costs \(O(X^{-\eta/3})\) for \(0<\eta<1/10\).
  In the count there are \(O_k(X^{1-\eta})\) possible starts with some
  valuation too large. For each, the absolute weights sum to
  \(O(L^2\prod_i\tau_2(n+h_i))\), where \(\tau_2\) counts divisors.
  Use the pointwise divisor bound. In the main term the tail has
  probability \(O_k(X^{-\eta})\), and
  \(\sum_{\mathbf a}1/U\le\sum_{u\le X^k}\tau_2(u)^k/u\ll L^{2^k}\)
  by the divisor moments in (D5).
* There are \(L^{O(1)}\) valuation vectors and \(g,d\) choices,
  since \(g\) and the odd part of \(d\) are at most \(H^{k-1}\).
  At fixed \(s,d,g,q\), \(B=dq/s\) is determined. The other
  divisor tuples have multiplicity at most \(\tau_2(B)^{k-1}\).
  As \(B\) is odd, \(B\mid qd_{\rm odd}\), so including all bounded
  cutoffs and \(|\beta|\ll L^2\) costs at most
  \(L^{O(1)}\tau_2(q)^{k-1}\). At each \(q\) we may select the
  tuple giving the largest absolute inner sum, including all its
  frequencies, then charge this multiplicity.
* Split \(x\sim N,\ q\sim D\) dyadically, including singletons at 1.
  The weights \(f(gx)W(gx)\) and, when appropriate, the anchor
  weight and prime test are common to all moduli. The optional bound
  \(gx/P^+(gx)\le R(X)\) at the anchor also belongs here. For fixed other
  divisors, choosing the largest site (breaking ties by index), the
  joint modulus bounds and (B1)–(B2) require only a bounded number
  of intervals in \(x\), since \(U=xB\). For the exact prime ratio
  with \(j=0\), use \(P/Q=P^+(gx)^2/(xB)\). This imposes another
  interval in the ordering by \(P^+(gx)^2/x\). In either ordering
  a modulus-dependent interval decomposes into at most two binary
  blocks at each depth of a halving tree on the ordered list.
  For (B4) and (B5), the extra ordering costs only logarithms.
  At one depth split the moduli by their selected block, handling
  the two choices separately. Each group uses a restricted sequence.
  Apply the quadratic mean in (B4), or in Proposition 2.2 use outer
  weights supported on that group and scaled to have norm \(\sqrt D\).
  For a group of size \(l\) the resulting first-moment bound gains
  \(\sqrt{l/D}\,\|\alpha_{\rm block}\|_2/\sqrt N\) relative to the
  displayed first-moment scale, by homogeneity. Sum by Cauchy since
  blocks at that depth are disjoint. Ordinary intervals can still
  vary in each inverse sum.

## Poisson summation and the frequency budget

Put \(\nu=\log_X A,\ \theta=\log_X V,\ w=\nu+\theta-1\).
We prove the second range of (B1) for \(\theta\ge0.499\). The
other cases follow from the next section. Use dyadic exponents
\(\log_X(gN),\log_X(dD/(sg))\) for \(\nu,\theta\) below, changing
them by \(O(1/L)\), and put \(w=\max(0,\nu+\theta-1)\) in estimates.
The lower bound on \(U\) changes \(w\) by at most \(O(\log L/L)\).
Thus \(N=X^{\nu+o(1)},\ D=X^{\theta+O(\eta)+o(1)}\).

Smooth the indicator of \(I+h_j\) on the scale \(X^{1-\eta}\)
inside its endpoints, writing the weight as \(\phi(y/X)\). Take
\(0\le\phi\le1\) with bounded total variation and derivatives of
order \(l\) bounded by \(O_l(X^{l\eta})\). Replacing the count and
the main term by their smooth versions costs \(O(X^{-\eta/2})\)
in total, by the same divisor estimates as for the 2-adic tail.
Poisson summation in (B6), subtracting frequency zero and normalizing
by \(X\), gives
\[
 \frac1{d x q}\sum_{h\ne0}
 \widehat\phi\left(\frac{hX}{d x q}\right)e_q(hc_q\bar x),
 \qquad \widehat\phi(u)=\int\phi(v)e(-uv)\,dv .                    \tag{B7}
\]
This follows also by periodizing the smooth weight in the progression
variable and integrating its Fourier coefficients. Repeated integration
by parts permits truncation at \(F=\lceil X^{w+4\eta}\rceil\)
with total error \(O(X^{-2})\), since \(d x q=sU\ll X^{1+w+\eta}\)
and the derivative order can depend on \(\eta\). The weight
\((N/x)\widehat\phi(hX/(d x q))\) has bounded supremum and total
variation on the dyad uniformly in \(h,q\). Indeed
\(|u\widehat\phi'(u)|\ll1\) by integrating by parts on \(v\phi(v)\).
Partial summation therefore costs a constant times an interval
maximum. In each sign of \(h\) select one tuple per \(q\) as above.
The absolute estimate now divides the sum of those maxima by
\(dND\), up to \(X^{o(1)}\) for multiplicities, dyads and shifts.

For clarity, (B4) alone allows \(D_0=D/F\) when \(F\le D\).
Cauchy in \(q\) gives the bound
\[
 \preceq F\left(D^{3/16}N^{-1/5}+N^{-1/34}+(F/D)^{1/2}\right).      \tag{B8}
\]
In particular at \(\nu=\theta=(1+w)/2\) the first exponent is
\(w-(1+w)/160+O(\eta)\). This saves a power for
\(w<1/159\) with fixed slack. Treating the nonzero frequencies
as a bounded set would give the wrong range.

For the improvement use (B5) with \(T=X^u\). After multiplying by
\(F\), the three exponents, up to \(O(\eta)+o(1)\), are
\[
 w+\tfrac12((\nu-\theta)_+-u),\qquad
 (5w+\theta-\nu-u)/8,\qquad
 (14w+7\theta+8u-8\nu)/16 .
\]
Choose \(u\) halfway between
\[
 \max\{2w+(\nu-\theta)_+,\,5w+\theta-\nu\}
 \quad\text{and}\quad
 \nu-7\theta/8-7w/4 .
\]
The interval has a fixed positive width if
\[
                 30w<\theta,\qquad 54w+15\theta<16\nu              \tag{B9}
\]
with fixed slack. For the first lower bound when \(\nu<\theta\)
the second lower bound dominates. The second inequality follows from
\(38\nu+69\theta\le54-\epsilon+o(1)\), and this also gives
\(38w\le16-31\theta+o(1)\) on nonempty dyads. At \(\theta\ge0.499\)
this implies the first inequality with room. We have
\(u>w,\ u+\theta-\nu>w,\ \theta/2>w\) with room, and \(0<u<1\).
These verify the amplifier and block restrictions for sufficiently
small fixed \(\eta=\eta(\epsilon)>0\). All three exponents are then
strictly negative. This proves the claimed power bound here and
gives \(w<1/107\) with fixed slack on the balanced line.

## A large sieve for the smaller modulus

We need an estimate with only logarithmic losses when
\(X/A\) is as small as \(e^{\sqrt L}\). Here we prove it directly.
For a fixed interval \(J\) of \(m\)-integers of length \(K\)
(number of elements) let
\[
 F_q(x)=\mathbf1_{(x,q)=1}
 \left(\#\{m\in J:xm\equiv c_q\bmod q\}-K/q\right).
\]
The following bound holds for arbitrary units \(c_q\), any set of
\(q\sim D\), and \(|\lambda_q|\le\tau_2(q)^k\) on that set,
with zero weights elsewhere.
\[
 \left|\sum_{x\sim N}\alpha_x\sum_q\lambda_q F_q(x)\right|
 \ll L^{O(1)}\|\alpha\|_2\sqrt{(N+D^2)K}.                         \tag{B10}
\]

To prove it take \(x\) uniform modulo the lcm of all moduli. Then
\(\mathbb E|F_q|\le2K/q\) by counting the at most one unit \(x\)
per \(m\bmod q\). For \(l\mid q\),
\[
 \left\|\mathbb E(F_q\mid x\bmod l)\right\|_\infty
 \le (l/q)\tau_2(q).
\]
Indeed at a unit \(x_0\bmod l\) the conditional count is \(l/q\)
times the number of \(m\in J\) coprime to \(q\) in
\(c_q\overline{x_0}\bmod l\). Inclusion-exclusion over primes of
\(q\) outside \(l\) gives
\(K\varphi(q)/(q\varphi(l))+O(\tau_2(q))\) for that number.
The leading term cancels the conditional subtraction since there
are \(\varphi(q)/\varphi(l)\) unit lifts. At nonunits both vanish.
For \(l=(q,q')\), the two residues are conditionally independent
given \(x\bmod l\), by CRT. Thus the absolute cross moment is
at most \(2K l\tau_2(q)/(qq')\).

Consequently \(\mathbb E|\sum_q\lambda_q F_q|^2\ll K L^{O(1)}\).
Indeed majorize the gcd by \(\sum_{l\mid q,q'}l\), use
\(\tau_2(lv)\le\tau_2(l)\tau_2(v)\) and the harmonic divisor
moments in (D5), giving a final sum
\(\sum_{l\le2D}\tau_2(l)^{2k+2}/l\ll L^{O(1)}\).
The expectation is the sum of squared Fourier coefficients after
combining identical frequencies. The distinct frequencies, including
zero, are spaced by at least \(1/(4D^2)\) on the circle. For
\(Z(t)=\sum_{x\sim N}\alpha_x e(xt)\), bound \(|Z|^2\) at each
frequency by its mean on a disjoint arc of that length plus the
integral of \(|(|Z|^2)'|\) there. Parseval and
\(2\|Z\|_2\|Z'\|_2\ll N\|\alpha\|_2^2\) bound the sum of samples
by \(O((N+D^2)\|\alpha\|_2^2)\). Cauchy proves (B10).
Allowing restrictions to modulus-dependent intervals of \(x\) in
either or both orderings costs only logarithms. At each pair of
depths, group moduli by their selected intersection of blocks. Use
Cauchy over the groups, summing the squared coefficient norms on
disjoint intersections. The Fourier energies of the groups sum to
at most the same absolute cross-moment majorant, which drops
cross-group pairs. This also handles the absolute values over \(q\)
by choosing phases in \(\lambda_q\).

Set \(M=X/(dN)\). To impose \(d x m\le Y\) for an endpoint
\(0\le Y\le X\), split the prefix \(1\le m\le Y/(dx)\) into
maximal binary intervals in a tree of length a power of two covering
\([1,M]\). At a given length \(K\) there are \(O(M/K)\) possible
intervals and each \(x\) uses at most one. For each interval apply
(B10) with \(\alpha\) restricted to its \(x\)'s. Summing by Cauchy
costs \(O(\sqrt{M/K})\), cancelling \(\sqrt K\) down to the
scale \(\sqrt M\). Sum the depths and subtract the two endpoints.
Replacing the integer lengths by real lengths in the subtractions
costs \(O(L^{O(1)}N)\) before normalization, by summing
\(\tau_2(q)^k/q\). Thus (B6) contributes at most
\[
 L^{O(1)}\left(\frac{\sqrt{N(N+D^2)M}}X+\frac NX\right)
 \ll L^{O(1)}\left(\sqrt{A/X}+\frac{sV}{\sqrt X}\right).            \tag{B11}
\]
If \(M<1\) only the length correction is needed. The bound uses
\(D\asymp sV/t,\ N\asymp A/g\) on a nonempty dyad.
For \(V\le X^{1/2-\epsilon}\) choose \(\eta<\epsilon/2\).
This proves both rates, including \(\theta<0.499\) in the second
range. Split the union disjointly before summing. The argument
applies to a single ordered shift tuple as well as their sum.

## Why the short cofactor matters

There is no uniform \(X^{-c}\) estimate for arbitrary interval
restrictions on the prime factors in the balanced band. Here is a
family of boxes with the original weights, for one tuple of shifts.
It illustrates the limitation of a uniform estimate without deciding
the full signed sum.

Take a large \(X_0\), \(L_0=\log X_0\), \(M_0=e^{3\sqrt{L_0}}\),
one inert prime \(q_0\sim M_0^2\), and \(R=\sqrt{X_0/(q_0M_0)}\).
Use inert primes \(r\sim R,\ P\sim q_0 R\), \(a_0=rP,\ a_1=q_0\)
and, if present, \(a_2=1\). Take \(h_1=1,\ h_2=4\). Then
\(d_2\ge1/32\) by \(n\equiv4\bmod32\).
The [prime number theorem in progressions, Green, Proposition 4.2](sources/green-roth-primes-2005.pdf)
at modulus four gives \(\gg X_0/(M_0 L_0^2)\) pairs. Partition each
prime interval into \(O(M_0)\) intervals of relative width at most
\(1/(100 M_0)\). Some rectangle retains
\(\gg X_0/(M_0^3 L_0^2)\) pairs, by averaging alone.

Let \(a_*\) be the product of the lower endpoints there. Choose the
nearest integer \(k_*\) to \(3X_0/(2a_*)-1/2\), then take integer
endpoints \(X_1,X_2\) nearest to \((k_*+0.4)a_*,(k_*+0.6)a_*\).
Both lie in \([X_0,2X_0]\) eventually. For every retained pair,
\(1\le a_0/a_*\le1+0.03/M_0\) and \(k_*\le2M_0\).
Thus the allowed multiples of \(a_0\) are the same at both endpoints,
with indices \(1,\ldots,k_*\), even after trimming \(H\).
Here \(P\asymp Q=rq_0\), \(U\asymp X_0 M_0\), all the cutoffs in
(D5) hold, \(\beta(a_0)=1\) and the sign is constant.
Both \(W(a_0)\asymp L_0^{-1/2}\) and \(W(q_0)\asymp1\) are affine
in the log-divisor argument. Their product increases by a relative
\(O(1/(M_0\sqrt{L_0}))\) between endpoints.

After removing the common sign, the normalized actual count with
weights therefore cannot increase, since \(X_2/X_1-1\gg1/M_0\).
The normalized CRT main term can decrease by at most a negligible
fraction. More precisely, if \(D_i\) is the normalized
discrepancy on the rectangle and \(B_i\) its positive normalized main
term, then
\[
 D_2+B_2\le(1-c/M_0)(D_1+B_1),\qquad
 B_2\ge(1-o(1/M_0))B_1 .
\]
The second inequality uses \(|I|/X=1-O(H/X)\) and monotonicity of
the affine weights. Hence
\[
 \max_i |D_i|\gg B_1/M_0
 \gg (q_0 M_0^3 L_0^{5/2})^{-1}=X_0^{-o(1)} .
\]
This example permits a singleton neighbour modulus and narrow prime
intervals. It does not rule out more cancellation across boxes.

## What divisor switching leaves

Changing the site in (B6) is legitimate because every full divisor
has its own coefficient. At fixed \(U\) both inequalities in (B1)
are easiest for the largest divisor. For example, divisor exponents
\((0.27,0.65,0.22)\) give \(U=X^{1.14+o(1)}\) for coprime divisors.
Choosing the middle site gives \(V=X^{0.49+o(1)}\)
even though the anchor would leave \(X^{0.87+o(1)}\).

Switching to the complementary divisor is different. For
\(\epsilon(y)=1\) in the notation of (D1), put \(Y=\operatorname{oddpart}(y)\)
and write \(\chi_4\) for the nonprincipal character modulo four.
For any weight \(F\) one has the exact identity
\[
 \sum_{a\mid Y} f(a)F(a)=
 \sum_{u\mid Y}\chi_4(u)
 \sum_{\substack{r\mid u\\ p\mid r\Rightarrow p\equiv1\bmod4}}
                     \mu(r) F(Yr/u).                               \tag{B12}
\]
Indeed \(t=Y/a\) gives \(\chi_4(a)=\chi_4(t)\), but one must still
exclude split prime factors of \(a\). Expand that exclusion over
\(r\mid a\) and put \(u=tr\). For \(F=1\) this restores exactly
the original inert support. For a restricted \(F\), \(r\) can be
as large as \(a\), so \(u\) can reach \(Y\) even for small \(t\).
At the anchor the prime and band tests still apply to \(Yr/u\).
The switched count also needs comparison with the original CRT
main term. The substitution by itself gives no uniform shortening.

Even ignoring this weight problem, take three distinct inert primes
in dyads \((X^\alpha,2X^\alpha]\) with exponents
\((0.54,0.27,0.27)\) and shifts \((0,4,8)\).
The 2-adic class \(1\bmod4\) works and \(P\asymp Q\).
Here \(U=X^{1.08+o(1)}\). No choice of site meets (B1).
On the scale \(y\asymp X\) with bounded 2-part, even replacing
the first size by its ideal complementary size leaves exponents
\((0.46,0.27,0.27)\). With the largest site this gives
\(\theta=0.54\) and \(38\nu+69\theta=54.74>54\).
Complementing either neighbour gives a size \(X^{0.73+o(1)}\)
and the other two exponents sum to at least \(0.73\).
These comparisons use products of sizes, as for compatible divisors
whose overlaps divide fixed shift differences. The near-cubic boxes
with all three exponents \(1/3\) also fail the size tests already at
\(U\asymp X\). Thus these switches do not cover the remainder in
(B3). A new estimate would have to exploit more than the size change,
for example the joint structure of both neighbour residues when
\(V\) is much larger than the inverted variable.
