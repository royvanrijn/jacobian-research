# Joint short-window counts for quadratic forms from several fields

Let \(R_i\) be a fixed finite family of genera of primitive positive
definite binary quadratic forms of negative discriminants \(d_i\). For
each slot take \(E_i\) to be its genus values or the values of one fixed
class in it. Put \(b_i=b(d_i)\), \(L=\log x\), and choose \(n\) uniformly
from \(1,\ldots,\lfloor x\rfloor\). Use the common coordinate scale
\(\sqrt L\) and write \(Y_i(I)=\#\big(E_i\cap(n+\sqrt L\,I)\big)\) for
a bounded half-open interval \(I\). The intensity in this coordinate is
\(b_i\). In what follows each field, order, genus, class, window, and
moment order is fixed. [Bernays and the mean-spacing normalization](HEIMRATH_POISSON_QUADRATIC_FORMS.md)

## The density of shared values

There is an unconditional constant \(b_{ij}\ge0\) with
\[
 \#(E_i\cap E_j\cap[1,x])=b_{ij}\,x/\sqrt L+o(x/\sqrt L).
 \tag{1}
\]
For distinct fields, \(b_{ij}=0\), and the count is
\(O_{d_i,d_j}(xL^{-3/4})\). For a common field \(F\), put
\(B=\{p:p\mid 2d_id_j\}\). If \(S_{i,p}\) is the local value set of
\(R_i\), then
\[
 b_{ij}= b_i\prod_{p\in B}
      \frac{\mu_p(S_{i,p}\cap S_{j,p})}{\mu_p(S_{i,p})}.
 \tag{2}
\]
In particular (2) is symmetric. The same calculation gives the leading
constant for the intersection of any fixed number of genera from one
field, by replacing the pair intersection in each numerator with their
full intersection and taking \(B\) to contain the bad primes for the
whole family. Each exact nonempty label pattern among such genera has a
constant by finite inclusion-exclusion. Replacing genera by classes
preserves these constants by the Bernays class–genus excess bound.
If the numerator at a prime vanishes, there are no positive shared values:
a nonzero local value in both sets has a common open neighbourhood by
square-unit stability.

Here is the arithmetic estimate that treats distinct fields and later
handles repeated offsets. Suppose the product of indicators in a shift
sum has \(m\) distinct integer positions. At position \(a_r\), let
\(\ell_r\) be the rank of the quadratic characters of the fields whose
indicators occur there, as characters on the units modulo a fixed
common multiple of their conductors. Let
\(\beta_r=1-2^{-\ell_r}\) and \(\Delta=\prod_{r<s}|a_r-a_s|\).
Uniformly in the positions, the unnormalized expectation numerator is
\[
 \ll xL^{-\sum_r\beta_r}J_m(\Delta)+x^{1/20},
 \qquad J_m(u)=\prod_{p\mid u}(1+2m/p).
 \tag{3}
\]
At a good prime, the condition at slot \(r\) includes even valuation if
any field tested there is inert. The set of such primes is the complement
of simultaneous splitting in the fields of the slot. The common kernel
in the reduced residue group has index \(2^{\ell_r}\). Indeed evaluation
of a basis of the characters surjects onto \(\{\pm1\}^{\ell_r}\), since
a proper image would give a relation among them. Fixed-progression Mertens
therefore gives exponent \(\beta_r\). Omit primes dividing \(\Delta\),
primes dividing the fixed product of the \(2d_i\), and \(p\le2m\). At
each retained prime, forbid valuation one in the active slots. If there
are \(j_p\) such slots, their excluded residue classes are disjoint
modulo \(p^2\), and the deleted mass is \(j_p(p-1)/p^2\). Apply exactly
the prime-square upper bound for one field with \(j_p\le m\). The main
product has first-order logarithm \(-\sum_{p\le z}j_p/p\), and its
quadratic corrections converge. Restoring the collision-prime factors
costs at most \(J_m(\Delta)\). This proves (3). For two different fields
at the same position, the character rank is two, giving (1) with zero
constant. [Prime-square upper sieve and the mean collision factor](HEIMRATH_POISSON_MOMENTS.md#upper-bounds-at-every-fixed-order)
· [Williams, Mertens in fixed progressions](sources/williams-mertens-ap-1974.pdf)

For the same-field case, let \(B\) contain \(2\) and the primes of the
discriminants in the intersection. Let \(F\) have fundamental discriminant
\(D\) and quadratic character \(\chi\). At good primes the local value
sets for all the forms agree. For a common candidate \(n=rm\) take \(r\)
to be exactly its \(B\)-part and define \(g(m)\) to indicate \((m,B)=1\)
and even valuations at the inert primes outside \(B\). The exact genus
local-to-global criterion makes the intersection indicator
\(P_r(m)g(m)\), where \(P_r(m)\) tests the desired local intersection at
\(B\). On units, \(P_r\) depends only on \(m\) modulo
\(Q=8\prod_{p\in B,\,p>2}p\), by stability under multiplication by
local squares. This modulus is a multiple of the conductor of \(\chi\).
[Integral local-to-genus criterion](HEIMRATH_CORRELATION_BRIDGES.md#local-membership-and-its-rough-component)

For each fixed Dirichlet character \(\eta\) modulo \(Q\), the twist
\(g\eta\) has prime mean \(\tfrac12\) when \(\eta\) is the principal
character or \(\chi\), and zero otherwise. To verify the prime-mean
hypothesis of de la Bretèche–Tenenbaum, use \(g(p)=(1+\chi(p))/2\)
outside \(B\) and the prime number theorem in the fixed progressions
modulo \(Q\). The result is \(\sum_{p\le t}g(p)\eta(p)\log p=
\tfrac12(1_{\eta=1}+1_{\eta=\chi})t+O_{A,Q}(t/(\log t)^A)\) for
every fixed \(A\). The functions are bounded, so the squared prime
term and all higher prime power terms required for
\(\mathcal F(r_0,\sigma)\) converge absolutely for \(1/2<\sigma<1\).
The prime magnitude bound on each range \(v<p\le w\) has coefficient
\(r_0=1/2\) by Mertens in the fixed split classes. The stated prime
number theorem verifies (1.2) with any fixed \(A>3\). Theorem 1.2's
leading coefficient vanishes at prime mean zero because \(1/\Gamma(0)=0\).
At the two other twists the series agree coefficientwise, since
\(g(m)=1\) implies \(\chi(m)=1\). Their common leading constant
\(c_g>0\) follows by factoring off
\(\zeta(s)^{1/2}L(s,\chi)^{1/2}\). The correction at good inert primes
is \(\prod_{\chi(p)=-1,\,p\notin B}(1-p^{-2s})^{-1/2}\), absolutely
convergent at one, and the factors at \(B\) are finite and nonzero.
Consequently finite character expansion gives, for fixed \(r\),
\[
 \sum_{m\le x/r} g(m)P_r(m)
 =\frac{c_g x}{r\sqrt L}\,\mathbb E_{u\in(\mathbb Z/Q)^\times}
          [P_r(u)(1+\chi(u))]+o_r(x/\sqrt L).
\]
[de la Bretèche–Tenenbaum, Theorem 1.2 and (1.10)–(1.12)](sources/breteche-tenenbaum-selberg-delange.pdf)

In the displayed expectation, \(P_r(u)\chi(u)=P_r(u)\).
For any positive integer representative \(m\bmod Q\) with \(P_r(m)=1\),
fix one of the tested genera, and let \(a\) be a positive leading
coefficient of a form in it. The rational norm symbol \((rm/a,D)_p\)
is \(1\) for \(p\in B\) by the prescribed local representation, and
at infinity by positivity. At good primes the product of symbols is
\(\chi(m)/\prod_{p\notin B}\chi(p)^{v_p(a)}\). The denominator is
one, since \(a\) itself is represented by that form and so has even
valuation at every good inert prime. Hilbert reciprocity gives
\(\chi(m)=1\). This argument does not require \(g(m)=1\) in testing the
residue mask, which is essential when taking its Haar mean.

First sum over \(r\) with each \(v_p(r)<J\) for fixed \(J\). The
contribution from some \(p^J\mid n\), \(p\in B\), is bounded by the
one-slot prime-square sieve of the same good-prime conditions on
\(n/p^J\). After dividing by \(x/\sqrt L\) its limsup is
\(O_B(\sum_{p\in B}p^{-J})\), so let \(J\to\infty\). For Haar measure
at the bad primes, the probability of the valuation profile of \(r\) is
\(r^{-1}\prod_{p\in B}(1-1/p)\). Conditional on this profile the unit
components give precisely the uniform mask average: the factors
\(r/p^{v_p(r)}\) are fixed units in each component and the CRT
identifies the independent units of the required precisions. Thus the
intersection count has constant
\(2c_g\prod_{p\in B}\mu_p(\bigcap_i S_{i,p})/\prod_{p\in B}(1-1/p)\).
Apply the same formula to the single selected genus with the same \(B\)
and use Bernays to identify its constant. This proves (2), including
zero intersections.

For example, the values of \(x^2+4y^2\) are contained in the sums of
two squares. Their shared intensity on the \(\sqrt L\) scale is
\(3b(-4)/4\): the two indicator sets agree at odd primes, and the
dyadic singleton masses of the smaller and larger sets are \(3/8\) and
\(1/2\), respectively. [Dyadic formulas](HEIMRATH_POISSON_QUADRATIC_FORMS.md#local-densities-at-2)

## Normalized local averages for labelled tuples

For a fixed label at each slot, let \(\mathfrak S_{\boldsymbol i}(\mathbf h)\)
be the product of the joint local densities divided by the product of
the individual singleton masses, using each slot's own local set. For
distinct \(h_1,\ldots,h_k\), absolute convergence of the nonzero factors
and the uniform bounds for Heimrath's series extend to these products.
For fixed bounded half-open intervals \(I_j\) of positive length,
\[
 \sum_{\substack{h_j\in TI_j\cap\mathbb Z\\h_j\ \mathrm{distinct}}}
    \mathfrak S_{\boldsymbol i}(\mathbf h)
 =T^k\prod_j |I_j|+O_{\boldsymbol d,\boldsymbol I,k}
             \left(\frac{T^k}{\log T\log\log T}\right).
 \tag{4}
\]
For the complete CRT calculation, each slot has its own normalized
local indicator with integral one. Averaging over its free shift gives
one for every fixed base residue. The tail and boundary proof for the
unlabelled formula applies with these exact local changes. Away from the
fixed bad primes, at \(p\nmid\prod_{i<j}(h_j-h_i)\), the disjoint
obstructions give joint density \(1-j_p/(p+1)\) with \(j_p\) inert
slots, and the normalized factor is \(1+O_k(p^{-2})\). At a collision
prime the mass is at least \(1-k/p\) and the normalized factor at most
\((1+1/p)^k\). At each bad prime use the positive singleton estimates
and the union bound for each slot's own truncation error. These are all
the inputs to the periodic approximation and conditional collision count
in the proof of (3) of the moment note. The same proof allows distinct
fixed anchors with their own labels and with the anchor series as the
mean. [Anchored box average and error estimates](HEIMRATH_POISSON_MOMENTS.md#singular-series-averages-with-fixed-anchors)

## Exact limiting covariance under the pair inputs

Under ZF and G, for every two slots and bounded half-open intervals,
\[
 \lim_{x\to\infty}{\rm Cov}(Y_i(I),Y_j(J))=b_{ij}|I\cap J|.
 \tag{5}
\]
The order-one expectations tend to \(b_i|I|,b_j|J|\) by Bernays.
Expand the product of the counts over two offsets. For distinct offsets,
translate to a zero first offset, apply the mixed pair estimate and sum.
The translation costs \(O(\sqrt L/x)\) per tuple. The pair error is
\(o(1/L)\) per tuple uniformly for offsets \(O(\sqrt L)\), by the
logarithmic saving and polylogarithmic collision factor. The main term
is \(b_i b_j |I||J|+o(1)\) by (4). At an equal offset, (1) gives
expected product \(b_{ij}/\sqrt L+o(1/\sqrt L)\), again after endpoint
translation. Summing these over \(I\cap J\) gives (5). The same proof
works for classes by the mixed class comparison. Thus for different
fields the covariance tends to zero even with overlapping intervals.
For same-field pairs, exact shared mass can force a positive covariance
in any Poisson-scale limit. In the example above, a proposed independent
pair of Poisson processes would contradict (5). The contradiction uses
uniform integrability, supplied by the already proved moment upper
bounds for the two individual counts. [Mixed logarithmic-shift pair theorem](HEIMRATH_CORRELATION_BRIDGES.md#statement)
· [Mixed class comparison](HEIMRATH_CLASS_CORRELATIONS.md#consequences-for-correlations-moments-and-patterns)

## Distinct fields and higher joint orders

Choose at most one label for each field. In a product of labelled
falling factorials of counts, the windows for a given label are
pairwise disjoint, or one uses a single falling factorial for that label.
Windows of different labels may overlap. All terms with a repeated
offset altogether contribute \(O(L^{-1/4})\). Indeed, partition the
slots according to equality of offsets. For a partition with \(m\)
distinct offsets and a repeated block, that block involves at least
two distinct fields. Its exponent \(\beta_r\) in (3) is at least \(3/4\),
and every other exponent is at least \(1/2\). With all offsets in a
fixed box of side \(O(\sqrt L)\), the sum of \(J_m(\Delta)\) is
\(O(L^{m/2})\) by the divisor mean used in the one-field proof. The
normalized remainder \(O(L^{m/2}x^{-19/20})\) is smaller. There are
only finitely many partitions at the chosen order.

For the remaining distinct-offset terms, write
\(\rho_{\boldsymbol i}(\mathbf h;x)=x^{-1}\sum_{n\le x}
\prod_{j=1}^k 1_{E_{i_j}}(n+h_j)\). By (4), the necessary and sufficient
condition for the chosen mixed factorial moment to have the independent
Poisson value is the single signed estimate
\[
 \sum_{\substack{h_j\in\sqrt L\, I_j\cap\mathbb Z\\h_j\ \mathrm{distinct}}}
 \left[\rho_{\boldsymbol i}(\mathbf h;x)
     - L^{-k/2}\prod_{j=1}^k b_{i_j}\,
                  \mathfrak S_{\boldsymbol i}(\mathbf h)\right]=o(1).
 \tag{6}
\]
Requiring (6) at every fixed order and allowed collection of windows
is equivalent to convergence to independent Poisson processes with
intensities \(b_i\), by the bounded higher moments and the joint
moment and Laplace-functional argument for one genus. A finite union
bound, using the class–genus coupling for each field, transfers the
joint law between genera and their specified classes. The pair inputs
give all second-order instances, including (5). [Joint factorial-moment criterion](HEIMRATH_POISSON_MOMENTS.md#joint-poisson-laws-point-processes-and-gaps)

Even without the pair inputs the superposed process for distinct fields
has simple subsequential limits. Tightness and stationarity follow
coordinatewise. For each fixed open interval of length \(\eta\), (3)
and the summed collision factor give an \(O(\eta^2)\) limsup bound for
two distinct represented sites, allowing any labels. Repeated sites
of different labels have probability tending to zero by the one-position
bound. Cover a fixed compact interval by \(O(1/\eta)\) overlapping
intervals of this size and use Portmanteau as in the one-field argument.
This gives simplicity in the limit. The limit has total intensity
\(\sum_i b_i\) by the first moment and uniform integrability.

For the Gaussian and Eisenstein labels, Iyer's Corollary 1.3 and
Theorem 1.6 concern a fixed nonzero shift and a representation-weighted
input on power-length windows. The simultaneous-representation
results of Donnay, Ellers, O'Connor, Thompson and Wood address existence
of common values. These are different conclusions from the common-value
constants, mixed covariance and signed Poisson criterion above.
[Iyer, arXiv:2505.23428](https://arxiv.org/pdf/2505.23428)
· [Donnay et al., arXiv:1708.04877v1, Theorems 1 and 7](https://arxiv.org/pdf/1708.04877v1)
