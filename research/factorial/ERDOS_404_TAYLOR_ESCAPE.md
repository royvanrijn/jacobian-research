# Factorial phase escape at arbitrary Taylor order

Fix a positive boundary \(N\) divisible by \(p^r\). A fine
frequency cannot have arbitrarily small phases throughout a
long enough sequence of factorial sites, even with irregular
gaps. The [affine recurrence](ERDOS_404_SPARSE_PHASE.md#a-recurrence-with-no-unknown-boundary-parameter)
uses \(N^2 x=0\bmod1\) at the initial phase \(x\).
Here the nilpotence order can grow. The bound depends on the
physical span of consecutive observations and the order.

The key is a real recurrence forced by integer cofactors.
The real solution runs in a space of truncated polynomials.
Dividing by a long factorial product in that space forces the
first phase below its minimum possible nonzero magnitude.

## An integer test on irregular observations

Take any prime \(p\) and reverse distances
\(p^r>d_0>d_1>\cdots>d_b\ge1\). Test the sites \(N-1-d_i\).
Take \(1\le t\le r\), put \(J(l)=v_p(l!)\), and define
\[
 U=t+J(d_0),\qquad h\ge1,\qquad h v_p(N)\ge U .
\]
Let \(x_0\) be a centered rational of exact denominator \(p^U\),
and let \(x_i\) be the centered representative modulo one of
\[
                  x_0\prod_{j=d_i+1}^{d_0}(N-j).
\]
In particular these are the phases of any fine frequency whose
order in the first site's factorial units is \(p^U\).

Assume \(b\ge h\), and put
\[
 G=\max_{0\le i\le b-h}(d_i-d_{i+h}),\quad
 C=h!(1+d_0)^{hG},\quad l=b-h+1 .
\]

**Theorem (Escape at arbitrary Taylor order).** If
\[
          d_0!/d_l! > p^U\, C\, d_0/d_l,                       \tag{1}
\]
then
\[
                      \max_i |x_i| \ \ge\ 1/((h+1)C).          \tag{2}
\]
The bound holds for every allowed \(N\), including arbitrary
extra divisibility. No phase closer to the boundary than
the last observation is used.

**Proof.** Work modulo \(T^h\) and use the coefficient rows of
\[
             P_{ij}(T)=\prod_{d_j<k\le d_i}(T-k),\qquad i\le j .
\]
For fixed \(i\), any \(h\) different rows indexed by \(j\ge i\)
are independent over the reals. To see this, remove row and
column signs and the absolute constant factors. The resulting
row for a product of length \(n\) gives the coefficients through
degree \(h-1\) of
\[
                E_n(T)=\prod_{j=1}^n(1+c_jT),\quad c_j>0
\]
for a common sequence of reciprocals. The determinant for
lengths \(n_1<\cdots<n_h\) is positive. For \(h=1\) it is one.
Subtract the preceding row from each row after the first,
working from the bottom. Expand on the first column and use
\[
       (E_v-E_u)/T=\sum_{j=u+1}^v c_j E_{j-1}.
\]
Multilinearity gives a positive sum of smaller determinants
since the ranges are disjoint and ordered. This argument
concerns coefficient minors. For comparison,
[Díaz, Mainar and Rubio, Theorem 3](https://doi.org/10.1007/s10915-023-02323-1)
treat elimination on collocation matrices at distinct nodes.
Here all coefficients are taken at zero.

For every consecutive \(h+1\) observations starting at \(i\),
the alternating maximal minors of the rows of \(P_{ij}\)
give an integer relation modulo \(T^h\). Both end coefficients
are nonzero. All the minors have absolute value at most \(C\)
by the sum of absolute coefficients of each product and the
determinant expansion. Substituting \(N\) and multiplying by
\(x_i\) gives a relation on the phases modulo one, since
\(N^h x_i\) is integral. If (2) fails strictly, its real left
side has absolute value less than one and hence equals zero.

Consequently there is a real linear functional \(f\) on
\(\mathbb R[T]/T^h\) with \(f(P_{0j})=x_j\) for every \(j\).
Fit the first \(h\) values by independence. Every local relation
also holds on the global rows by multiplication by \(P_{0i}\).
Its last coefficient is nonzero, proving the assertion successively.

Now set \(V=P_{0l}\), \(f_V(B)=f(VB)\). Its values on the last
\(h\) local rows \(P_{lj}\), \(l\le j\le b\), are \(x_j\).
This integer coefficient matrix has determinant of magnitude at
least one, and the span of these observations is at most \(G\).
Cramer's rule gives \(|f_V(T^j)|\le C\) for \(0\le j<h\).
The sum of absolute coefficients of \(V^{-1}\) through degree
\(h-1\) is bounded by the convergent product
\[
 \frac{d_l!}{d_0!}\prod_{k=d_l+1}^{d_0}(1-1/k)^{-1}
                  =\frac{d_l!}{d_0!}\frac{d_0}{d_l}.
\]
Thus \(|x_0|=|f_V(V^{-1})|<p^{-U}\), contradicting its exact
denominator. Only the integer relation is evaluated modulo one.
All matrix inverses in the proof are over the reals.

## A necessary list size at every divisible boundary

Return to \(p=257\). Use the [polynomial induction hypothesis](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps)
through \(s=R-1\) for the block \(R\le r<R^3\) starting at
\(R=19\) and iterated by cubing. We give a test in a **nested**
window. Its parameters in this section are
\[
 a=\lceil3\log_p r\rceil,\quad W=p^a,\quad
 P=p^{\lceil a/3\rceil},\quad A=N-W,\quad X=N-2P,\quad
 s_*=\lfloor(r/p)^{1/9}\rfloor .
\]
Thus \(r\le P<pr,\ W\asymp_p r^3\).
For large \(r\), \(a\le s_*\le s\) and \(U_{s_*}\le p s_*^9\le P\).
The window fits in the scheduled cap
\(W_0=p^{\lceil9\log_p R\rceil}\).

If a target fails in the scheduled cap, some target fails here.
Indeed pay on \([N-W_0,A)\) through \(J(A)-J(N-W_0)\).
Every endpoint of this prefix has its cap available for backward
placement since its depth \(d\le \log_p W_0\le s\) and its distance
from the left cut is divisible by \(p^d\). Use ordinary forward
subtraction and divide out the known factorial multiplier, including
its unit. The residual target in \(A!\) units has precision
\(D+r\), where \(D=J(W-1)\). A witness would give the original
target. The empty prefix needs no payment.

Apply the [exposed-pairs law](ERDOS_404_POSITIVE_FILTER_CUT.md#the-physical-allocation)
and [deterministic pool](ERDOS_404_PHASE_BANDS.md#setting-and-available-observations)
with these local parameters, using \(s_*\) in the coarse precision
\(D+s_*\). Their proofs use the schedule only to supply interior
covers to depth \(a\), a terminal cover of length at most \(P\),
\(a<r\) and the upper bounds \(r\le P=O_p(W^{1/3})\). Equality
\(r=P\) is harmless in the cost. The payment on the last \(2P\)
sites still fits since all interior depths there are at most
\(\log_p P\) and the cap at \(N\) fits after \(N-P\).
Use \(H=W^{0.63+o(1)}\ge W^{0.63}\) and the
[large matched classes](ERDOS_404_PHASE_BANDS.md#a-common-exceptional-set-from-signed-removal)
for this one residual target and law. Their orders are given by
\(s_*<t\le r\).

**Corollary (A lower bound using only a distant interval).**
Fix \(0\le\eta<1/3\) and \(\kappa>0\) with
\[
                  \kappa+\eta+\max(\kappa,\eta)<0.63 .
\]
Put \(T=P\lfloor W^\eta\rfloor\). For all sufficiently large
\(r\), a failure forces **more than** \(W^\kappa\) large matched
classes at every layer cut \(B\) from \(A\) to \(N-3T\).
The test needs shifts only on pool sites in
\([N-3T,N-2T)\). For \(\eta=0\) the exponent can approach
\(0.315\) from below. For \(\eta=0.1\), a band farther away by
a factor of order \(W^{0.1}\), one can take \(\kappa=0.26\).

**Proof.** Suppose the list size \(m\le W^\kappa\). Choose
\(\eta+\max(\kappa,\eta)<\ell<0.63-\kappa\) and
\(L=\lfloor W^\ell\rfloor\). Since \(mL<H\), the common tiny
phase lemma gives a fine class whose distances are below
\(p^{-L}\) at all but fewer than \(m\) pool sites. The proof
of that lemma works with the pool restricted to the indicated
interval. Keep just the first site of each available pair there
and discard any exceptions.

Use the reverse distances \(N-1-n\) of these remaining sites
in decreasing order. They lie between \(2T\) and \(3T-1\).
Their first phase at a full extension \(k\) has exact denominator
\(p^{t+J(d_0)}\), since \(t=r-v_p(k)\) and
\(v_p(N-j)=v_p(j)\) for \(0<j\le W\). Take
\[
                 h=\lceil (r+J(3T))/r\rceil=O_p(W^\eta).
\]
Thus the theorem applies to all \(p^r\)-divisible boundaries as
far as the order is concerned. By the deterministic pool count,
any interval of \(O_p(m+h+a^{10})\) layers with a sufficiently
large implied constant contains at least \(h+1\) retained sites.
Consequently
\[
 G=O_p(m+h+a^{10}),\qquad
 \log_p((h+1)C)\le W^{\eta+\max(\kappa,\eta)+o(1)}=o(L).
\]
The same interval estimate at both ends gives
\(d_0-d_l=T-o(T)\). The left hand side of (1) has logarithm
of order \(T\log T\) while \(U=O_p(T)\) and
\(\log C=o(T)\) because \(\max(\kappa,\eta)<1/3\).
This verifies (1), and (2) contradicts the small phases.

This is a lower bound at a fixed matched-mass threshold. The
[cube-root construction](ERDOS_404_POLYNOMIAL_WINDOWS.md#many-paths-after-matching-at-the-prescribed-target)
can count more paths at a different cost. Here the available
interval may move away from the terminal point, and the bound
uses its exact factorial recurrence even if its precision
exceeds every fixed multiple of \(r\). Counting the surviving
paths does not exclude cancellation on them. Both the dense
case and the finite bridge above depth eighteen remain open.

## Integer checks

Run the [cofactor checks](verify_erdos404_taylor_escape.py) from
the repository root.

    python3 research/factorial/verify_erdos404_taylor_escape.py

The checker tests irregular coefficient minors and the actual
phase relations at several orders, including higher valuation.
It checks (1) and (2) by integer comparisons. These finite
instances do not verify the asymptotic induction.
