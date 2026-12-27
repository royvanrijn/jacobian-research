# Paying different factorial labels with one common correction set

There is a way to control the cost of matching without discarding the
location of the errors. At \(p=257\), prescribe the low label of each of
\(4W\) binary masks on a critical interval of length \(W\). Their sum
can realize **every joint constant and derivative** up to one correction
from a fixed set of size \(p^{r^{0.63+o(1)}}\). The set works for all
lists of labels. It is determined before the boundary parameter is known.

The copies here are analytical. The last part of the argument gives
a consequence for **one** legal payment. For any earlier carry law, test
how well its normalized squared masses can be redistributed by the
correction set. Any failure to reach uniformity this way forces a strict
collision gain by the legal payment, even below the logarithmic loss
in the [block expansion estimate](ERDOS_404_BLOCK_EXPANSION.md).
This leaves a specific case where the estimate gives no gain.

## Boundary and hypotheses

Use the [short aligned cut](ERDOS_404_BLOCK_EXPANSION.md#returning-to-the-prescribed-boundary).
Take \(R_0=19,\ R_{j+1}=R_j^3,\ R=R_j\le r<R^3\) and assume
all-label binary coverage through \(R-1\) at all divisible boundaries
in the [polynomial caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
Let \(r\) be sufficiently large. Fix \(p^r\mid N>0\) and an integer
\(0\le s\le r^{0.07}\). Write
\[
 A=N-W,\quad D=v_p((W-1)!),\quad q=p^{D+s},\quad M=p^{r-s},\quad Q=qM .
\]
In particular \(W\sim r/\log_p r,\ D+s<r,\ Q\le (W-1)!\) and
\(\log((W-1)!/Q)=o(W)\), as in the
[section count](ERDOS_404_PROGRESSIONS_AT_ONE_TARGET.md#the-terminal-sections).
Use natural logarithms unless a base is specified. The site polynomials are
\[
 P_i(X)=\prod_{d=W-i}^{W-1}(X-d),\quad 0\le i<W,\qquad
 P_i(N)=(A+i)!/A! .
\]
For \(V=\sum_i v_iP_i\) with binary coefficients the label
\(b\in[0,q)\) is \(V(0)\bmod q\), also \(V(N)\bmod q\).
In the additive group \(G_*=\mathbb Z/M\oplus\mathbb Z/p^D\)
let \(B_b\) be the set of all pairs
\[
                ((V(0)-b)/q,\ V'(0))\in G_* .
\]
The actual high section \(S_b\subseteq\mathbb Z/M\) is its image under
\[
             \varphi_N(x,y)=x+(N/q)y\bmod M.
\]
Indeed \(Q\mid N^2\) and \(M\mid (N/q)p^D\). The second factor in
\(G_*\) allows **all** slopes, including at the first divisible boundary.

## Transferring a label to the next mask

Use the partition in the block expansion proof above. The marked pieces,
terminal interval and initial sites called startups in the unmarked
blocks together have length
\[
                             h\le r^{0.63+o(1)}.
\]
Call all other sites active. The partition can be fixed independently
of \(N\). All distances and interior valuations are fixed, and all
local residue tests through \(D+s\) use the specialization at zero.
Marked and terminal pieces can pay their incoming requests. At each
unmarked block let \(g\) be its change in factorial valuation, \(a\)
its startup precision, and use units of the factorial at its start.
Active weights vanish modulo \(p^a\). Each new request modulo \(p^g\)
is obtained by subtracting the preceding payments and dividing by the
actual preceding multiplier, including its unit.

We use the [four groups](ERDOS_404_MATCHED_HIGH_MOMENTS.md#four-groups-at-a-local-request)
with all sites present. For every request we can choose four startup
labels \(c_j\bmod p^a\) adding to it there, each with a startup
witness, such that **each of the four groups** can pay every lift
of its label modulo \(p^g\). To check the fourth as well, take the
same heavy split. Its normalized low mass is at least \(p^{-H}/8\)
in the notation of that proof. Use (3) there on templates 4 and 5,
just as for the other three pairs. Cauchy–Schwarz bounds the sum
of absolute Fourier coefficients above order \(p^a\) by
\(2p^H\epsilon\) with \(\epsilon=p^{-5H}/100\). The extra bits in
this group multiply the transform by factors of modulus at most one.
The mass at every lift is therefore positive. Fix one canonical
whole-group mask at every attainable group label, for example the
first in lexicographic order. The choice depends only on the group,
block and full group label.

**Lemma (Complementary transfers with prescribed site counts).**
Take \(k=4W\) columns, each with its own block request. At each active
site prescribe an integer count from \(W\) to \(3W\). The columns can
be filled with binary masks paying their requests so the actual counts
equal the prescribed ones on active sites, except for a shortfall on
the active sites of group 4. That shortfall is the bitwise complement
there of one canonical group-4 mask. The same holds with any one
group designated last by permuting the groups.

**Proof.** Give the columns outgoing groups \(1,2,3,4,1,2,\ldots,4\).
Connect column \(j\) to \(j+1\) on the outgoing group of \(j\).
There is a formal edge out of the last column with no receiver.
On every real edge the receiver uses the bitwise complement of the
sender on the **active** sites of that group. Thus each edge contributes
one use of each such site, counting also the formal receiver for now.

For a fixed group there are \(W\) sends, and \(W\) receives except
that group 4 has \(W-1\) actual receives. Sending and receiving
within the same group never meet in one column. At least \(2W\) slots
per active site are therefore free. Fill those bits first, choosing
the number of ones to be the prescribed count minus \(W\).

Now process columns in order. At a column split the startup request
as above. In each group other than its outgoing group use a startup
witness and the already fixed active bits, including the incoming
complement if present. The remaining label is a lift of the outgoing
group's startup label. Use its canonical whole-group mask. This
determines the next incoming complement. Every column is legal and
the only unreceived complement is the last one. \(\square\)

## Decoding the corrections

**Theorem (A common correction set for arbitrary labels and slopes).**
There is a set \(T_*\subseteq G_*\), independent of \(N\) and of
all requests, with
\[
 \begin{split}
 |T_*|&\le (8W+1)^h 2^h\le p^{r^{0.63+o(1)}},\\
                 B_{b_1}+\cdots+B_{b_k}+T_*&=G_*,\qquad k=4W
                                                               \tag{1}
 \end{split}
\]
for every sequence \(b_1,\ldots,b_k\). In particular
\(S_{b_1}+\cdots+S_{b_k}+T_N=\mathbb Z/M\) with
\(T_N=\varphi_N(T_*)\). Without the correction the sum of the actual
sections has logarithmic deficit at most \(\log_p |T_N|\).
The last group in the transfer can be chosen separately in each
block, giving a choice of correction sets for the same sections.

**Proof.** First we construct a polynomial \(U=\sum u_iP_i\)
with all \(W\le u_i\le 3W\), arbitrary prescribed constant modulo
\(Q\) and arbitrary prescribed derivative modulo \(p^D\).
Subtract the effect of \(W\sum_iP_i\) from both prescriptions.
Use the [mixed radix proof](ERDOS_404_TERMINAL_MASK_DIAMETER.md#a-short-terminal-interval)
to find \(V\) with the remaining constant. The magnitudes
\(|P_i(0)|\) have successive radices \(d_i=W-1-i\).
Digits \(0,\ldots,d_i-1\) at \(i<W-1\) give an interval of
\((W-1)!\) integers, since reversing the digits on negative weights
just translates the unsigned interval. Take the last digit zero.
Choose a binary \(Z\) on \(i<W-1\) so \(Z(0)\) supplies the derivative
still needed after \(V'(0)\). This low payment is available since the
block payments give every label through \(q\), and the last site
vanishes modulo \(p^D\). For \(i<W-1\) the identity
\[
                        XP_i=d_i P_i+P_{i+1}
\]
makes \(V+XZ\) a sum with coefficients between zero and \(2W\).
Restoring the subtracted polynomial gives \(U\).

For \((x,y)\in G_*\) take \(U(0)\equiv\sum_j b_j+qx\bmod Q\)
and \(U'(0)\equiv y\bmod p^D\). Follow the payment tree separately
for each column, processing the same block in all columns before
continuing. On unmarked blocks apply the lemma to the current
requests and counts \(u_i\). Elsewhere take any legal payments.
No equality between later requests in different columns is used.
The resulting binary polynomials \(V_j\) give an error
\[
                        E=U-\sum_j V_j,\qquad E(0)\equiv0\bmod q.
\]
Use as \(T_*\) the pairs \((E(0)/q,E'(0))\) for **all** polynomials
meeting the following three conditions.

* The constant vanishes modulo \(q\).
* On the \(h\) nonactive sites, coefficients belong to \([-4W,4W]\).
* On each active block portion the coefficients are zero outside
  the last group and equal the active complement of a canonical
  mask on that group.

These conditions contain every resulting error, proving the covering
assertion. The set need not be explored by enumerating the group labels.

To count, record the \(h\) coefficients and for each unmarked block
record just the startup bits of the last canonical mask. This uses
at most \(h\) further bits in total. Decode in physical order.
Suppose the current block starts at total valuation \(f\) relative
to \(A!\). Sites past the block vanish modulo \(p^{f+g}\). Since
\(f+g\le D\), the congruence \(E(0)=0\bmod q\) and the already
decoded prefix determine the error label of this block modulo
\(p^g\). Divide by the block multiplier at zero, whose valuation is
exactly \(f\), rejecting inconsistent records. Subtract the recorded
startup errors. What remains is the active complement label. Subtract
it from the sum of all active weights of the last group and add the
recorded canonical startup contribution. This gives the full label
of the canonical mask, so **all** its active bits are determined.
Check the recorded startup bits as well. The final congruence through
\(q\) can be checked after decoding. This proves the claimed count.
The argument uses no information about the individual requests,
or about which target pair was encoded. \(\square\)

For comparison the [iteration of individual expansions](ERDOS_404_BLOCK_EXPANSION.md#statement-at-one-boundary)
uses \(O(W\log r)\) sections to reach the same order of logarithmic
deficit in the scalar group. Here the number is \(O(W)\), and the
error has a specific set of allowed locations and a common decoder.

## How many copies are intrinsic to the joint problem?

**Proposition (A lower bound for simultaneous constant and derivative coverage).**
If (1) holds even for just one tuple of \(k\) labels with an arbitrary
correction set of size \(\exp(o(W))\), then
\[
                        k\ge (p^{1/(p-1)}-o(1))W.                \tag{2}
\]
This particular constant concerns \(G_*\). Scalar coverage alone
does not impose the derivative requirement.

**Proof.** Adjoin one more binary mask with arbitrary label. This
covers the full pair group of size \(Qp^D\) with coefficients from
zero through \(k+1\) and at most \(|T_*|\) corrections. Indeed scale
the first coordinate of each correction by \(q\), and choose the
extra mask to correct the target label after subtracting \(\sum b_j\).
The remaining pair is covered by (1).

Suppose along a subsequence \(k\le cW\) for some fixed
\(0<c<p^{1/(p-1)}\). For \(0<t<1\) and \(m=\lfloor tW\rfloor\)
count the preceding \(W-m\) coefficients naively. In the last \(m\)
sites the polynomial is \(P_{W-m}\) times a local polynomial.
Its local constant has magnitude at most \(3(k+1)(m-1)!\).
For a fixed local constant, the derivative of the multiplier
makes a fixed contribution. The other derivative term is a multiple
of \(P_{W-m}(0)\), of valuation \(D-J(m-1)\) with \(J(n)=v_p(n!)\).
Thus there are at most \(p^{J(m-1)}\) such derivatives modulo
\(p^D\). It follows that
\[
 Qp^D\le |T_*|(k+2)^{W-m}
              (1+6(k+1)(m-1)!)p^{J(m-1)}.
\]
Using Stirling's formula and \(J(n)=n/(p-1)+O_p(\log(n+2))\),
the logarithm of the ratio of the right side to the left side, per
site, is at most
\[
 (1-t)(1+\log c-\theta)+t\log t+o(1),\qquad \theta=\log p/(p-1).
\]
At \(t=c e^{-\theta}<1\) the upper bound tends to
\(1-t+\log t<0\), a contradiction. \(\square\)

## A single legal payment

Let \(S,T\) be nonempty sets in a finite abelian group \(G\) of
order \(M\), with \(kS+T=G\). A transport of a probability \(\eta\)
by \(S\) keeps the input law and chooses one element of \(S\)
conditionally on the input, adding it to that input. Write \(C_S(\eta)\)
for the minimum output collision, \(C(\eta)=\sum_x\eta(x)^2\),
and \(H_S(\eta)\) for the maximum output Shannon entropy.
These extrema exist by compactness. Use \(H\) for Shannon entropy
and \(D(\alpha\Vert\beta)=\sum_x\alpha(x)\log(\alpha(x)/\beta(x))\)
for relative entropy, with zero summands omitted and value infinite
for positive mass over zero.

**Lemma (Entropy expansion with a residual summand).**
For any nonempty \(X\subseteq G\) and any law \(\rho\),
\[
 \left(\frac{|X+S|}{|X|}\right)^k\ge\frac{M}{|X+T|},
 \qquad
 k(H_S(\rho)-H(\rho))\ge \log M-H_T(\rho).                       \tag{3}
\]

**Proof.** Choose nonempty \(X'\subseteq X\) minimizing
\(\lambda=|X'+S|/|X'|\). By
[Petridis, Proposition 2.1](https://arxiv.org/pdf/1101.3507v3),
\(|X'+S+C|\le\lambda|X'+C|\) for every finite \(C\).
Apply it successively with \(C=T+jS,\ 0\le j<k\), to obtain
\(M\le\lambda^k|X'+T|\). This gives the first inequality.

For rational \(\rho\) use the first inequality in \(G^n\) with
coordinatewise choices \(S^n,T^n\), along multiples of a common
denominator. Use as \(X\) the words of exact empirical law \(\rho\).
By the multinomial count, \(\log|X|=nH(\rho)+O_G(\log n)\).
Each word in \(X+S^n\) has an empirical law reachable by a transport
of \(\rho\) by \(S\), using the empirical joint frequencies of a
representing pair. There are at most \((n+1)^M\) empirical laws and
each such class has size at most \(\exp(nH_S(\rho))\), again by
the multinomial count. The same holds for \(T\). Take logarithms,
divide by \(n\), and let \(n\) tend to infinity. The two entropy
maxima are continuous in the input law by uniform continuity over
the compact space of allowed transition matrices. This gives (3)
also for arbitrary \(\rho\). \(\square\)

**Theorem (A collision bound from transporting squared masses).**
Write \(u\) for uniform measure on \(G\),
\(\xi(x)=\eta(x)^2/C(\eta)\) and \(\alpha=k/(k+1)\). Define
\[
 D_\alpha(\gamma\Vert u)
   =-\frac{1}{1-\alpha}\log\sum_z\gamma(z)^\alpha u(z)^{1-\alpha}.
\]
Then
\[
 \log\frac{C(\eta)}{C_S(\eta)}
 \ \ge\ \frac1k\min_{\gamma\text{ transported from }\xi\text{ by }T}
                        D_\alpha(\gamma\Vert u).                 \tag{4}
\]
In particular the bound is strictly positive whenever some \(X\)
has \(\xi(X)>|X+T|/M\).

**Proof.** Use a minimizing transport by \(S\) with output \(\mu\)
and write \(C_*=C(\mu)\). Every occupied input \(x\) sends only
to neighbours with
\(m_x=\min_{s\in S}\mu(x+s)\), by shifting a little mass from any
heavier neighbour to a lighter one. Thus \(m_x>0\) on the input
support and \(\sum_x\eta(x)m_x=C_*\). Change just the input weights to
\(\rho(x)=\eta(x)m_x/C_*\), retaining the same transition matrix.
The output is \(\lambda(z)=\mu(z)^2/C_*\), since all contributions
to \(z\) have \(m_x=\mu(z)\).

This output maximizes entropy at \(\rho\). On each occupied input,
the used neighbours have the smallest \(\log\lambda\) of all
neighbours. In particular every other feasible output \(\lambda'\)
is supported on positive entries of \(\lambda\), and
\[
 H(\lambda')\le-\sum_z\lambda'(z)\log\lambda(z)
              \le-\sum_z\lambda(z)\log\lambda(z).
\]
Evaluating on the used edges gives
\[
 H_S(\rho)-H(\rho)=\sum_x\rho(x)\log(\eta(x)/m_x)
               =\log(C(\eta)/C_*)-D(\rho\Vert\xi).
\]

Take a transition matrix by \(T\) maximizing entropy at \(\rho\)
and denote its outputs at \(\rho,\xi\) by \(\pi,\gamma\), respectively.
Applying (3) and the log-sum inequality to each output column gives
\[
 \log(C(\eta)/C_*)\ge D(\rho\Vert\xi)+k^{-1} D(\pi\Vert u)
                    \ge D(\pi\Vert\gamma)+k^{-1}D(\pi\Vert u).
\]
The right side equals \(D_\alpha(\gamma\Vert u)/k\) plus
\((1+1/k)\) times the relative entropy of \(\pi\) against the
normalized law proportional to \(\gamma^\alpha u^{1-\alpha}\).
Nonnegativity proves (4). Strict concavity shows the divergence
vanishes only at uniformity. Every feasible \(\gamma\) puts at
least \(\xi(X)\) in \(X+T\), proving the strict test by compactness.
\(\square\)

For a numerical form set \(a=\xi(X)>b=|X+T|/M\). Grouping the
divergence on \(X+T\) and its complement by Hölder gives the
explicit lower bound
\[
 -\frac{k+1}{k}\log\big(a^\alpha b^{1-\alpha}
                   +(1-a)^\alpha(1-b)^{1-\alpha}\big)            \tag{5}
\]
in (4). Indeed the sum inside decreases as \(a\) increases above
\(b\). Conversely, if no \(X\) violates the capacity condition,
a uniform transport by \(T\) exists. Connect a source to the input
vertices with capacities \(\xi(x)\), join allowed pairs with
capacity one and join the output vertices to a sink with capacity
\(1/M\). A cut keeping \(X\) on the source side either cuts an
allowed pair or costs at least \(1-\xi(X)+|X+T|/M\). A maximum flow exists
by compactness. Its residual network has no augmenting path,
so the vertices reachable from the source give a cut of capacity
equal to the flow, necessarily one. Thus this test describes exactly when the
right hand side of (4) vanishes.

## Consequences at a prescribed request

Take \(S=S_b,\ T=T_N,\ k=4W\) from (1).
The transport **by \(S_b\)** uses a single binary witness. The
auxiliary transport by \(T_N\) tests the input law and is never
used to pay a factorial digit. The size estimate alone in (3)
gives
\[
           |X+S_b|\ge |X|^{1-1/k}(M/|T_N|)^{1/k}.
\]
In (4), for any allowed \(\gamma\), subadditivity of the power
\(\alpha\) and Hölder on the at most \(|T_N|\) choices per input give
\[
 \sum_z\gamma(z)^\alpha\le |T_N|^{1-\alpha}
         \sum_x\xi(x)^\alpha
 \le (|T_N|/C(\eta))^{1-\alpha}.
\]
The last step interpolates \(\sum_x\eta(x)^{2\alpha}\) between
mass and collision, using \(2\alpha\ge1\). This recovers a gain
of at least \(\log(M C(\eta)/|T_N|)/k\) when positive.
Equation (5) can still give a gain when this expression is negative.

For earlier choices with low parts \(y\) of probabilities \(w_y\),
let \(\eta_y\) be their conditional high laws in the same units.
Assume every such choice is compatible with every terminal mask
at the required label \(b=(b_*-y)\bmod q\). Use any lower bound
\(L_y\ge0\) from (4) on each occupied row. The terminal choice
preserves the full earlier law and the final high output satisfies
\[
          \sqrt{C_{\rm out}}\le
               \sum_y w_y\sqrt{C(\eta_y)}\,e^{-L_y/2}.
\]
This is the triangle inequality after including the translation
from each lower carry. One may maximize the lower bound separately
on each row over the choices of last groups.

The remaining issue is quantitative. For instance, for a uniform
input on one representative per predecessor label, the support has
size \(M/p\). If its sum with \(T_N\) omits a fraction \(\delta\),
(3) forces a factor \((1-\delta)^{-1/(4W)}\) of growth from one
payment. Even this does not specify which new values occur. A uniform
auxiliary transport makes (4) inconclusive. The actual earlier
factorial laws have yet to be shown to violate the capacity condition
enough to exclude a prescribed hole, or to admit a different repair
when it holds. The [verified base through depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md)
still needs a finite bridge and a uniform binary induction.
