# Repeated monomial factors in support-size windows

Write \(\Lambda(X^\alpha)=\prod_\nu \alpha_\nu!\). Consider
\[
                  F=\sum_g Y^{a_g}\sum_{i\in g} c_i X_i ,
\]
where the nonnegative integer **core** columns \(a_g\) are
distinct and the groups \(g\) partition the labels. All \(X_i\)
are separate variables, independent of \(Y\). Thus the same
core can occur in any number \(r_g=|g|\) of terms. Put
\[
 d_g=\sum_\nu a_{\nu g},\qquad S_g=\{\nu:a_{\nu g}>0\},
 \quad t_g=|S_g|,\qquad
 J_g=[t_g/2,\ t_g/2+r_g-1].
\]

**Theorem 1.** Suppose that for each degree, the intervals
\(J_g\) of the groups of that degree are pairwise disjoint.
At every sufficiently large start \(n\), one of the ordinary
factorial moments at orders \(n,\ldots,n+r-1\) is nonzero,
where \(r\) is the actual number of nonzero coefficients.
This holds for every nonzero specialization in characteristic
zero, with the same threshold for all coefficients. In
particular, **any number of groups with distinct total degrees
and arbitrary multiplicities** is allowed.

**Theorem 2.** For at most three terms of a common total degree
the same conclusion holds with **no** interval condition. Thus
the three core columns may be distinct, two may coincide, or all
three may coincide.

Both thresholds are uniform with bounds on the total number of
labels, on (2) of the [mixed coefficient theorem](SFC_MIXED_COEFFICIENT_DECAY.md)
for distinct cores, and with a positive lower bound \(s_0\) on
\[
   S_{gf}=\sum_{\nu:\max(a_{\nu g},a_{\nu f})>0}
       \frac{(a_{\nu g}-a_{\nu f})^2}{\max(a_{\nu g},a_{\nu f})}
               \qquad(g\ne f).
\]
In particular every fixed list satisfying the indicated hypotheses
qualifies. The bounds in (2) control differences of degrees and
positive-entry counts, ratios of the products of square roots of
positive entries, and the sum of the reciprocal entries left after
pairwise multiset cancellation. No numerical threshold is asserted.

[Rocks, Theorem 3.12 and Corollary 3.13](https://people.math.sc.edu/rocks/BradyRocksSFC2015.pdf)
adjoin a linear form in new variables to a polynomial satisfying
Strong Factorial, by a recurrence for the normalized moments.
Here the linear forms carry different monomials which may have
arbitrary overlaps. In the mixed coefficient argument the decay
between two labels of the same group disappears. We sum these
terms exactly by a divided difference. Its order explains the
extra \(r_g-1\) in the upper end of \(J_g\).

## The limiting test

We first give a necessary condition valid **without** either
theorem's separation or size hypothesis. Suppose a sequence of
failures has \(n\to\infty\) with the uniform bounds above.
Pass to subsequences throughout, retaining only active labels and
fixing their number \(r\), their groups and the differences in
degree and positive-entry count. Use \(r_g\) for the active sizes.
Deleting labels shrinks the intervals, so preserves disjointness.
It suffices to work over \(\mathbb C\), by embedding each finitely
generated coefficient field. One term is immediate.

Use the notation of (7) and (15) of the mixed comparison. More
explicitly put
\[
 D_g=d_g-\min_f d_f,\quad \lambda_g=(t_g-\min_f t_f)/2,\quad
 L_g=\prod_{\nu\in S_g}a_{\nu g}^{a_{\nu g}},\quad
 q_i=c_i L_g(n/e)^{D_g},\quad v_i=e^{D_g}q_i\qquad(i\in g).
\]
Rescale \(c\) so \(\max_i |q_i|=1\). With a group \(b\)
minimizing \(t_b\), write \(U_g=\prod_{\nu\in S_g}\sqrt{a_{\nu g}}\),
\(K_g=(2\pi)^{\lambda_g}U_g/U_b\). For \(f\ne g\) put
\[
 \beta_{gf}=\exp\left(-\sum_\nu
   (a_{\nu f}\log(a_{\nu f}/a_{\nu g})-a_{\nu f}+a_{\nu g})\right)
                    \le e^{-s_0/2}.
\]
As in (14) there take zero for noncontainment \(S_f\not\subseteq S_g\)
and use \(0\log 0=0\) at zero numerator. Use stars for limits of
\(q_i,\beta_{gf},K_g\), taking subsequences. All \(K_g^*>0\).

Keep the labels with \(|q_i|\ge\gamma\) for a fixed \(\gamma<1\)
sufficiently close to one as in (15) there, and fix that set on a
subsequence. In particular take \(\gamma>0.9\), so kept nodes
\(v_i\) of different degrees lie in disjoint compact annuli.
Over kept nodes define
\[
 d_{ij}=|v_i-v_j|+1/n,\qquad
 W_i=|q_i|^n n^{\lambda_g}\prod_{j\notin g}d_{ij}\qquad(i\in g).
                                                               \tag{1}
\]
Choose a maximizing \(p\), fixed on a subsequence. We have
\(W_p\ge n^{1-r}\) and \(|q_p|\ge1-O((\log n)/n)\), since there
is a label at unit modulus and all powers and distances in (1)
outside \(|q_i|^n\) have at most polynomial growth.

Let \(I\) be the kept labels with bounded \(n(v_i/v_p-1)\).
Take limits \(w_i=\lim n(v_i/v_p-1)\) there and take all
outside scaled distances from \(p\) to infinity in modulus.
For every pair we may similarly fix whether the scaled
distance is bounded or tends to infinity. All of \(I\) has
one degree, so \(w_i=\lim n(q_i/q_p-1)\) there. For each
group meeting \(I\) put \(I_g=g\cap I,\ b_g=|I_g|\), and
\[
 E_g=n^{\lambda_g+b_g-1}
       \prod_{j\in g\setminus I}(1-q_j/q_p)^{-1},\qquad
 H=\max_{g:I_g\ne\varnothing}|E_g|,\qquad
 e_g=\lim E_g/H .                                                \tag{2}
\]
The product includes discarded labels in the group. In particular
at least one \(e_g\) is nonzero. Put
\[
 F_g(z)=K_g^* z^{\lambda_g}
  \prod_{f\ne g}\prod_{j\in f}
      (1-\beta_{gf}^*(q_j^*/q_p^*) z^{D_f-D_g})^{-1}.            \tag{3}
\]
This is holomorphic near \(z=1\) and nonzero there.
We claim that the function
\[
 \mathcal T(z)=\sum_{g:I_g\ne\varnothing}
         e_g F_g(z)\,[w_i:i\in I_g]\,e^{z w}                    \tag{4}
\]
has a zero of order at least \(|I|\) at \(1\), allowing the
identically zero function. The brackets mean the divided
difference in \(w\) with repetitions. This criterion will
also handle competing groups when the intervals meet.

## Contour representation of the grouped contributions

Divide the order-\(m\) moment by
\(m!\,H_b(m)L_b^{-m}(m/e)^{-D_b m}\), where
\(H_b(m)=\prod_\nu (ma_{\nu b})!\). Use \(m=n+\ell\),
\(0\le\ell<r\). The private factorials cancel the multinomial
factor after division by \(m!\). In any composition take \(g\)
with maximal **group** count, and put \(h=\sum_{j\notin g} k_j\).
For \(h>L\log n\) the total error is \(O(n^{-2r})\) for a
sufficiently large fixed \(L\). Indeed (13) of the mixed
comparison applied to group counts gives a loss
\(\exp(-s_0 h/(4r^2))\). The pure weights grow at most
polynomially by normalization and there are at most \((m+1)^r\)
terms. If there is a single group then \(h=0\) always.

For the other terms, \(g\) is unique and the core factorial
is independent of the allocation of \(m-h\) inside \(g\).
The resulting sum of monomials in the \(q_i,\ i\in g\), is
\[
 h_{m-h}(q_i:i\in g)
     =\frac1{2\pi i}\int
          \frac{x^{m-h+r_g-1}}{\prod_{j\in g}(x-q_j)}\,dx,
\]
on a positive circle enclosing all nodes, by expansion at
infinity. This is the contour divided difference, valid also
at repeated nodes as in [de Boor, (51)](https://arxiv.org/pdf/math/0502036#page=19).
Consequently the contribution of the group is
\[
 \frac{\sigma_{D_g}(\ell)}{2\pi i}\int
     \frac{x^{n+r_g-1}(e^{D_g}x)^\ell A_g(x,n+\ell)}
                          {\prod_{j\in g}(x-q_j)}\,dx,\qquad
 \sigma_D(\ell)=\exp\{D((n+\ell)\log(1+\ell/n)-\ell)\}.           \tag{5}
\]
For clarity, \(A_g(x,t)\) is the pure amplitude \(A_g^0(t)\)
of the mixed proof multiplied by the sum of
\[
 R(t)\prod_{f\ne g}\prod_{j\in f}
  \left((q_j/x)(t/n)^{D_f-D_g}\right)^{k_j}
  \exp\left(\sum_{f\ne g}\sum_{j\in f}\frac{k_j}t
                       (\log A_f^0(t)-\log A_g^0(t))\right)
\]
over \(h\le L\log n\). Here \(R(t)\) uses group counts and
\(t-h\) at \(g\), and
\(A_g^0(t)=H_g(t)L_g^{-t}(t/e)^{-D_g t}/
(H_b(t)L_b^{-t}(t/e)^{-D_b t})\) by Gamma continuation.
This is exactly (9) there with the multinomial removed
and central base \(x\). Multiplying by \(x^{m+r_g-1}\)
removes all negative powers.

For \(x\) near the kept nodes of \(g\), \(n^{-\lambda_g}A_g(x,nz)\)
is uniformly bounded and holomorphic on a fixed disk about
\(z=1\). For \(x\to q_p^*\) and \(I_g\ne\varnothing\) it
converges there to (3) on a smaller closed disk. These are
the estimates and geometric summation of (13)–(15) there.
Indeed we may take the keep threshold slightly larger than
the lower modulus used in those estimates. A total \(h\)
gives at most \((h+1)^r\) count lists, and the limiting term
uses \(\beta_{gf}^*\) for every occurrence of a label of \(f\).
Cauchy estimates and integration of the derivatives give
\[
   n^{a-\lambda_g}\Delta_t^a A_g(x,n)=O(1)
           \ \longrightarrow\ F_g^{(a)}(1)                      \tag{6}
\]
for fixed \(a\), with convergence under the just stated condition
on \(x\). Discarded nodes alone contribute exponentially little.
To see this, surround the discarded nodes by the union of disks
of radius \(1/n\), with radii slightly increased if needed.
Choose \(\gamma\) at the outset distinct from all limiting
moduli, which is possible on taking the subsequence first.
Then the two sets stay a fixed distance apart. On these contours
the denominator costs at most a polynomial and
\(|x|^{m-h}\le(\gamma+2/n)^{m-h}\). The other factors after
removing \(x^{-h}\) grow at most polynomially since \(h=O(\log n)\),
by the amplitude bounds and \(R(m)\le1\).

## Applying the window equations

For each \(0\le k<|I|\) use the degree-group interpolation
in the mixed proof preceding (11). Prescribe the outside kept
nodes \(v_j,\ j\notin I\), and \(k\) copies of \(v_p\), in
their respective degree groups. The resulting bounded linear
combination of window entries has coefficients \(p_\ell\)
with degree at most \(r-1\). In
\(P_D(u)=\sum p_\ell\sigma_D(\ell)u^\ell\) the prescribed
factors of degree group \(D\) divide exactly. The quotient
converges coefficientwise to the product of the other groups'
limiting factors. In particular it stays away from zero at
nodes of its own group. Write \(D_p\) for the value at the
group of \(p\), and put
\[
  C_k=(P_{D_p}(u)/(u-v_p)^k)|_{u=v_p},\qquad
  Z_k=q_p^n H C_k(v_p/n)^k .
\]
Then \(|C_k|\asymp\prod_{j\notin I}d_{pj}\) over kept labels.
Also for each \(i\in I_g\) the product of padded distances
to **all** other kept labels is comparable to
\(n^{1-|I|}\prod_{j\notin I}d_{pj}\).
Removing the factors for labels in its own group multiplies
this by a quantity comparable to \(n^{-\lambda_g}|E_g|\),
using the separation of discarded labels. Since
\(|q_i/q_p|^n\asymp1\), maximality in (1) gives
\[
                   |Z_k|\asymp W_p n^{|I|-1-k}.
\]
Thus the discarded errors vanish after normalization.

In (5) the combination replaces
\(\sigma_{D_g}(\ell)(e^{D_g}x)^\ell A_g(x,n+\ell)\) by
\[
        \sum_{a=0}^{r-1}\frac{u^a P_{D_g}^{(a)}(u)}{a!}
                         \Delta_t^a A_g(x,n),\qquad u=e^{D_g}x,
                                                                    \tag{7}
\]
by the Newton formula. For a group \(g\) with kept nodes
outside \(I\), surround each set of its nodes at bounded
scaled distances from one another by a circle of radius \(C/n\)
centered at a representative \(q_i\). Take \(C\) fixed large
enough to put all nodes of the set within half the radius.
All other nodes of \(g\) are at distances much larger than
\(1/n\). On this contour \(|x|^n=O(|q_i|^n)\).
The contour length divided by the product of denominator
moduli in (5) is bounded by a constant times
\(\prod_{j\in g,\ j\ne i,\ {\rm kept}} d_{ij}^{-1}\).
In (7) each derivative on a prescribed factor replaces it
by a cost \(1/n\) from (6). The undifferentiated factors
are bounded by their padded distances times a constant,
and derivatives of the quotient polynomial are bounded.
In particular the prescribed node \(v_i\) itself costs \(1/n\)
even without differentiation. Thus the contour's contribution
is bounded by a constant times
\[
                  W_i n^{-1}d_{ip}^k/\prod_{j\in I}d_{ij}.
\]
This follows by inserting the missing same-group distances
in (1) and cancelling them against the contour denominator.
Cross-degree distances stay bounded above and below. Since
\(d_{ij}\sim d_{ip}\) for \(j\in I\), the normalized bound
is \(O((n d_{ip})^{k-|I|})=o(1)\).

For \(I_g\ne\varnothing\), use \(x=q_p(1+w/n)\) on a fixed
large circle in \(w\) enclosing its limiting nodes. On compact
sets \(P_{D_p}(v_p(1+w/n))/(C_k(v_p/n)^k)\to w^k\) with
derivatives, since the outside roots have scaled distances
tending to infinity. Thus (7) divided by
\(n^{\lambda_g}C_k(v_p/n)^k\) tends uniformly to
\(\sum_{a=0}^k\binom ka w^{k-a}F_g^{(a)}(1)\).
The other factors satisfy
\[
 \frac{x^{n+r_g-1}n^{\lambda_g}\,dx}
      {q_p^n E_g\prod_{j\in g}(x-q_j)}
               \longrightarrow
           \frac{e^w\,dw}{\prod_{j\in I_g}(w-w_j)} .
\]
Indeed each same-group factor outside \(I\) has ratio
\(1+o(1)\) to its value at \(q_p\). Summing the normalized
contours gives \(\mathcal T^{(k)}(1)=0\), proving (4).

## Proof of Theorem 1

If only one group \(g\) has \(e_g\ne0\), then (4) is impossible.
The nonzero factor \(e_g F_g\) can be divided out. The first
\(b_g\) derivatives of the divided difference cannot all vanish:
for a polynomial \(P\) of degree \(b_g-1\) formed by removing
one factor from \(\prod_{i\in I_g}(w-w_i)\), the divided
difference of \(e^w P(w)\) is the exponential at the removed
node, by the contour formula. This uses exactly a linear
combination of those derivatives.

By (2), after subtracting the common \(t_b/2\) in the exponents,
\[
           n^{\lambda_g}\ll |E_g|\ll n^{\lambda_g+r_g-1}.
\]
The lower bound uses bounded bases and the upper bound uses
the outside distance condition. Under disjointness the group
meeting \(I\) with highest interval therefore has the unique
nonzero limit coefficient. This proves Theorem 1.

## Proof of Theorem 2

If all cores are distinct use the one-private-variable theorem
of the mixed comparison. If all coincide use Theorem 1.
The only remaining case is a group \(A\) of two labels and
a singleton \(B\). The cluster must meet both, with both
\(e_A,e_B\ne0\). All degrees agree, so
\(F_g(z)=F_g(1)z^{\lambda_g}\).

If just one label of \(A\) occurs in \(I\), the two summands
in (4) are constant multiples of \(z^{\lambda_g}e^{z w_g}\).
Vanishing of the value and first derivative forces
\(w_A+\lambda_A=w_B+\lambda_B\). Thus \(w_A-w_B\) is real.
We show the ratio \(e_A F_A(1)/(e_B F_B(1))\) cannot be negative
real. For the other label \(j\) of \(A\), put \(u=q_j/q_p\).
If \(u\) has limit different from one, all factors involving
labels in \(I\) in (3) are positive. The remaining ratio up to
positive multiples is
\((1-\beta_{BA}^* u^*)/(1-u^*)\), with positive real part
since \(|u^*|\le1,\ u^*\ne1\) and \(0\le\beta_{BA}^*<1\).
If \(u\to1\), comparability in (2) requires
\(|1-u|\asymp n^{\lambda_A-\lambda_B}\) with
\(1/n=o(|1-u|)\). The half-integer spacing forces
\(\lambda_B-\lambda_A=1/2\). Since
\(|u|\le1+O((\log n)/n)\), the limiting direction of
\(1-u\) has nonnegative real part, as does its reciprocal
direction. All factors of (3) at one are now positive. In both
cases cancellation is impossible.

Finally let both labels of \(A\) lie in \(I\). By (2) we must
have \(\lambda_B=\lambda_A+1\). The coefficients \(e_g\)
and \(F_g(1)\) are positive. Write the two displacements of
\(A\) as \(a+x,a-x\), and that of \(B\) as \(a+v\).
Dividing (4) by nonzero factors, we would have a zero of
order at least three at \(z=1\) of
\[
                        \frac{\sinh(xz)}{xz}+C e^{vz},
                            \qquad C>0 .
\]
At \(x=0\) the first derivative forces \(v=0\), which is
impossible by the value. Otherwise the value and two
derivatives imply by logarithmic differentiation
\[
 \sinh x=\epsilon x,\qquad v=\epsilon\cosh x-1,\qquad
                       C=-\epsilon e^{-v},\quad\epsilon=\pm1 .
\]
Indeed the second logarithmic derivative is
\(1-x^2/\sinh^2 x\) at one. Real or purely imaginary \(x\ne0\)
cannot satisfy the first equation. By negation and conjugation
take \(x=u+iy\) with \(u,y>0\). Then
\[
 \cos y=\epsilon u/\sinh u,\qquad
 \sin y=\epsilon y/\cosh u,\qquad \Im v=y\tanh u .
\]
Write \(y=k\pi+\theta\) with \(0<\theta<\pi/2\) and
\((-1)^k=\epsilon\). Since
\(y(1-\tanh u)=e^{-u}\sin\theta<\theta\), we have
\(k\pi<\Im v<k\pi+\pi/2\). In particular
\(-\epsilon e^{-v}\) has strictly negative real part.
This contradiction proves Theorem 2.

## Scope and checks

The [supplementary checker](verify_sfc_repeated_cores.py)
compares grouped moments with direct multinomial expansions
and tests the contour and window identities by rational algebra,
including coincident nodes. It is independent of the limiting
argument.

~~~sh
python3 research/factorial/image-rigidity/verify_sfc_repeated_cores.py
~~~

These are late-window results. The separate variables \(X_i\)
are used to cancel the multinomial weights. The test (4) alone
does not exclude cancellation for arbitrary overlapping
intervals.
