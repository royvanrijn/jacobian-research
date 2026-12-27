# Fixed sparse shifts for the last factorial digit

At one prescribed divisible boundary, test the final digit with just
\(p-1=256\) corrections, each fixed **before seeing the earlier
witness**. There is a law on legal terminal payments with the
following property. If its relative gain on the final digit is
\(o(W^{-2})\), then almost all the earlier choices under an explicit
weighting have partners for **all** these shifts at once. For a
uniform set with at most one point per predecessor label the weighting
is exactly uniform. The conclusion costs no factor exponential in the
depth or in the number of correction sites.

The partners are actual earlier witnesses at the same lower request.
The sparse terms completing their changes are still signed. A model
at the end shows why this distinction matters even with an earlier
witness above every predecessor label.

## One terminal payment and a prescribed list of shifts

Use the [sparse correction hypotheses and notation](ERDOS_404_SPARSE_CORRECTIONS.md#setting).
In particular take \(p=257\), \(R_0=19,\ R_{i+1}=R_i^3\),
\(R_i\le r<R_{i+1}\) and assume the all-label binary payments through
\(R_i-1\) at every divisible boundary in the
[polynomial caps](ERDOS_404_POLYNOMIAL_WINDOWS.md#paying-actual-labels-with-polynomial-caps).
Let \(r\) be sufficiently large, \(p^r\mid N>0\), \(0\le s\le r^{0.07}\)
integral. At the shorter aligned width \(W\sim r/\log_p r\) put
\[
 D=v_p((W-1)!),\qquad q=p^{D+s},\qquad M=p^{r-s},\qquad H=M/p.
\]
Use \(G=\mathbb Z/M\) and \(G_*=G\oplus\mathbb Z/p^D\).
In \((N-W)!\) units a binary terminal mask has polynomial
\[
 F(X)=\sum_{i=0}^{W-1}v_i\prod_{d=W-i}^{W-1}(X-d).
\]
At low label \(b=F(0)\bmod q\) in \([0,q)\), its joint value is
\(((F(0)-b)/q,F'(0))\in G_*\). Let \(B_b\) be the set of these pairs,
\(S_b\) its image in \(G\) by \(\varphi_N(x,y)=x+(N/q)y\).
This evaluates exactly since \(qM\mid N^2\). All statements below
include \(v_p(N)>r\).

Here is the input from
[the common correction on sparse positions, (2)](ERDOS_404_SPARSE_CORRECTIONS.md#moving-the-unreceived-complement).
There are fixed signs \(\epsilon_i\), \(1\le i\le K\),
\(K=(4+o(1))W\), and a common set \(T_*\subset G_*\) with
\[
 \sum_{i=1}^K\epsilon_i B_b+T_*=G_*,
 \qquad t=|T_*|\le p^{r^{0.63+o(1)}}.                           \tag{1}
\]
Indeed take all labels equal in that theorem. Each correction has
a representative integer vector on the common set \(I\)
of \(O(W/\log W)\) physical sites, with \(|v_i|\le H_i\) as in
[the sparse bounds (1)](ERDOS_404_SPARSE_CORRECTIONS.md#paying-a-block-label-on-sparse-sites)
and \(q\mid F(0)\). The coefficient bounds can exceed one.

We use a comparison by paths, in the spirit of
[Diaconis and Saloff-Coste, Theorem 1](https://www.jstor.org/stable/2244713).
Their comparison uses symmetric walks and a symmetric generating
set. Here the available steps are constrained by a common low payment.
We construct the law of that payment from the paths and give the
comparison directly, without a generation assumption.

For functions on \(G\) write \(\tau_d f(x)=f(x-d)\), with counting
measure for all norms. For a probability \(\nu\) put
\[
             L_\nu(f)=\|f\|_2^2-\|f*\nu\|_2^2.
\]

**Theorem (Fixed corrections and a law of one binary payment).**
Fix \(b\), a reference mask with value \(A\in B_b\), and any list
\(u_1,\ldots,u_m\in G_*\), \(m\ge1\). There are \(Z_j\in T_*\)
and a law on at most \(1+mK\) binary masks at \(b\) such that,
writing \(\nu\) for its actual high law and
\(d_j=\varphi_N(u_j-Z_j)\),
\[
 \boxed{\quad \frac1m\sum_{j=1}^m\|\tau_{d_j}f-f\|_2^2
                         \le 4K^2 L_\nu(f) .\quad}                \tag{2}
\]
The same choices work for every \(f\) and every \(N\).
In particular use \(m=p-1\), \(u_j=(jH,0)\), and let
\(z_j=\varphi_N(Z_j)\). Then \(d_j=jH-z_j\), with no second
correction at the origin.

**Proof.** Represent \((\sum_i\epsilon_i) A+u_j\) in (1). Thus
\[
                   u_j-Z_j=\sum_i\epsilon_i(A_{ji}-A)
                  \qquad(A_{ji}\in B_b).
\]
Choose the reference with probability \(1/2\), otherwise a uniform
entry of the \(m\)-by-\(K\) array, always with its original binary
bits. Let \(a_{ji},a\) be the evaluated high values. Telescope the
translations, using their isometry and Cauchy–Schwarz, to obtain
\[
       \|\tau_{d_j}f-f\|_2^2
       \le K\sum_i\|\tau_{a_{ji}-a}f-f\|_2^2 .
\]
A sign reversal leaves each norm unchanged. For independent
\(Y,Y'\sim\nu\), the variance identity gives
\(L_\nu(f)=\tfrac12\mathbb E\|\tau_Y f-\tau_{Y'}f\|_2^2\).
Keeping just draws from opposite halves of the mixture bounds this
below by \(1/(4mK)\) times the sum over all entries on the right
before multiplication by \(K\). This proves (2). All representations
were in \(G_*\), so the choices are independent of \(N\). \(\square\)

One may use any prescribed representations in the proof. In particular
one can vary the reference and the representations in a search. There
are at most \(t^{p-1}=p^{r^{0.63+o(1)}}\) possible correction lists
for the last-digit test. A choice of lists for all \(q\) requests
therefore gives some identical list on at least \(q/t^{p-1}\) requests
before evaluation. This count makes no assertion about which requests
earlier witnesses actually visit.

## Actual earlier witnesses

Fix the earlier low value and hence its required terminal label \(b\)
at the prescribed target. In terminal units after low payment write the
earlier values as \(y+qx\), \(y\) fixed, \(x\in G\). We require each
earlier witness under consideration to be compatible with every mask
used by the law. This holds, for example, on disjoint physical sites.
Let \(\eta\) be any law of \(x\) on these witnesses. The common carry
from \(y+b\) only translates the output. Write
\[
 \bar\eta(x)=\frac1p\sum_{j=0}^{p-1}\eta(x+jH),\qquad
 f=\eta-\bar\eta,\qquad V=\|f\|_2^2,\qquad \Delta=L_\nu(f).
\]
Averaging commutes with convolution. Thus \(\Delta\) is exactly the
decrease of variation within final-digit fibres. In Fourier terms
\(V=M^{-1}\sum_{p\nmid a}|\widehat\eta(a)|^2\) by character
orthogonality. When \(V=0\) every occupied predecessor fibre already
has all digits. Assume \(V>0\) below.

**Theorem (Simultaneous earlier partners from relative primitive gain).**
For the law (2) with the \(p-1\) last-digit requests put
\[
 g(x)=\max(f(x),0),\qquad \rho(x)=g(x)^2/\|g\|_2^2,\qquad
 B=4p(p-1)K^2\Delta/V .
\]
Sample an actual earlier witness with high law \(\rho\), using its
original conditional law at \(x\). Except with probability at most
\(B\), **every** \(j=1,\ldots,p-1\) admits an earlier witness at
the same low value with
\[
                    x_j=x+d_j,\qquad x_j+z_j=x+jH.               \tag{3}
\]
In fact one can insist on \(\rho(x_j)>0\).
There is also a joint law of \(p\) witnesses with all marginals
given by this reweighting, satisfying all of (3) at once with
probability at least \(1-\sqrt{(p-1)B}\).

**Proof.** On each fibre the positive and negative parts of \(f\)
have the same sum. When nonzero the positive part has at most
\(p-1\) entries, so the negative squared norm is at most \(p-1\)
times the positive squared norm. Hence \(\|g\|_2^2\ge V/p\).
Taking the positive part is 1-Lipschitz. Equation (2) implies
\[
       \sum_{j=1}^{p-1}
         \|\tau_{-d_j}\sqrt\rho-\sqrt\rho\|_2^2\le B.             \tag{4}
\]
At an \(x\) lacking any one of the proposed partners, the corresponding
summand at \(x\) costs \(\rho(x)\). Also \(g>0\) implies \(\eta>0\),
so a positive entry always lifts to an actual witness.

Put \(d_0=0\). The common mass of the \(p\) laws
\(\rho(x+d_j)\) is \(\sum_x\min_j\rho(x+d_j)\). Its deficit from
one is at most the sum, over \(j>0\), of the total variation distances
from \(\rho\). Each distance is bounded by the corresponding norm
in (4) by factoring a difference of squares and using Cauchy–Schwarz.
Their sum is at most \(\sqrt{(p-1)B}\). Couple the common mass on
the diagonal, and on the remainder take any coupling of the residual
laws. Undo the translations and draw conditional witnesses.
\(\square\)

This replaces the factor \(M\Delta\) in the
[earlier sparse matching test](ERDOS_404_SPARSE_CORRECTIONS.md#matching-the-actual-earlier-choices)
by a relative loss, and uses the same \(z_j\) for every \(x\).
The price is the changed law \(\rho\). For general \(\eta\) the
earlier test still has the advantage of preserving the original law.
Both bounds are within rows, before any mixture over the different
lower requests.

## A test on one predecessor per label

**Corollary (A common translation test on uniform predecessor witnesses).**
Suppose \(X\subset G\) is nonempty and reduction modulo \(H\) is
injective on \(X\). Use one compatible earlier witness for each
\(x\in X\) with equal probabilities. Here \(\rho=\eta\). With
the fixed menu in (2), put \(\epsilon=\Delta/V\). Then
\[
  \sum_{j=1}^{p-1}\frac{|\{x\in X:x+d_j\notin X\}|}{|X|}
                     \le 2(p-1)K^2\epsilon .                     \tag{5}
\]
The right side also bounds the failure probability in a joint
coupling with **all** marginals uniform on the original witnesses.
If \(|X|=H\), the union of \(X+z_j\), including \(z_0=0\), misses at
most \(2(p-1)K^2\epsilon |X|\) points of \(G\).

**Proof.** Write \(n=|X|\). We have \(V=(1-1/p)/n\) and
\(g=(1-1/p)1_X/n\). For any shift \(d\), let \(a\) be the number
of pairs \(x,x+d\) in \(X\), and \(a'\) the corresponding count
on the projection of \(X\) modulo \(H\). Injectivity gives
\(a'\ge a\). By orthogonal projection,
\[
       \langle f,\tau_d f\rangle=(a-a'/p)/n^2
                         \le (a/n)V .
\]
Apply (2) to get (5). For uniform laws the total variation distances
in the coupling proof equal the individual missing fractions in
(5). When \(n=H\), each group element has exactly one description
\(x+jH\), \(x\in X,\ 0\le j<p\). If \(x+d_j\in X\), it belongs
to \(X+z_j\), proving the last bound. \(\square\)

There is a version that uses only support. For the same list, set
\(e=|X+S_b|/|X|-1\). Each \(a_{ji}-a\) translates at most
\(e|X|\) points of \(X\) outside \(X\), by comparing \(X+a_{ji}\)
and \(X+a\) in their union. Translation and the triangle inequality
for symmetric difference give (5) with right side \((p-1)K e\).
This argument works for arbitrary nonempty \(X\). The conclusion on
uncovered points still requires a full transversal.

## A restriction on relations involving the corrections

We can also test several representations at once without asking that
one particular law detect them. Put
\[
  \epsilon_*=\max_{v,w\in S_b}\frac{L_{(\delta_v+\delta_w)/2}(f)}{V}.
\]
This is the best relative primitive gain from choosing two actual
masks equiprobably. For each \(j\bmod p\), let \(\mathcal Z_j\) be
the set of **all** evaluated corrections possible in (2) at
\(u=(jH,0)\), allowing any reference in \(B_b\). Adjoin zero to
\(\mathcal Z_0\) by using identical masks. The earlier witnesses
must be compatible with the full section for this test.

**Proposition (A short relation forces gain by two binary choices).**
Suppose \(z_i\in\mathcal Z_{j_i}\), \(c_i\in\mathbb Z\),
and for some integer \(l\) and \(h\ge0\),
\[
   \sum_i c_i z_i-lH\in h(S_b-S_b),\qquad
                   \sum_i c_i j_i\ne l\bmod p .
\]
Then
\[
             \epsilon_*\ \ge\
      \frac{\sin^2(\pi/p)}{(K\sum_i|c_i|+h)^2}.                   \tag{6}
\]
In particular, at best two-mask gain \(o(W^{-2})\) every relation of bounded
length of this kind must assign the correct digit, including for
different representations and different reference masks.

**Proof.** Each \(j_iH-z_i\) is in \(K(S_b-S_b)\).
The displayed hypothesis expresses a nonzero multiple of \(H\)
as a sum of \(L=K\sum_i|c_i|+h\) legal differences.
Every such step \(d=v-w\) has
\(\|\tau_d f-f\|_2^2=4 L_{(\delta_v+\delta_w)/2}(f)\).
Telescoping bounds the norm for the resulting translation by
\(2L\sqrt{\epsilon_*V}\). On each primitive character the
multiplier of translation by a nonzero multiple of \(H\) differs
from one by at least \(2\sin(\pi/p)\). The function \(f\) has
only primitive frequencies. Compare these bounds by Parseval.
\(\square\)

For example, if the same sparse value is possible at two different
digits then (6) applies with \(L=2K\). Even a relation modulo the
subgroup of final shifts is enough when its actual last digit is
wrong. This implication concerns a single two-mask law. The path
itself is not an allowed simultaneous use of its masks.

## Why the signed shifts still matter

**Proposition (Near invariance without the prescribed output).**
There are cyclic models of (1) with sparse correction *cardinality*,
a full earlier transversal, and relative primitive gain smaller
than any inverse power of \(W\) for **every** independent terminal
law, where the zero target is missing. Even distinctness of the
corrections modulo \(H\) and the bounded relation restriction in
(6) can hold together in this example.

**Proof.** Use the same \(M,H,K\) and take
\(a=\lfloor\sqrt r\rfloor,\ t_0=p^a,\ L=M/t_0\). In \(G\) use
\[
   X=\{1,\ldots,H\},\qquad S=\{0,\ldots,L\},\qquad
   T=\{i(L+1):0\le i<t_0\}\pmod M .
\]
The intervals in \(T+S\) cover \(G\), since they are consecutive
and have total length \(t_0(L+1)\ge M\). In the joint group take
\(B=S\times\mathbb Z/p^D\), \(T_*=T\times\{0\}\).
One positive column suffices, with all others set to zero.
Thus (1) holds, and when \(qM\mid N\) the evaluated sets are \(S,T\).
These choices model only the additive conclusions, with no claimed
factorial realization. Since \(L+1\) is a unit and \(t_0<H\),
the elements of \(T\) remain distinct modulo \(H\).

For uniform \(\eta\) on \(X\), any \(\nu\) on \(S\) has
\[
 L_\nu(f)\le\frac12\mathbb E\|\tau_Y\eta-\tau_{Y'}\eta\|_2^2
        \le L/H^2,\qquad
 \frac{L_\nu(f)}{V}\le\frac{p}{(1-1/p)t_0},
\]
by orthogonal projection and the overlap of two translated intervals.
This is smaller than every inverse polynomial in \(W\), so (6)
rules out any bounded wrong relation in the model. For the reference
zero take \(z_j=(jt_0/p)(L+1)\), giving \(d_j=-jt_0/p\),
realizable by one negative column for large \(r\). Almost all
earlier witnesses therefore have every partner in (3). Yet
\(X+S=[1,H+L]\) misses zero. \(\square\)

The example leaves open whether the actual factorial corrections
with the coefficient bounds on \(I\) allow this behaviour. At a
prescribed boundary one can now test a fixed list on the actual
earlier witnesses, or seek a short relation as in (6). A missing
target by itself does **not** imply small relative gain. Even a
polynomial lower bound for that gain would still require an argument
to convert it into coverage at the target. Neither the growing-depth
binary lift nor the bridge from the
[verified depth eighteen](ERDOS_404_DEPTH18_UNIFORM.md) is established.
