# Quantized cyclic residual heads and radial trace coupling

Let \(f=1_A\) be any balanced ordinary planar three-cell assignment.
Put \(P=(I+G+G^2)/3\) for the joint physical rotation and label
cycle, and \(H=f-Pf\). Write \(W_n=\|\Pi_n H\|_2^2\) with all
three label components included, \(M=\|H\|_2^2\), and
\(B=S_r(H)=\sum_{n\ge1}r^nW_n\).
The residual has zero mean, zero label sum and
\(PH=0\). Its components take values in \(\frac13\mathbb Z\).
The following restrictions retain the actual low-degree
Hermite head and also admit the radial endpoint trace needed
in (UA2). No stationarity is needed to derive them.
[Shared positive angular measure](THREE_CELL_UPPER_ANCHOR_DILATION.md#identical-angular-loss-at-two-rates)

## RL1. Exact periodic lower bound on higher degrees

Write the actual degree-one and degree-two head of label \(i\) as
\[
           p_i(x)=\mu_i\cdot x+x^{\mathsf T}B_i x-\operatorname{tr}B_i ,
\]
where \(B_i\) is real symmetric. For any positive integer \(N\),
put \(k=6\pi\) and define
\[
 \Phi_i(t)=\frac{e^{-it\operatorname{tr}B_i}
      \exp[-(t^2/2)\mu_i^{\mathsf T}(I-2itB_i)^{-1}\mu_i]}
       {\sqrt{\det(I-2itB_i)}} .
\]
Use the product of the square roots of \(1-2it\lambda\) for the
two real eigenvalues \(\lambda\), each continued from \(t=0\).
Completing the Gaussian square in an orthogonal eigenbasis of
\(B_i\) gives \(\Phi_i(t)=\mathbb E e^{itp_i}\).
The real part of its last exponent is nonpositive.

Since \(H_i\in\frac13\mathbb Z\),
\[
 \sum_{n\ge3}W_n
 \ge\sum_i\mathbb E\operatorname{dist}(p_i,\tfrac13\mathbb Z)^2
 \ge \frac1{36}+\frac1{9\pi^2}
       \sum_i\left[\sum_{m=1}^N
            \frac{(-1)^m\operatorname{Re}\Phi_i(mk)}{m^2}
              -T_i(N)\right].                               \tag{RL1}
\]
Indeed the periodic squared distance on a period of length
\(1/3\) is the periodic extension of \(x^2\) on
\([-1/6,1/6]\). Its absolutely convergent Fourier series has
constant \(1/108\) and cosine coefficients
\((-1)^m/(9\pi^2m^2)\), by two integrations by parts.
Any upper bound on the absolute Fourier tail can be used
as \(T_i(N)\). In particular one may take
\[
  T_i(N)=
   \min\left(\frac1N,
    (2k^2W_{2,i})^{-1/4}\frac{2}{3N^{3/2}}\right),
   \qquad W_{2,i}=2\operatorname{tr}(B_i^2),
\]
in the sense that the displayed right side is a valid tail
upper bound. Use \(1/N\) when \(W_{2,i}=0\).
The estimate follows from
\(\det(I+4m^2k^2B_i^2)\ge1+2m^2k^2 W_{2,i}\),
the characteristic modulus, and the integral tests for the
two positive series. The head can be retained label by
label, including its linear term.

There is also a one-frequency inequality valid for arbitrary heads.
For \(\theta=\arccos(\cos(k p_i))\in[0,\pi]\), the lattice distance
is \(\theta/k\). The function \(u\mapsto(\arccos u)^2\) is convex
on \([-1,1]\), because in angular coordinates
\(\sin\theta-\theta\cos\theta\ge0\). Jensen gives
\[
 \sum_{n\ge3}W_n
 \ \ge\ k^{-2}\sum_i(\arccos(\operatorname{Re}\Phi_i(k)))^2 .
                                                               \tag{RL2}
\]
Using \(|\Phi_i(k)|\) only remains valid and drops the phase.

## A directed quadratic cut

If \(W_2\in[7/100,2/25]\), then the squared lattice distance of
the quadratic head alone is greater than \(17/1000\). In
particular when \(W_1\le1/1000\),
\[
                        \sum_{n\ge3}W_n > 97/10000.          \tag{RL3}
\]
For the proof use the complex encoding of the centered label
plane, whose squared vector norm is \(2/3\) times squared complex
modulus. After fixing the convention for \(G\), the noncyclic
quadratic head has complex expression
\[
     A\left(\frac{|x|^2}2-1\right)
         +B_2\frac{(x_1+i x_2)^2}{\sqrt8},
     \qquad |A|^2+|B_2|^2=\tfrac32 W_2 .
\]
Changing the convention replaces the square by its conjugate,
which gives the same marginal eigenvalues. The physical
rotation characters in degree two are zero, \(2\) and \(-2\);
exactly one nonzero angular character lies in the cyclic
projection, leaving the stated two complex coefficients.
The two displayed basis functions have unit norm and are
orthogonal. In component \(i\) the quadratic eigenvalues are
\[
     \frac{\operatorname{Re}(\bar\omega^i A)
                       \ \pm |B_2|/\sqrt2}{3}.
\]
Thus only the arguments of \(A\) and the two magnitudes are
needed to test the sum of scalar distances. Cyclic relabeling
and conjugation allow \(\arg A\in[0,\pi/3]\). Write
\((|A|,|B_2|)=\sqrt{3W_2/2}(\cos\eta,\sin\eta)\),
\(0\le\eta\le\pi/2\).

The attached checker encloses the eight-term version of (RL1)
on the entire three-dimensional parameter box
\((W_2,\eta,\arg A)\). It computes each real characteristic
value by the explicit product modulus and its continuous
arctangent phase. It uses both tail bounds just stated.
The 100-bit Arb replay finishes with 9,598 accepted boxes and
the smallest lower enclosure is
\(0.0170002414783488752\ldots\).
Finally, the scalar distance to a lattice is 1-Lipschitz.
Apply the triangle inequality in the simultaneous label
Gaussian \(L^2\) space to add back the degree-one head.
The squared lower bound is
\((\sqrt{.017}-\sqrt{.001})^2>.0097\).

For the pure-degree-two obstruction in (UA2), \(W_2=.06/r^2\)
lies in the certified range on \([.90,.91]\). The zero higher
tail is therefore impossible. More quantitatively, its
endpoint law \(M=B/r^2\) cannot hold with that quadratic
weight and zero degree one. Indeed
\[
         M-\frac B{r^2}
        \ \ge\ (1-r)\left(\sum_{n\ge3}W_n-\frac{W_1}r\right).
                                                               \tag{RL4}
\]
This follows from \(B\le rW_1+r^2 W_2+r^3\sum_{n\ge3}W_n\).
The right side exceeds \(.00153\) on the indicated band
if the degree-one weight is zero and \(W_2\) is in range.
With \(W_1\le.001\) it still exceeds \(.00077\).
This use of the endpoint reserve complements a radial
trace cap; it does not require the radial trace of the
obstruction itself to be realizable.

## RL3. Coupling the exact orbit support to the radial trace

Let \(M(t)=\mathbb E_\theta|H(\sqrt{2t},\theta)|^2\)
for \(t>0\). In the upper-anchor comparison the endpoint
trace is this same function against \(e^{-t}dt\).
Take any vector-valued Hermite probe \(q\) in the noncyclic
subspace \(Pq=0\), and at a point \(x\) on a radial circle
set \(q_j(x)=(G^j q)(x)\) for \(j=0,1,2\).
They have vector sum zero at each \(x\).
The orbit tuple of the ordinary assignment is
\((e_{i_0},e_{i_1},e_{i_2})\) where \(e_{i_j}=(G^jf)(x)\).
Its residual tuple consists of
\(e_{i_j}-\bar e\) with \(\bar e=\frac13\sum_j e_{i_j}\).
The conditional squared residual norm on this orbit is
\(1-|\bar e|^2\), which is \(0,4/9,2/3\) for the all-equal,
two-equal, and all-distinct tuples respectively.

For an all-equal tuple the average score against \(q_j\)
is zero. Among the two-equal tuples its maximum is
\(L_2(x)=\frac13\max_j \operatorname{osc}_i q_{j,i}(x)\):
choose the singleton position and its label, and use
the vector sum zero to subtract the common label at
that position. Among the all-distinct tuples the maximum is
\(L_3(x)=\frac13\max_{\sigma\in S_3}\sum_j q_{j,\sigma(j)}(x)\).
In every tuple the mean \(\bar e\) contributes zero
against \(q_j\). Therefore for every radial real
multiplier \(\lambda(t)\) with finite integrals,
\[
 \langle H,q\rangle \le
 \int_0^\infty\!\left[\lambda(t)M(t)
  +\mathbb E_\theta\max
        \{0,L_2(\sqrt{2t},\theta)-4\lambda(t)/9,
                   L_3(\sqrt{2t},\theta)-2\lambda(t)/3\}\right]
                  e^{-t}\,dt .                              \tag{RL5}
\]
The three pointwise support values use a single orbit
tuple. The inequality follows by subtracting
\(\lambda(t)(1-|\bar e|^2)\) inside the orbit average, and
then integrating. The Gaussian rotation and label cycle
preserve the joint inner product, so the averaged left
side is exactly \(\langle H,q\rangle\).

In particular for \(q=p=\Pi_1H+\Pi_2H\) the left side is
\(W_1+W_2\). The same prescribed \(M(t)\) enters the
angular trace constraint and the support inequality;
it need not be replaced by an independent upper bound
on total mass. One can optimize \(\lambda(t)\) separately
at each radius in this single linear support direction,
or retain several Hermite head probes on the same trace.
This yields a concrete coupling between the endpoint
radial geometry, label assignments and the DC6 spectral
head. No unconditional upper bound on the DC6 energy
or new correlation interval follows from these cuts.

## Directed replay

    .venv/bin/python -B research/plurality-stability/check_three_cell_cyclic_residual_lattice.py
