# Conditional score transport on the cyclic orbit

Let \(f=1_A\) be an ordinary balanced planar three-partition at \(0<r<1\). Use \(G\) for simultaneous physical rotation by \(2\pi/3\) and the corresponding label cycle \(L\), \(F=(I+G+G^2)f/3\), and \(H=f-F\). Let \(P_{\rm sc}\) average just the physical rotations, set \(q=P_{\rm sc}H\), and let \(w=T_rF\). The vector \(q\) is the physical orbit average of \(f\) minus \(p_*=(1,1,1)/3\). For a stationary winner with centered prices \(\beta\), the field of (PG10) is \(b=P_{\rm sc}[H\cdot(T_rH-\beta)]\).

At each orbit representative write \(f^{(s)}=G^sf\), \(U^{(s)}=T_rf^{(s)}\), and \(\beta^{(s)}=L^s\beta\) for \(s=0,1,2\). The nonnegative masses
\[
Y_{ij}=\frac13\sum_{s:f^{(s)}=e_i} U^{(s)}_j
\]
have row sums \(F_i\), column sums \(w_j\), and
\[
K:=\operatorname{tr}Y=F\cdot w+b+\beta\cdot q .
\tag{OP1}
\]
The row and column sums follow from \(\sum_j U^{(s)}_j=1\) and commutation of \(T_r\) with \(G\). For the trace, expand each \(f^{(s)}\cdot U^{(s)}\) with \(f^{(s)}=F+G^sH\). The linear terms cancel on averaging, and the remaining average is \(P_{\rm sc}[H\cdot T_rH]=b+\beta\cdot q\), because label rotations preserve the dot product. The unpriced identity holds for any assignment by setting \(\beta=0\) in \(b\). At a stationary winner another necessary condition is
\[
Y_{ii}-Y_{ij}\ge \Omega_{ij},\qquad
\Omega_{ij}=\frac13\sum_{s:f^{(s)}=e_i}(\beta^{(s)}_i-\beta^{(s)}_j).
\tag{OP2}
\]
Each summand follows from the actual adjusted winner inequality.

## Retained calibration regret

Fix a labeled centered simplex \(T\) in the same cyclic orientation. Set \(\tau_i(x)=2c_i\cdot x/|x|\), with \(c_i\) its sector bisector. At a point off the reference rays, let \(i_*(x)\) be its unique reference label, so \(\tau_{i_*}\ge1\) and \(\tau_j\le1\) for \(j\ne i_*\). Use \(h^2=1-r^2\) and \(Z_x=rx+hZ\) with \(Z\) standard planar Gaussian. Write \(A=|x|^2\), \(B=|Z_x|^2\), \(C=x\cdot Z_x\), and \(Q=(A-C)^2+(B-C)^2\). The positive pair row is \(V_i(x)=\mathbb E[Q1_{A_i}(Z_x)\mid x]\), and (CPQ5) defines
\[
\mathcal R=\int\sum_i(1-\tau_i)(f_i-1_{T_i})V_i\,d\gamma_2 .
\]
For any label posterior \(u=(T_rf)_i(x)\),
\[
V_i(x)\ge h^4\Psi(u),\qquad
\Psi(p)=2\int_0^p[-\log(1-v)]^2\,dv+\frac{p^3}{6}.
\tag{OP3}
\]
Indeed \(Q=(|Z_x-x|^4+(|Z_x|^2-|x|^2)^2)/2\). Conditional Gaussian mass of a disk of radius \(h\sqrt t\) is at most that of the centered disk, \(1-e^{-t/2}\), by the layer-cake representation of its density by concentric disks. The shell \(\big||Z_x|^2-|x|^2\big|\le h^2t\) has area at most \(2\pi h^2t\), so its probability is at most \(t\) by the density bound \((2\pi h^2)^{-1}\). For a nonnegative observable \(W\) with \(\Pr(W\le t)\le D(t)\) and an event of mass \(p\), the mass within the event above \(t\) is at least \((p-D(t))_+\). Integrate against \(2t\,dt\) to get the squared lower quantile integral. Use the inverse lower quantiles \(-2\log(1-v)\) and \(v\) for the two observables after dividing by \(h^2\); the factor \(1/2\) in \(Q\) gives (OP3). The function \(\Psi\) is increasing and convex, with continuous value \(25/6\) at one.

The full retained regret obeys
\[
\begin{split}
\frac{\mathcal R}{h^4}\ge \int \bigg[ &
 \sum_{j\ne i_*}(1-\tau_j)F_j\Psi\!\left(\frac{Y_{jj}}{F_j}\right)\\
 &+(\tau_{i_*}-1)(1-F_{i_*})
 \Psi\!\left(\frac{w_{i_*}-Y_{i_*i_*}}{1-F_{i_*}}\right)
 \bigg]d\gamma_2 .
\end{split}
\tag{OP4}
\]
A zero mass term is zero. Average the regret over the three rotations, transporting every label index. The pair kernel of \(V\) is rotation invariant, and the reference simplex and \(\tau\) are equivariant. On the rows taking an incoming label \(j\ne i_*\), the regret weight is \(1-\tau_j\) with signed coefficient \(+1\), and their mean posterior is \(Y_{jj}/F_j\). For an outgoing reference label, the rows on which it is absent have fraction \(1-F_{i_*}\), weight \(\tau_{i_*}-1\), and mean posterior \((w_{i_*}-Y_{i_*i_*})/(1-F_{i_*})\). This accounts for every nonzero term. Apply (OP3) and Jensen separately to these row sets. At the reference simplex every term is zero. Multiply the right side of (OP4) by \(r^2/2\) to bound the calibration debit \(r^2\mathcal R/(2h^4)\) in (CPQ9).

The right side of (OP4) is a convex perspective in the diagonal masses and their denominators. At each fixed categorical orbit and shared \(w,K,\beta\), minimize over nonnegative \(Y\) with the row and column sums, trace (OP1), and inequalities (OP2). The lower bound \(Y_{ii}\ge (41/150)F_i\) on the winner band \([.90,.91]\) can be imposed as well. The unpriced transportation bound also applies to arbitrary ordinary assignments. Transportation feasibility with the stated scalar score is equivalent to feasibility of the average particle rows with the same linear winner inequalities when prices are constant among rows of each selected label, by cloning the normalized row for every selected occurrence. With varying prices, (OP2) is necessary. To preserve exact pointwise feasibility, use the three rows \(U^{(s)}\) separately. Neither version ensures realization by a common Gaussian score field. Other estimates for the same regret can be used via their maximum or allocated on disjoint regions.

## Binary palette

Suppose the palette contains exactly the reference \(i\) and incoming label \(j\). Let \(m=F_j\in(0,1)\), \(p=1-m\), and \(k\) be the remaining label. For the unpriced transportation equations, put \(x=Y_{ii}\) and \(Y_{jj}=K-x\). All entries are fixed by \(x\):
\[
Y_{ji}=w_i-x,\quad Y_{ij}=w_j-K+x,\quad
Y_{ik}=p-w_j+K-2x,\quad Y_{jk}=m-K-w_i+2x .
\]
The entire \(k\)-row is zero. Nonnegativity is exactly the interval
\[
\max\{0,K-w_j,(K+w_i-m)/2\}\le x\le
\min\{w_i,K,(p-w_j+K)/2\}=x_* .
\]
The binary integrand in (OP4) is
\[
m(1-\tau_j)\Psi((K-x)/m)+m(\tau_i-1)\Psi((w_i-x)/m) .
\]
Both terms decrease in \(x\), so the exact transportation minimum is at \(x=x_*\). The two winner inequalities comparing \(i,j\) impose \(K-w_j\ge\Omega_{ij}\) and \(K-w_i\ge\Omega_{ji}\). Their comparisons to \(k\) add the lower endpoint \((\Omega_{ik}+p-w_j+K)/3\) and upper endpoint \((2K+w_i-m-\Omega_{jk})/3\). The constant posterior floor adds the lower and upper endpoints \(p(41/150)\) and \(K-m(41/150)\), respectively. The same monotonicity applies to the constrained interval. A narrower interval from the separate transported score rows can only increase the minimum.

A trace-free bound follows from row \(i\) and column \(j\): \(Y_{ij}\le p-Y_{ii}\), so \(Y_{jj}+w_i-Y_{ii}\ge m-w_k\). The binary integrand is therefore at least
\[
2m\min(1-\tau_j,\tau_i-1)\,\Psi\!\left(\frac{(1-w_k/m)_+}{2}\right).
\tag{OP5}
\]
This is useful on neighboring-ray defects where the unassigned spectator posterior is small. It comes from (OP4) by a single Jensen inequality.

## Radial strengthening of the posterior cost

The shell term in (OP3) can use the actual radius of the
observation. Set \(a=r|x|/h\) and, for \(a>0\), put
\[
 \Lambda(a)=\min\left(1,\
 \min_{\xi\in\{1/3,\,1/2,\,2/3\}}
   \max\left(e^{-(1-\xi)^2a^2/2},
                     \frac{\sqrt{\pi/(8\xi)}}{a}\right)\right).
\]
Use \(\Lambda(0)=1\). Then (OP3)–(OP5) hold with
\[
 \Psi_a(p)=2\int_0^p[-\log(1-v)]^2\,dv+
                        \frac{p^3}{6\Lambda(a)^2}.
 \tag{OP6}
\]
In fact the conditional density of \(s=|Z_x|^2/h^2\) is
\(\frac12 e^{-(s+a^2)/2}I_0(a\sqrt s)\), by planar
polar integration. For \(z>0\),
\[
 I_0(z)\le e^z\min\bigl(1,\sqrt{\pi/(8z)}\bigr).
\]
The second bound follows by integrating
\(e^{-2z\theta^2/\pi^2}\) in the angular integral, since
\(1-\cos\theta\ge2\theta^2/\pi^2\) on \([0,\pi]\).
If \(\sqrt s\le\xi a\), the exponential factor remaining
after extracting \(e^{a\sqrt s}\) is at most
\(e^{-(1-\xi)^2a^2/2}\). Otherwise the inverse square-root
factor is at most \(\sqrt{\pi/(8\xi)}/a\). Thus the density
is at most \(\Lambda(a)/2\), and the shell of scaled width
\(2t\) has probability at most \(\Lambda(a)t\). The lower
quantile for the second observable in (OP3) is now
\(v/\Lambda(a)\), giving (OP6). The same \(a\) occurs on
all three rotated points, so the perspective and transport
arguments are unchanged.

## Matched numerical diagnostic

At \(r=.905\) on the amplitude-.15 inner-wide ring partition of (VM9), the measured debit \(r^2\mathcal R/(2h^4)\) is about \(.221438\). The previous constant incoming benchmark is \(.0002660\), and the unpriced posterior Jensen bound (OP4) is \(.003974\). Minimizing over the transportation interval while retaining the actual pointwise score and trace gives \(.003025\), and (OP5) alone gives \(.002273\). These values are floating-point diagnostics on the same off-contact, nonstationary template. For the nominal choice \(\beta=0\), \(\int b=S_r(H)\simeq.0285783\), \(\int(\max_j w_j-F\cdot w)\simeq.0211095\), and \(\int(\max_j w_j-F\cdot w-b)_+\simeq.0053265\). In particular the averaged winner rule is violated on this test. With the radial shell bound (OP6), the three bounds become
\(.007519\), \(.006511\), and \(.004832\), respectively.
These numerical values concern just the specified template.

[Retained regret (CPQ5), (CPQ9)–(CPQ11)](THREE_CELL_POSITIVE_DILATION_PAIR_CALIBRATION.md)
· [Actual orbit scores and masks (PG10)–(PG12)](THREE_CELL_THREE_WAY_CYCLIC_PURIFICATIONS.md)
· [Matched signed radial probe (VM9)](THREE_CELL_CONDITIONAL_VECTOR_CALIBRATION.md)

Run the numerical diagnostic from the repository root.

    OPENBLAS_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/experiment_three_cell_orbit_posterior_calibration.py

[Matched numerical pilot](experiment_three_cell_orbit_posterior_calibration.py)
