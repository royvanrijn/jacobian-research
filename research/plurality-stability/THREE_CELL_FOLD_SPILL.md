# Finite reflection swaps charge inversions to the actual hemispheric spill

Let \(f=1_A\) be an ordinary balanced planar Gaussian noise-stability maximizer at \(r\in[.90,.91]\). Fix the labeled regular simplex used for the allowed hemispheres. Let
\[
  D=\bigcup_i A_i\cap\{x:c_i\cdot x<0\},\qquad \delta=\gamma_2(D).
\]
The following finite comparison uses the unmodified assignment \(A\). It relates binary angular inversions to the same ordinary labeling's forbidden transfers. It gives linear rows for fixed spatial panels and an alternative quantitative entry criterion when the radial profile of \(D\) is known. [Weighted hemispheric sorting](THREE_CELL_WEIGHTED_HEMISPHERIC_SORT.md)

## A balanced finite swap in the original assignment

For a reference pair \(i,j\), write \(w=\pi/6\) and use relative angles in its designated overlap \([-w,w]\), with \(j\) in the counterclockwise direction. Choose reflection axis \(\theta\in(-w,w)\), write \(R_\theta\) for the reflection, and use the positive halfplane \(H_\theta\) with angles \(\theta+\psi\), \(0<\psi<\pi\). Let \(G_\theta\) be the wedge of all \(x\in H_\theta\) whose angles and reflected angles both lie in \([-w,w]\). Define its reversed set and the folded spill density by
\[
 E_\theta=\{x\in G_\theta:f(x)=\mathbf e_i,\ f(R_\theta x)=\mathbf e_j\},
 \qquad d_\theta(y)=1_D(y)+1_D(R_\theta y).
\]
Write \(v=\mathbf e_j-\mathbf e_i\) and
\[
 W_\theta(x,y)=M_r(x,y)-M_r(x,R_\theta y),\quad x,y\in H_\theta.
\]
Let \(V_\theta(x)\) be the ordered witness from (HS2), with \(s=|x|\):
\[
 \tfrac38s+\tfrac18\le |y|\le\tfrac38s+\tfrac38,\qquad
 w+|\theta|<\arg y-\theta<w+|\theta|+\pi/36.
\]
For \(x\in G_\theta\), put \(K_\theta(x)=\int_{V_\theta(x)}W_\theta(x,y)\,d\gamma_2(y)\).

Swapping all pairs indexed by \(E_\theta\) preserves the Gaussian masses of all labels. The folded energy identity (DG50) gives its gain as
\[
 2\int_{E_\theta}\int_{H_\theta\setminus E_\theta}
  W_\theta(x,y)\,v\cdot[f(y)-f(R_\theta y)]\,d\gamma_2(y)d\gamma_2(x).
\]
If both endpoints of an unswapped pair are in allowed hemispheres for their assigned labels, the inner contrast is nonnegative. Indeed the only possible negative pair in those hemispheres is \(i,j\) reversed within the designated overlap, and that set was swapped. The contrast is always at least \(-2\). The witness is disjoint from \(G_\theta\), and its contrast is at least one whenever neither endpoint spills. This uses precisely the geometry of (HS2): one angle has absolute value between \(30^\circ\) and \(35^\circ\) and belongs to the corresponding pure interval, while the other endpoint cannot have the opposite incident label unless it spills. Thus maximality and \(W_\theta>0\) give the exact necessary inequality
\[
 \int_{E_\theta}K_\theta(x)\,d\gamma_2(x)
 \le\int_{E_\theta}\int_{H_\theta}
 (2+1_{V_\theta(x)}(y))W_\theta(x,y)d_\theta(y)\,
                       d\gamma_2(y)d\gamma_2(x).                    \tag{FS1}
\]
This derivation uses the finite balanced replacement and no stationary-price estimates. [Folded energy identity, DG50](THREE_CELL_DIRECT_GLOBAL_INEQUALITY.md#exact-comparisons-within-reflection-orbits)

## Exact linear panel rows with shared cyclic spill

For \(y\in H_\theta\), let
\[
 w_\theta(y)=T_r1_{G_\theta}(y)-T_r1_{R_\theta G_\theta}(y)
                         =\int_{G_\theta}W_\theta(x,y)\,d\gamma_2(x).
\]
Extend this function by reflection. The right side of (FS1) is at most \(3\int_D w_\theta\,d\gamma_2\). For any finite family of disjoint panels \(C\subset G_\theta\), choose a directed lower bound \(k_C\) for \(K_\theta\) on \(C\), with \(k_C\ge0\). The inclusion–exclusion bound
\(\gamma_2(E_\theta\cap C)\ge \gamma_2(A_i\cap C)+\gamma_2(A_j\cap R_\theta C)-\gamma_2(C)\) gives the finite row
\[
 \sum_C k_C
    [\gamma_2(A_i\cap C)+\gamma_2(A_j\cap R_\theta C)-\gamma_2(C)]
           \le3\int_D w_\theta\,d\gamma_2 .                        \tag{FS2}
\]
A lower bound for each \(k_C\) is available directly from (HS2) whenever \(C\subset B_{9/2}\). The right side keeps the actual assigned label on each forbidden region and a known Gaussian probe. When panel inversions are themselves retained jointly, their actual masses may replace the inclusion–exclusion expression.

Here is a version that directly uses the cyclic projection \(F=Pf\). Sum (FS2) over the three rotated references, preserving the roles of the labels. If \(G_\theta,R_\theta\) and the panels denote the initial reference, the three right-side spatial probes are \(w_\theta\) and its spatial rotations. Their sum \(\overline w_\theta\) is rotation-invariant. For any rotation-invariant function \(h\) one has
\[
              \int_D h\,d\gamma_2
       =\int h(x)\sum_iF_i(x)1_{\{c_i\cdot x<0\}}\,d\gamma_2(x).     \tag{FS3}
\]
This follows by averaging the indicator-weighted label sum over the three rotations and changing variables. Consequently the summed right side uses only the cyclic profile and the left side keeps the ordinary assignment. At \(\theta=0\) these reflected pairs are contained in the six-point orbits generated by the \(120^\circ\) rotation and the reference-ray reflection. Thus one may evaluate the inversion indicator exactly in a finite assignment model on those orbits, with no product of unknown label masses.

## A radial posterior bound for inversion mass

Put \(d_-=1-.91^2,\ d_+=1-.90^2\). For \(0<R\le9/2\), define
\[
 \delta_R=\frac{d_-^2e^{-5R^2/2}}
                    {48000(R/2+\sqrt{d_+/e})},\qquad
 U_R=\int_D T_r1_{\{|x|>R\}}\,d\gamma_2 .
\]
In this expression \(e\) is Euler's number. If \(\delta<\delta_R\), let \(\lambda_R=1-\delta/\delta_R\). For every reference pair and reflection,
\[
 \int_{E_\theta\cap B_R}
            \frac{s\psi}{8000}e^{-2s^2}\,d\gamma_2(x)
                                   \le \frac{3U_R}{\lambda_R}.    \tag{FS4}
\]
To see this, write \(u=s\sin\psi\) for the positive normal coordinate of \(x\), and \(z\) for that of \(y\). With \(d=1-r^2\), the Gaussian-relative kernel satisfies
\[
 \begin{split}
 W_\theta(x,y)&\le M_r(x,y)\frac{2ru z}{d},\\
 M_r(x,y)&=d^{-1}e^{s^2/2}
                \exp\big(-r^2|y-x/r|^2/(2d)\big).
 \end{split}
\]
Since \(z\le u/r+|z-u/r|\) and \(\sup_{t\ge0} t e^{-r^2t^2/(2d)}=\sqrt d/(r\sqrt e)\), one obtains
\[
 W_\theta(x,y)\le
              \frac{2u e^{s^2/2}}{d^2}(u+\sqrt{d/e}).
\]
For \(x\in E_\theta\) one has \(u\le s/2\) and \(u\le s\psi\). Using \(\int_{H_\theta}d_\theta\,d\gamma_2=\delta\), the debt on the right of (FS1) at \(s\le R\) is at most \((\delta/\delta_R)(s\psi/8000)e^{-2s^2}\). The left side dominates the latter weight without the prefactor, by (HS2). For \(s>R\), use \(W_\theta\le M_r\) and remove the restriction \(x\in E_\theta\). Symmetry of the radial tail under reflection gives an integrated debt at most \(3U_R\). This proves (FS4). In particular if a designated reflection's inversion set is supported in \(B_R\) up to null sets and \(\delta<\delta_R\), there can be no positive mass of inversions for that reflection. In this case the proof has no outer debt term.

Both \(\delta\) and \(U_R\) are the exact ordinary radial spill probes in (FS3), hence can be evaluated from \(F\) without dropping the joint angular assignment. Even without that profile, when \(D\subset B_a\) and \(R>.91 a\) one has
\[
                  U_R\le \delta
                 \exp\big(-(R-.91a)^2/(2d_+)\big) .               \tag{FS5}
\]
Indeed a Gaussian transition from \(y\) with \(|y|\le a\) can leave \(B_R\) only if its planar standard noise has radius at least \((R-r a)/\sqrt{1-r^2}\); the planar radial tail is exact.

## Entry with a measured spill profile

In each reference pair overlap at each radius, increasingly sort the original incident labels among their own points, keeping every spectator point fixed. Call the resulting assignment \(A^\#\). The two sides of the sorted switch have equal angular masses \(m(s)\) of changed incident labels. Every such opposite-side pair is an inversion, with total integrated separation at least \(m(s)^3\), as in (HS3). The Fubini factor in (HS3) applies unchanged to these eligible positions even when spectator points leave holes. From (FS4), the quantity that plays the role of the gain bound \(\epsilon\) in that computation is \(6U_R/\lambda_R\). The factor two accounts for the two ordered folded cross terms. Thus
\[
 d(A,A^\#)\le e^{-R^2/2}
          +\left(\frac{144\cdot8000}{\pi R}
                        e^{R^2}\frac{6U_R}{\lambda_R}\right)^{1/3}. \tag{FS6}
\]

Let \(B\) be the balanced hemispheric repair of \(A\) from (HC2), and \(B_\mathrm{sort}\) its overlap-preserving sort. On each overlap and each radius, write \(C\) for the spectator positions of \(A\). The two sorted assignments are monotone on \(C^c\), so their mismatch there is the absolute difference of their \(j\)-masses on \(C^c\). That difference is at most the mismatch of \(A,B\) on \(C^c\) plus the absolute difference between the \(j\)-masses of \(B\) and \(B_\mathrm{sort}\) on \(C\), since the total overlap masses of \(B\) and \(B_\mathrm{sort}\) agree. The latter difference is at most \(|C|\). Both repairs mismatch \(A^\#\) at all spectator positions, so globally
\[
             d(A^\#,B_\mathrm{sort})\le d(A,B)+\delta\le3\delta.
\]
Outside overlaps every position in \(B\) uses its unique allowed label, so no additional mismatch is needed there. Consequently
\[
 d(A,T_\alpha)\le3\delta+e^{-R^2/2}
 +\left(\frac{144\cdot8000}{\pi R}
                  e^{R^2}\frac{6U_R}{\lambda_R}\right)^{1/3}
 +\sqrt{52000\delta}.
\]
The rotation \(T_\alpha\) comes from the same labeled arc comparison as (HS3), since \(S_r(T)-S_r(B_\mathrm{sort})\le4\delta\).

For illustration, the directed checker gives the following cases on \([.90,.91]\). If \(D\subset B_1\) and \(\delta\le2.7\cdot10^{-24}\), take \(R=3.956\) to enter the \(1/2500\) winner basin. If \(D\subset B_{3/4}\) and \(\delta\le6\cdot10^{-15}\), take \(R=2.664\) to obtain \(d(A,T_\alpha)<.03\), excluding \(S_r(f-Pf)\ge.06\) in the matching chirality. These are sample bounds with localized spill hypotheses. The finite comparison (FS1)–(FS3) applies without those restrictions, including for large defect. [Winner basin](THREE_CELL_LARGER_WINNER_BASIN.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_fold_spill.py
