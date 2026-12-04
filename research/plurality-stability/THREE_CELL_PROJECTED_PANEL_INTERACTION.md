# Positive compact interaction from Gaussian panel probes

The compact interaction in (IC4) can be bounded above by a positive
quadratic in shared assignment features and a relative score-loss
allowance. The feature space uses Gaussian values and derivatives at
chosen panel centers. Its orthogonal projection makes the interaction
error quadratic in the local feature error, giving a charge of order
\(h^{2m}\) for an order-\(m\) remainder on panels of radius at most \(h\).

[Exact compact comparison and relative convolution bound (IC3)–(IC4)](THREE_CELL_RELATIVE_RADIAL_CUTOFF.md)

## The retained positive interaction

Use \(a=9/10\le r\le b\le19/20\), \(\lambda^2=(1-r^2)/r\),
and \(\lambda_b^2=(1-b^2)/b\). Let \(K_\lambda\) be the planar
Gaussian density with covariance \(\lambda^2 I_2\). For the simplex
transfer \(f=A-1_T\) and cutoff \(\chi\) define
\[
  g_i(x)=\chi(x)(2\pi)^{-1/2}
        \exp\big(-|x|^2/[2(1+r)]\big) f_i(x).
\]
The Lebesgue conjugation of the Mehler kernel gives
\(Q_r(\chi f)=r^{-1}\sum_i\langle g_i,K_\lambda*g_i\rangle\).

Write \(\Psi_x(z)=K_{\lambda/\sqrt2}(x-z)\) in
\(\mathcal H=L^2(\mathbb R^2,dz)\), so
\(\langle\Psi_x,\Psi_y\rangle_{\mathcal H}=K_\lambda(x-y)\).
Partition the compact support into panels \(C\) and choose a center
\(c_C\) with \(|x-c_C|\le h_C\) on each panel. For integers
\(m_C\ge1\) project to the span \(\mathcal V\) of
\(\partial_c^\alpha\Psi_c|_{c=c_C}\), \(0\le|\alpha|<m_C\).
Write
\[
  Q_{\mathcal V}=\frac1r\sum_i\left\|
                P_{\mathcal V}\int g_i(x)\Psi_x\,dx\right\|_{\mathcal H}^2 .
\]
This is a positive quadratic in the linear assignment features
\(\int g_i(x)\partial_c^\alpha K_\lambda(x-c)|_{c=c_C}\,dx\).
The Gram entries are
\(\partial_c^\alpha\partial_{c'}^\beta K_\lambda(c-c')\)
at the chosen centers. For distinct centers these features are
independent. Fourier transformation and division by the nonzero
Gaussian multiplier turns any dependence into the transform of
derivatives of delta masses at distinct centers, and each set of
derivatives has independent coefficients. Merge repeated centers
by keeping their largest derivative order.

The local derivatives are the Gaussian Taylor expansions used
in the fast Gauss transform. The orthogonal projection allows
a squared relative energy bound in this comparison. [Greengard and Strain, §2](https://doi.org/10.1137/0912004)

## A relative error with even powers of the panel radius

Taylor expand the Hilbert-valued map \(x\mapsto\Psi_x\) about \(c_C\)
to order \(m_C-1\), and call the remainder \(E_x\).
The polynomial part belongs to \(\mathcal V\). Orthogonal projection gives
\[
 0\le Q_r(\chi f)-Q_{\mathcal V}
  =\frac1r\sum_i\left\|(I-P_{\mathcal V})\int g_i(x)E_x\,dx\right\|^2
  \le \frac1r\sum_i\left\|\int g_i(x)E_x\,dx\right\|^2 .
 \tag{PF1}
\]
The inner product of two remainders is an integral of a mixed
directional derivative of \(K_\lambda\) of order \(m_C+m_D\).
Each remainder contributes a factor \(h_C^{m_C}/m_C!\) or
\(h_D^{m_D}/m_D!\) in the upper bound. The two arguments of the
mixed derivative range along the segments from the centers to \(x,y\).

For \(k\) unit derivative directions, write
\[
 B_k(u)=\sum_{j=0}^{\lfloor k/2\rfloor}
     \frac{k!}{2^j j!(k-2j)!}u^{k-2j}.
\]
The absolute derivative is bounded by
\(\lambda^{-k}K_\lambda(z)B_k(|z|/\lambda)\).
Indeed, differentiating the exponential of its quadratic logarithm
partitions the derivatives into singleton factors bounded by
\(|z|/\lambda^2\) and paired factors bounded by \(\lambda^{-2}\).
Counting the \(j\) disjoint pairs gives the coefficient in \(B_k\).
The signs from the two endpoints do not affect the absolute bound.

For a common order \(m\ge1\) and radius bound \(h\), set \(s=h/\lambda_b\).
For a difference \(z\) along the segments, put \(u=|z|/\lambda\)
and \(v=|x-y|/\lambda\). Then \(v\le u+2s\), and
\[
 -u^2/2+v^2/4\le -u^2/5+6s^2 .
\]
Use the constants
\[
 b_k=\sum_{j=0}^{\lfloor k/2\rfloor}
        \frac{k!}{2^j j!(k-2j)!}
        \left(\frac{5(k-2j)}{2e}\right)^{(k-2j)/2},
\]
with factor one at \(k-2j=0\). Maximizing each monomial
against \(\exp(-u^2/5)\) bounds \(\sup_{u\ge0}B_k(u)e^{-u^2/5}\)
by \(b_k\). Since \(K_\lambda(z)/K_{\sqrt2\lambda}(x-y)
=2\exp(-u^2/2+v^2/4)\), (PF1) yields
\[
 Q_r(\chi f)-Q_{\mathcal V}
   \le \frac{2e^{6s^2}b_{2m}s^{2m}}{a(m!)^2}
                      \langle |g|,K_{\sqrt2\lambda}*|g|\rangle .
\]
Pointwise \(|g|\le\sqrt{\phi_2}|f|\), so (IC3) bounds this
convolution by \(C_b L[1]\), where
\(C_b=24e^{1/25}/(\sqrt\pi\,\lambda_b)+10\).
Because \(L[1]=L[\chi^2]+L[\eta^2]\), charge the resulting
error to the two regret terms of (IC4).

The following directed choices each give error below \(.004L[1]\).
The feature count is per center before the common label index.

| Upper rate \(b\) | Taylor degree | Maximum panel radius | Features per center |
|---:|---:|---:|---:|
| \(.91\) | 3 | \(.08\) | 10 |
| \(.91\) | 5 | \(.13\) | 21 |
| \(.91\) | 7 | \(.17\) | 36 |
| \(.95\) | 3 | \(.057\) | 10 |
| \(.95\) | 5 | \(.095\) | 21 |
| \(.95\) | 7 | \(.125\) | 36 |

## An adaptive charge from the same transfer

For a panel \(C\) retain the absolute transfer feature
\[
 D_C=\int_C\chi(x)(2\pi)^{-1/2} e^{-|x|^2/[2(1+r)]}
                     \sum_{j\ne T(x)} A_j(x)\,dx .
\]
It satisfies \(\int_C |g|\le\sqrt2 D_C\) for ordinary or
fractional assignments. Put
\(u_0=(|c_C-c_D|-h_C-h_D)_+/\lambda\), \(k=m_C+m_D\), and
\[
 \mathcal B_k(u_0)=
  \sum_{j=0}^{\lfloor k/2\rfloor}
   \frac{k!}{2^j j!(k-2j)!}
    w_j^{k-2j}e^{-w_j^2/2},\qquad
 w_j=\max(u_0,\sqrt{k-2j}).
\]
Use \(w_j^0=1\) in the constant term. Each \(w_j\) maximizes
its monomial times the Gaussian for \(u\ge u_0\).
Using this bound directly in (PF1) gives
\[
 Q_r(\chi f)-Q_{\mathcal V}
 \le \frac1{\pi r\lambda^2}
   \sum_{C,D}
    \frac{(h_C/\lambda)^{m_C}(h_D/\lambda)^{m_D}}
         {m_C!\,m_D!}\,\mathcal B_{m_C+m_D}(u_0)D_C D_D .
\]
The charge vanishes on a panel without transfers and decays with
separation. Every error, linear regret, and score probe uses the
same underlying assignment. The remaining feasibility comparison
needs a cover of the common assignment moments and winner conditions.
A uniform grid remains expensive, so the pairwise allowance is
especially relevant when a branch supplies spatial support bounds.

[Directed panel-radius checks](check_three_cell_projected_panel_interaction.py)

## Reuse the projection for the compact score basin

The same probe coordinates control the stability comparison and the
[compact score-field basin (SF1)](THREE_CELL_NESTED_CONE_GEOMETRY.md#a-compact-score-field-criterion-for-the-same-basin).
Put \(\phi_2=d\gamma_2/dx\), \(s_r(x)=(2\pi)^{-1/2}
e^{-|x|^2/[2(1+r)]}\), and \(a_r(x)=s_r(x)/(r\phi_2(x))\).
For \(F_i=\int g_i(y)\Psi_y\,dy\) the exact Mehler factorization gives
\[
  T_r(\chi f_i)(x)=a_r(x)\langle F_i,\Psi_x\rangle_{\mathcal H}.
\]
A score or score derivative with index \(s=(x,\alpha)\) therefore
uses the test vector \(\Theta_s=\partial^\alpha_x(a_r(x)\Psi_x)\).
The term \(\langle P_{\mathcal V}F_i,\Theta_s\rangle\) is a linear function of
the same assignment probes that give \(Q_{\mathcal V}\). For any finite family
of such tests, define the known Gram matrix
\(K_{st}=\langle (I-P_{\mathcal V})\Theta_s,(I-P_{\mathcal V})\Theta_t\rangle\).
Its entries are obtained by differentiating \(a_r(x)a_r(y)K_\lambda(x-y)\)
and subtracting the finite projection Gram. Write the residual score
rows as \(E_{si}=\langle (I-P_{\mathcal V})F_i,(I-P_{\mathcal V})\Theta_s\rangle\) and
use \(W_{ij}=\langle(I-P_{\mathcal V})F_i,(I-P_{\mathcal V})F_j\rangle\).
They satisfy
\[
 \begin{pmatrix} K&E\\E^{\mathsf T}&W\end{pmatrix}\succeq0,\qquad
 E\mathbf1=W\mathbf1=0,\qquad
 \operatorname{tr}W=r[Q_r(\chi f)-Q_{\mathcal V}].
 \tag{PF2}
\]
The constraints follow by taking the Gram matrix of the residual
test vectors and residual label features. In particular a bound
\(Q_r(\chi f)-Q_{\mathcal V}\le\varepsilon_Q\) gives
\(\operatorname{tr}W\le r\varepsilon_Q\) in the score certificate.
Each direction \(c\) in the label plane also satisfies
\(|\sum_i c_i E_{si}|^2\le K_{ss}\,c^{\mathsf T}Wc\).
At a probe center with \(|\alpha|<m_C\) the residual of \(\Theta_s\)
vanishes exactly by the product rule. Away from the centers the
Gram accounts for the shared error across scores, derivatives and
labels. The pairwise charge of (PF1) can be used as \(\varepsilon_Q\)
on branches with spatial transfer bounds.

The score criterion needs the full \(T_rf_i\) on a disk of radius
less than four. For \(|x|\le4\) and \(r\in[.90,.95]\), the omitted
part of \(T_rf_i\) is supported on \(\{|Y|\ge9\}\) under the conditional
Gaussian \(Y=rx+\sqrt{1-r^2}Z\). This forces
\(|Z|\ge5/\sqrt{.19}\). Since \(|(1-\chi)f_i|\le1\), the absolute
score error for one label is at most \(e^{-1250/19}\).
Differentiating the conditional Gaussian density in a unit direction
and applying Cauchy–Schwarz bounds the derivative error by
\((10/3)e^{-625/19}\). Both errors at most double for a pair contrast.
These are uniform across the high band and may be charged separately
from (PF2). To verify the price condition from the same assignment, one can retain
six more linear masses. On each side \(i\) of each outgoing simplex ray
\(ij\), use the reference strip \(3/10<z<7/10\), \(0<t<4D_*\)
in tangential and inward-normal coordinates and require positive
\(A_i\)-mass there. Assume the compact pair score bound of (SF1).
At an actual winning point of label \(i\) in its strip,
\(\beta_i-\beta_j\le U_i^T-U_j^T+V_i-V_j\).
The reference contrast vanishes on the line and is \(k_r\)-Lipschitz
with \(k_r=\sqrt{2/\pi}\,r/\sqrt{1-r^2}\). Consequently
\[
  \beta_i-\beta_j\le 4 k_r D_*+
    \frac{D_*}{1-r^2}\exp\left(\frac{(7/10)^2+(4D_*)^2}{2}\right)
   < 23D_* .
\]
Apply the same test from label \(j\). Positive occupancy of all six
strips thus verifies the price part of (SF1) on the full band. Branches
using this test still have to verify the uniform score inequalities
between test points and classify candidates without this occupancy.

## Joint flow inequalities in the same projection

For a fixed field \(V\) from
[the Gaussian-volume-preserving stationarity test (FQ1)](THREE_CELL_FLOW_WINNER_CUT.md#joint-core-stationarity-using-the-affine-interaction-moments),
put
\[
  \Xi_V(x)=V(x)\cdot\nabla_x\Psi_x+
                  (V(x)\cdot\nabla\log a_r(x))\Psi_x,\qquad
  G_{Vi}=\int g_i(x)\Xi_V(x)\,dx .
\]
Then the compact quadratic in (FQ1) is exactly
\(r^{-1}\sum_i\langle F_i,G_{Vi}\rangle\).
Indeed \(\phi_2 a_r=s_r/r\), and differentiating the compact score
acts on \(a_r(x)\Psi_x\). The support of \(V\) lies where \(\chi=1\).
The projected term \(r^{-1}\sum_i\langle P_{\mathcal V}F_i,P_{\mathcal V}G_{Vi}\rangle\)
is bilinear in the shared stability features and linear \(V\)-weighted
assignment probes. 
Write \(\xi_C=\sup_{x\in C}\|(I-P_{\mathcal V})\Xi_V(x)\|_{\mathcal H}\).
The supremum vanishes if the panel avoids the flow support. It can be
enclosed using the same differentiated Gaussian Gram as in (PF2).
A bound without Gram inversion follows by Taylor expansion of
\(\Psi\) and its first derivative at \(c_C\). With \(m=m_C\), put
\[
  M_m=\lambda^{-m}\left(\frac{(2m)!}
                              {2^m m!\,2\pi\lambda^2}\right)^{1/2}.
\]
In the squared norm of an \(m\)-fold directional derivative of
\(\Psi\), only the \(m\) pair factors of the mixed derivative of
\(K_\lambda\) at zero survive. This bounds the norm by \(M_m\)
for arbitrary unit directions. The Taylor polynomials for the value
and first derivative use derivatives of orders below \(m\), so
\[
 \xi_C
 \le M_m\sup_{x\in C}\left[
     |V(x)|\frac{h_C^{m-1}}{(m-1)!}
     + |V(x)\cdot\nabla\log a_r(x)|\frac{h_C^m}{m!}
                         \right].
\]
For \(m=1\) the first term uses the direct first-derivative norm.
As before \(\int_C|g|\le\sqrt2 D_C\). Orthogonality therefore bounds
the absolute error in the compact flow quadratic by
\[
  \sqrt{2\varepsilon_Q/r}\sum_C D_C\,\xi_C .
  \tag{PF3}
\]
Use the independent tail charge (FQ2) when returning to the full
flow equation. The stability, score and flow comparisons now use
the same residual interaction allowance and the same label
transfers. The new flow probes and their enclosing radii have
yet to be tested in a complete adaptive cover.
