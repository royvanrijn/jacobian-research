# An even-transfer bound for the continuous Gaussian comparison

Fix the centered regular three-cell simplex \(T\) and its three
outgoing rays. A partition can make binary transfers between the
two labels incident to each ray, and can send mass to the third
label. The following comparison keeps the even parts of all three
binary transfers and the third-label transfers in one quadratic
form. It bounds the remaining interaction by a nonnegative
Mehler pairing with the actual unused label capacity on the
reference sectors.

## The common assignment on the three wedges

Number indices cyclically modulo three. Let the angle of ray \(j\)
be \(\theta_j=2\pi j/3\), and take \(T_j\) between rays \(j\) and
\(j+1\). Take the half wedge \(C_j^+\) from angle \(\theta_j\) to
\(\theta_j+\pi/3\), set \(C_j^-=\sigma_j C_j^+\), where
\(\sigma_j\) is reflection through the line of ray \(j\), and put
\(H_j=T_j\setminus C_j^+\). The six half wedges partition the plane
up to null sets. In \(C_j^+\) the reference label is \(j\), and
in \(C_j^-\) it is \(j-1\). For \(x\in C_j^+\), write
\[
 a_j(x)=A_{j-1}(x),\qquad b_j(x)=A_j(\sigma_j x),\qquad
 \alpha_j=(a_j+b_j)/2,\qquad \beta_j=(a_j-b_j)/2 .
\]
This notation allows ordinary or fractional assignments \(A\).
With \(d_j=\mathbf e_{j-1}-\mathbf e_j\) in label space,
write the transfer from \(T\) as \(f=O+E+P\).
On \(C_j^\pm\) the odd part \(O\) equals
\(\pm d_j\alpha_j\) evaluated at the corresponding positive-side
point, and the even part \(E\) equals \(d_j\beta_j\) at both
points. The remaining transfer \(P\) is the amount assigned to
the third label in that wedge times its label-incidence vector.
In particular \(f=O+E\) when the third-label transfers vanish.

Use the unnormalized odd kernel
\[
 K_j(x,y)=M_r(x,y)-M_r(\sigma_j x,y)\qquad(x\in C_j^+)
\]
for the relative Gaussian Mehler density \(M_r\). It is positive
for \(y\) on the positive side of ray \(j\), and negative on the
opposite side. All pairings below are against \(\gamma_2\) in both
variables. Set \(Q_r(g)=\langle g,T_rg\rangle\) and let
\(L_P=-\langle P,T_r1_T\rangle\) be the regret from the third-label
transfers. Define the following reflected capacity on \(H_j\):
\[
 C_j(y)=\big[b_{j+1}+(b_{j+1}-a_{j+1})_+\big](\sigma_{j+1}y)
       +\big[a_{j-1}+(a_{j-1}-b_{j-1})_+\big](\sigma_j y) .
\]
Both arguments lie in the relevant positive half wedges. In
particular \(0\le C_j\le4\). Then
\[
\begin{split}
 R(A)={}&\sum_j\int_{C_j^+}\alpha_j(x)
 \left[
 4\int_{C_j^+}(1-\alpha_j(y))K_j(x,y)\,d\gamma_2(y)
 +\int_{H_j}(4-C_j(y))K_j(x,y)\,d\gamma_2(y)
 \right]d\gamma_2(x),\\
 S_r(T)-S_r(A)\ \ge{}& R(A)+2L_P-Q_r(E+P)-2\langle O,T_r P\rangle .
\end{split}                                                     \tag{ME1}
\]
The term \(R(A)\) is nonnegative. It uses both endpoints of
the common label assignment. The signed spectator term can be
kept in the same pair lift as the even interaction. An absolute
upper bound on it is
\[
 2|\langle O,T_rP\rangle|
 \le4\sum_j\int_{C_j^+}\alpha_j(x)
             \int |K_j(x,y)|p_{\mathrm{third}}(y)\,d\gamma_2(y)
                                                   \,d\gamma_2(x),
\]
where \(p_{\mathrm{third}}(y)\) is the third-label transfer mass at \(y\).
Indeed the label-incidence dot product has absolute value at most
two and the odd combination of the observation endpoints produces
\(K_j\) exactly. No stationarity hypothesis enters (ME1).

## Proof of the interaction bound

Reflection exchanges \(T_j,T_{j-1}\), so their score contrast at
\(x\in C_j^+\) is \(\int_{T_j}K_j(x,y)\,d\gamma_2(y)\).
The score regret of \(E\) vanishes by parity in each wedge.
The remaining binary score term in \(2L\) is therefore
\(4\sum_j\int\alpha_j(x)K_j(x,y)1_{T_j}(y)\,d\gamma_2(x)d\gamma_2(y)\).
In \(Q_r(O)+2\langle O,T_r E\rangle\) the same-wedge terms are
exactly \(4\sum_j\int\alpha_j(x)K_j(x,y)\alpha_j(y)\,
d\gamma_2(x)d\gamma_2(y)\) over the positive half wedges.
The odd-even product on the same wedge vanishes.

For an observation \(x\in C_j^+\), take a positive-side source
\(y^+\in C_{j+1}^+\) and its reflection \(y^-\in C_{j+1}^-\).
The latter lies in \(H_j\). Write \(F_\pm=K_j(x,y^\pm)\).
Then \(0\le F_+\le F_-\). In ray-\(j\) Cartesian coordinates,
\(y^-\) has larger tangential and normal coordinates than \(y^+\),
their radii agree, and both normal coordinates are nonnegative.
The kernel difference is a positive common factor times
\[
  \exp(r z_x z_y/(1-r^2))
       \sinh(r t_x t_y/(1-r^2)),
\]
which is nondecreasing in both source coordinates because
\(z_x,t_x\ge0\). The source label factor is \(d_j\cdot
d_{j+1}=-1\). After removing \(\alpha_j(x)\), the two cross terms
from \(O_{j+1}+2E_{j+1}\) combine to
\[
 \frac{b-3a}{2}F_+ + \frac{3b-a}{2}F_-
 = bF_-+\frac{b-a}{2}(F_-+F_+)-aF_+
 \ \le\ [b+(b-a)_+]F_- .
\]
Here \(a,b\) are the two assignments at the source pair. For the
other edge, \(j-1\), reflect both source points through \(\sigma_j\).
This negates \(K_j\), exchanges the roles of \(a,b\), and puts
the incident point in the same \(H_j\).
The resulting upper bound is the second summand of \(C_j\)
times \(K_j(x,y)\). These are ordered interactions. Summing
over observations gives the asserted capacity bound with
no further factor of two. Subtract it in
\(S_r(T)-S_r(A)=2L-Q_r(f)\) to obtain (ME1).

## Continuous exclusions with unpaired transfers

For a binary-only assignment (\(P=0\)) put
\[
 m=2\sum_j\int_{C_j^+\cap B_{3/2}}\alpha_j\,d\gamma_2,\qquad
 u=\sum_j\int_{C_j^+}|a_j-b_j|\,d\gamma_2.
\]
Assume the even part \(E\) is supported on \(B_{3/2}\).
The odd part may have unrestricted support.
The following directed comparisons apply without volume or
stationary-score conditions:
\[
\begin{array}{c|c|c}
r & \text{sufficient bound on }u & S_r(T)-S_r(A)\text{ at least}\\ \hline
[.90,.91] & m/4000 & 9\cdot10^{-6}\,m^2\\
[.90,.95] & m/50000 & 2\cdot10^{-8}\,m^2 .
\end{array}                                                     \tag{ME2}
\]
For \(m>0\) the bounds exclude arbitrary simultaneous mirror
transfers on the three rays with the indicated unpaired mass.
The profiles need not have equal label widths on each radius.
When the transfers are fully mirrored, (ME1) directly gives
strictness for any nonzero binary assignment at every \(0<r<1\):
\(E=P=0\), \(C_j\le2\), and the pairing with \(H_j\) is strictly
positive for any positive mass of \(\alpha_j\). Those perfectly
mirrored assignments also fall under equal-width angular comparison.
The allowance of an unpaired component is what extends the class.

For (ME2) use in \(H_j\) the disk \(G_j\) of radius \(1/12\)
centered at \((1/12,1/3)\) in ray-\(j\) coordinates.
On the disk \(z_y\ge0,\ t_y\ge1/4,\ |y|<.43\).
It lies inside \(H_j\), since the distance of the center from
its nearer boundary exceeds \(1/12\). Its Gaussian mass is at
least \(\mu_0=e^{-(.43)^2/2}/288\).
If \(b_0\) is the upper correlation and \(a_0=.90\), the displayed
kernel difference and \(\sinh v\ge v\) give
\[
 K_j(x,y)\ge c_{b_0}\,t_x
 \quad(x\in C_j^+\cap B_{3/2},\ y\in G_j),\qquad
 c_{b_0}=\frac{a_0}{2(1-a_0^2)^2}
       \exp\left(-\frac{b_0^2((3/2)^2+.43^2)}{2(1-b_0^2)}\right).
\]
Also \(4-C_j(y)\ge2-\delta_{j+1}(y)-\delta_{j-1}(y)\ge0\),
where the \(\delta\) terms are the two folded \(|a-b|\) functions.
Their combined integral on each \(G_j\) is at most \(u\),
since they come from distinct wedges. In both tests \(u\le\mu_0\).
Thus the integral of the capacity reserve over \(G_j\)
is at least \(\mu_0\), including when the imbalance is concentrated
on one half wedge.

The Gaussian strip bound on one side of a line is
\(\gamma_2(0<t_x<h)\le\phi(0)h\).
Layer cake gives
\(\int_{C_j^+\cap B_{3/2}}\alpha_j t_x\,d\gamma_2
 \ge (\int_{C_j^+\cap B_{3/2}}\alpha_j\,d\gamma_2)^2/(2\phi(0))\).
Sum the three terms to obtain
\(R(A)\ge c_{b_0}\mu_0\,m^2/(24\phi(0))\).
Finally, \(\int |E|\,d\gamma_2=\sqrt2\,u\).
Since \(M_r(x,y)\le e^{|x|^2/2}/(1-r^2)\),
\[
 Q_r(E)\le \frac{2e^{9/8}}{1-b_0^2}\,u^2 .
\]
The directed constants give (ME2). This uses a quadratic cost for
unpaired transfers and permits nonzero unpaired mass proportional
to the core mismatch. For arbitrary spatial candidates (ME1) is
a necessary constraint on the same even and spectator probes.
A complete middle-band cover still needs to classify the branches
where that joint energy or the signed spectator interaction is large.

[Directed comparison constants](check_three_cell_mirror_transfer_energy.py)

## Coupling to the relative exterior and shared probes

Let \(\chi,\eta,R_1,\bar c_1,m_o\) come from
[the relative exterior comparison (IC4)](THREE_CELL_RELATIVE_RADIAL_CUTOFF.md#compact-comparison-and-finite-exact-features),
and put \(q(x)=1.9988-\bar c_1 1_{\{|x|>R_1\}}\).
The fractional assignment \(A^\chi=1_T+\chi f\) is admissible
for (ME1). Its three components are \(O_\chi=\chi O\),
\(E_\chi=\chi E\) and \(P_\chi=\chi P\) because the cutoff
is radial. Apply (ME1) to the compact quadratic in (IC4) to get
\[
\begin{split}
 S_r(T)-S_r(A)\ge{}&
    R(A^\chi)+2L_{P_\chi}-Q_r(E_\chi+P_\chi)
            -2\langle O_\chi,T_r P_\chi\rangle\\
 &\quad +m_o L[\eta^2]-L[2\chi-q\chi^2].
\end{split}                                                     \tag{ME3}
\]
Here \(L[h]=-\langle h f,T_r1_T\rangle\) uses the original
candidate. The last loss is the exact difference between
the cut-off score regret in (ME1) and the score term retained
in (IC4). It must be included in this comparison.

For any smooth scalar probe \(H\), the common even and odd
assignment features are
\[
\begin{split}
 \langle E_{\chi,i},H\rangle
 &=\sum_j d_{j,i}\int_{C_j^+}\chi(x)\beta_j(x)
              [H(x)+H(\sigma_jx)]\,d\gamma_2(x),\\
 \langle O_{\chi,i},H\rangle
 &=\sum_j d_{j,i}\int_{C_j^+}\chi(x)\alpha_j(x)
              [H(x)-H(\sigma_jx)]\,d\gamma_2(x).
\end{split}
\]
Thus one can compute all of these features and the original score and
flow probes from the same assignment data on panels split at the
wedge boundaries. Expanding \(H\) along the normal to each ray
keeps only even powers \(1,t^2,\ldots\) in the first row and odd
powers \(t,t^3,\ldots\) in the second. The coefficients are
tangential functions and the radial cutoff preserves the parity.
Taylor errors are charged to the corresponding absolute local
transfer moments. For the even component the absolute transfer
weight on either half wedge is \(\sqrt2\,|\beta_j|\) after
reflection. It can be nonzero at a point with zero original
transfer, so the adaptive panel bounds for \(\chi E\) use that
reflected weight. The [Gaussian probe projection (PF1)–(PF3)](THREE_CELL_PROJECTED_PANEL_INTERACTION.md)
then treats the energy terms and the score and flow rows on a
common continuous branch.

## Small total transfer mass with mixed leakage

Suppose now that all transfers are in \(B_{3/2}\).
Retain \(m,u\) as above, and let \(\delta=\int p_{\mathrm{third}}\,d\gamma_2\).
A stronger estimate at small \(m\) allows mixed transfers.
For the full band \([.90,.95]\), the following bounds suffice:
\[
  0<m\le1/500,\qquad u\le m/50,\qquad \delta\le m/500 .
\]
Under these hypotheses
\[
             S_r(T)-S_r(A)\ge m^2/100 .                       \tag{ME4}
\]
For ordinary assignments with \(m\ge1/1000\) the orbit mismatch is
at least \(.468m\). This gives a continuous mixed-label subregion
outside the established local basin, with transfers allowed on
all three rays.

To see (ME4), put \(a_0=.90\), \(b_0=.95\), \(R_0=3/2\),
and define
\[
 c_0=\frac{2\Phi(a_0 R_0/\sqrt{1-a_0^2})-1}{2R_0},\quad
 M_0=\frac{e^{R_0^2/2}}{1-b_0^2},\quad
 K_0=2M_0\left(R_0+\frac{e^{-1/2}}{\sqrt{1-b_0^2}}\right).
\]
On \(C_j^+\cap B_{R_0}\) the reference pair gap is at least
\(c_0t_x\). In the reflected conditional Gaussian integral the
factor for the tangential coordinate is at least \(1/2\),
since that observation coordinate is nonnegative. The normal
density difference integrates to \(2\Phi(rt_x/\sqrt{1-r^2})-1\).
Concavity on \([0,R_0]\) proves the estimate.
Also \(|K_j(x,y)|\le K_0 t_x\) for every \(y\).
Indeed complete the square in the relative Mehler density as
\[
 M_r(x,y)=\frac{e^{|x|^2/2}}{1-r^2}
               e^{-|v|^2/2},\qquad v=\frac{ry-x}{\sqrt{1-r^2}} .
\]
Its normal derivative in \(x\) is bounded by
\(M_0(R_0+e^{-1/2}/\sqrt{1-b_0^2})\), since
\(|v\cdot n|e^{-|v|^2/2}\le e^{-1/2}\) for each unit \(n\).
Integrate along the reflection segment of length \(2t_x\).

In the capacity proof each off-wedge coefficient is at most
\(2b\) or \(2a\) at its source pair and therefore at most \(4\alpha\).
The diagonal binary term also has coefficient \(4\alpha\).
After retaining the binary regret, this bounds the removed
interaction in the \(j\)-th observation row by \(2m K_0t_x\).
The signed spectator interaction costs at most \(4\delta K_0t_x\).
Finally, the bound \(M_r\le M_0\) and
\(\int |E+P|\,d\gamma_2\le\sqrt2(u+\delta)\) give
\(Q_r(E+P)\le2M_0(u+\delta)^2\).
The centered reference regret of the spectator transfers is
nonnegative. With the same one-sided layer cake as in (ME2),
the deficit is at least
\[
 \frac{4c_0-2mK_0-4\delta K_0}{24\phi(0)}m^2
       -2M_0(u+\delta)^2 ,
\]
where the numerator of the first term is positive in the
stated domain. The checker verifies the final comparison
uniformly at the displayed worst allowed masses.

For the distance claim, retain only the matched swaps of the
ordinary assignment, using \(\min(a_j,b_j)\) on each reflected
pair, to obtain an ordinary partition \(B\). It differs from
\(T\) on mass \(m_B=m-u\), and from \(A\) on mass \(u+\delta\).
A reference simplex at mismatch at least \(2m_B\) from \(T\)
has mismatch at least \(m_B\) from \(B\) by triangle inequality.
A reference within \(2m_B\le.004\) has the aligned label matching
and is a rotation through an angle of magnitude less than \(\pi/3\).
For this, identify the unlabelled fan by a rotation through
\(|\theta|\le\pi/3\). Its best possible label matching
has mismatch at least \(3|\theta|/(2\pi)\), by bounding each
overlap by \(2\pi/3-|\theta|\). At the resulting small angle,
a different matching disagrees on at least one full main
overlap of angular length \(2\pi/3-|\theta|\).
The rotation strip in each wedge meets at most one side of
each reflected pair. If its total change from \(T\) is \(q\),
its overlap with the changes of \(B\) is at most
\(\min(q,m_B/2)\). The mismatch with \(B\) is at least
\(m_B+q-2\min(q,m_B/2)\ge m_B/2\).
Subtract \(u+\delta\) to get the claimed distance for \(A\).
