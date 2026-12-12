# Binary comparisons at twice the angle and a shared junction

Use the notation of [the return comparison](THREE_CELL_RETURN_COMPARISON.md).
For a balanced ordinary planar partition \(A\), let
\(D=1-S_r(A)-(1-S_r(T))\), \(r=\cos t\in[.899,1)\),
\(h=\sin t,\ z=\cos(2t),\ H=\sin(2t)\). Write \(R\) for the return
probability on \(X_0=rX-hZ,\ X_1=X,\ X_2=rX+hZ\), with \(X,Z\)
independent standard planar Gaussians.

A single label change pays the entire binary linear loss at the
doubled angle and leaves two **positive strips**. A common rotation
makes the binary competitors for the three unordered label pairs
balanced simultaneously. This gives a global comparison (BR5)
in which only interactions between distinct transfers and the
conditional overlap charge can be adverse. The binary deficits
must be retained. In (BR6) a shifted junction shows how a
first-order cost in these deficits can occur even for a
second-order change in the original perimeter.

## Two exact strips for one change

At \(x\) let \(a=T(x)\), let \(b\ne a\) be the new label,
and let \(c\) be the other label. Normalize the simplex linear
forms \(\ell_i\) to have unit pairwise gradient differences.
Use coordinates \(n=\ell_a-\ell_b,\ w=\ell_c-\ell_b\).
The unit gradients have inner product \(1/2\). Put
\[
 d=n(x)>0,\quad D_c=w(x)\le d,\quad q=rd,\quad
 p=d/(2r),\quad P=D_c/(2r).
\]
In particular \(q>p\ge P\). Use \(Y=rx+hZ\), and in probabilities
below use \(n,w\) for \(n(Y),w(Y)\). Let
\[
 \begin{split}
 g_z(d)&=2\Phi(zd/H)-1,\\
 s(x,b)&=2\Pr(0<n<p,\ w>P)\\
       &\quad+2\Pr(n<0,\ \max(0,P)<w<q).
 \end{split}
\]
Set both quantities to zero on unchanged points. With the
ordinary score regret \(l\) and sum \(u\) of the conditional
one-position return probabilities from (RC4), we have
\[
                     2l(x,b)-u(x,b)=g_z(d)+s(x,b).              \tag{BR1}
\]
This holds also when both other labels beat \(b\) at \(x\).
All boundary ties can be ignored in Gaussian integrals.

For a middle change the two other observations are \(Y,2rx-Y\).
Their two labels cannot agree except at \(a\), by convexity of
the cones. Write \(p_i=\Pr(T(Y)=i)\). The return cost is
\(2p_a-1+2\Pr(T(Y)=c,T(2rx-Y)=b)\). For an endpoint change,
the middle and opposite endpoint are \(Y,2rY-x\). The cost
is \(\Pr(T(2rY-x)=b,T(Y)\ne b)\) for either endpoint.
Subtract from \(2(p_a-p_b)\) to obtain
\[
  1-2\Pr(T(Y)=b\ \text{or}\ T(2rY-x)=b)
    -2\Pr(T(Y)=c,T(2rx-Y)=b).
\]
The union is contained in \(n<p\), whose probability is
\(\Phi(-zd/H)\). Its complement within \(n<p\) consists of
\(0<n<p,\ w>P\) and \(n<0,\ w>\max(0,P)\).

The last probability has a particularly simple image. Its
event is exactly \(n>2q,\ w>n\). Indeed the second observation
must have negative normal, and \(w>n>2q\ge2rD_c\) also gives
it negative \(w\). Reflect the normal coordinate about \(q\)
with tangent unchanged. This preserves the law and sends
\((n,w)\) to \((2q-n,w+q-n)\), hence the event to
\(n<0,\ w>q\). Subtracting gives exactly the two strips.

## Charge only overlaps that can spoil the chosen order

Use the ordering sign \(\chi(Z)\) and cyclic orientation \(q_A\)
from [CY1 and CY7](THREE_CELL_CYCLIC_TWO_STEP.md). Let
\(O=\Pr(\chi q_A=-1)\). For a triple write
\(m_j=1_{\{A(X_j)\ne T(X_j)\}}\).
Define \(o_j\) as the indicator of opposite order when using the
actual label only at position \(j\) and the reference labels at
both others. Then \(o_j\le m_j\). Write
\[
 \begin{split}
 o(x)&=\sum_j\mathbb E[o_j\mid X_j=x],\\
 v_*(x)&=\sum_j\sum_{k\ne j}\mathbb E[o_j m_k\mid X_j=x],\\
 \Lambda&=\int\min(o,v_*)\,d\gamma_2 .
 \end{split}
\]
Every integrand defining \(v_*\) uses just two actual labels.
The remaining observation and the order sign are determined
by that pair of locations. For every measurable selector \(E\),
\[
 1_{\{\chi q_A=-1\}}\ \ge\
 \sum_j 1_E(X_j)o_j\left(1-\sum_{k\ne j}m_k\right).
\]
For a single change any count is correct, and for several changes
the right side is nonpositive. Taking \(E=\{o>v_*\}\) gives
\[
     O\ \ge\ \int(o-v_*)_+\,d\gamma_2
            =\int o\,d\gamma_2-\Lambda.                         \tag{BR2}
\]
This dominates (RC7) since \(v_*\le4T_r1_{\{A\ne T\}}+
2T_z1_{\{A\ne T\}}\). The gain has an exact interpretation
for the choice \(E=\mathbb R^2\). A sorted reference word
admits at most one position where a single change can make
the order opposite. In fact three distinct labels stay distinct
only if unchanged. For two distinct labels the repeated letter
can be changed to the missing letter in two places, and the two
orders have opposite signs. Thus with this selector the charge
after subtraction is the probability of actual opposite order
on triples with one change, less the probability of a predicted
opposite on triples with three changes. Two-change triples pay
exactly zero.

## Three simultaneous balanced comparisons

Choose a rotation of the reference with
\(\int c(T(x),A(x))\,d\gamma_2=0\) for the cyclic sign \(c\)
of (CY1). This works at **any** distance. The integral is
continuous in rotation and its rotational average vanishes.
Put \(m_i^+(x)=1_{\{T=i,A=i+1\}}\),
\(m_i^-(x)=1_{\{T=i+1,A=i\}}\), indices modulo three.
Write \(b_i=m_i^+-m_i^-\) to distinguish signed transfers from
the observation indicators \(m_j\) above. Balance makes the three
integrals of \(b_i\) equal, and the rotation makes each zero.

Let \(G_i=\{\ell_{i+1}>\ell_i\}\). Then \(1_{B_i}=1_{G_i}+b_i\)
is an ordinary indicator of mass \(1/2\). At the doubled angle
put
\[
 \begin{split}
 J_i&=\langle 1_{G_i},T_z1_{G_i}\rangle
                     -\langle 1_{B_i},T_z1_{B_i}\rangle\\
    &=\int g_z(|\ell_i-\ell_{i+1}|)|b_i|\,d\gamma_2
                     -\langle b_i,T_z b_i\rangle\ge0.            \tag{BR3}
 \end{split}
\]
The expansion uses the zero integral and the exact binary
posterior. Nonnegativity is the [two-set Gaussian inequality,
Mossel–Neeman, Theorem 1.1](https://arxiv.org/pdf/1210.4126)
applied with the same set twice at \(0<z<1\). These binary sets
encode the actual transfers, with no free masses or phases.

For \(d_i=e_{i+1}-e_i\) in the label space, use exactly the signed
kernel \(K\) of (RC3) and put
\[
 C_{\rm mix}=\sum_{i\ne j}\iint b_i(x)b_j(y)
     d_i^\top K(x,y)d_j\,d\gamma_2(x)d\gamma_2(y).                \tag{BR4}
\]
Since \(d_i^\top K d_i=-M_z\), equations (RC2)–(RC3), (BR1)
and (BR2) give
\[
 \boxed{
 D-R\ \ge\
 \sum_i J_i+\int s(x,A(x))\,d\gamma_2(x)
                      + C_{\rm mix}-\Lambda .}                   \tag{BR5}
\]
In detail, \(D-R=F+O\). Adding \(\int o\) to \(F\) replaces
its unary term by \(2l-u\). The three diagonal pair terms
complete the squares in (BR3). All remaining pair terms enter
(BR4). The right side in (BR5) is precisely (RC7) with \(v_*\)
in place of \(v\). In particular it inherits the relative
local lower bound in the rotation chosen in (RC1).

Thus a sufficient global step is to bound
\(\Lambda-C_{\rm mix}\) by the **combined** three binary deficits
and the two strips, in one such frame at every remaining
[minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests).
Then \(D\ge R>0\) by [zero-return rigidity](THREE_CELL_ANCHORED_ROTATION_TRIPLES.md#rigidity-of-a-zero-two-step-return),
contradicting \(D\le0\). No sign condition on either type of
interaction has been proved in general.

## Why a fixed fraction of the binary deficits cannot be reserved

For every \(\lambda>0\) there are balanced planar assignments
arbitrarily close to \(T\) in the zero-circulation frame above
and rates arbitrarily close to one such that
\[
                        D<\lambda\sum_i J_i.                    \tag{BR6}
\]
In particular a uniform estimate of \(D-R\) that leaves any
fixed positive fraction of the full binary deficits unused
fails in these frames. This tests the all-partition inequality.
It makes no assertion about maximizing assignments.

Take the first reference region \(x>k|y|\), \(k=1/\sqrt3\), and
split its complement by the sign of \(y\). Replace the first
threshold by
\[
             x>F(|y|),\qquad F(v)=kv+\epsilon b(v)-a(\epsilon)c(v).
\]
Here \(b,c\) are smooth nonnegative bumps on the closed half-line,
\(b(0)=1\), supported respectively in \([0,1]\) and \([2,3]\),
and \(c\) is nonzero. Keep the same sign split. For small
\(\epsilon>0\) choose \(a(\epsilon)=O(\epsilon)\) to keep
the first mass \(1/3\), using the implicit function theorem
since the derivative in \(a\) at zero is
\(2\int_0^\infty \phi(kv)c(v)\phi(v)\,dv>0\).
Reflection balances the other masses, cancels the circulation
and gives zero signed mass on each tag separately.

Write
\[
 {\cal L}(F)=\int_0^\infty
      \phi(v)\phi(F(v))\sqrt{1+F'(v)^2}\,dv,\qquad
 B=\int_0^\epsilon\phi(v)\phi(0)\,dv ,
 \quad \Delta{\cal L}={\cal L}(F)-{\cal L}(k\,\cdot).
\]
Gaussian perimeter counts each interface once. The three-cell
perimeter increment is \(2\Delta{\cal L}+B\), since the
horizontal ray now ends at \((\epsilon,0)\). For each of the
two nontrivial binary sets the boundary follows the new graph
on one side of the axis and the original full-line continuation
on the other side. There is also a horizontal segment of length
\(\epsilon\) between the ends. Their summed increment is
\(2\Delta{\cal L}+2B\). The first variation of \({\cal L}\) at
\(kv\) in direction \(g\) is
\(-k\phi(0)^2g(0)/\sqrt{1+k^2}\) by integration by parts.
Consequently
\[
       2\Delta{\cal L}+B=O(\epsilon^2),\qquad
       2\Delta{\cal L}+2B=\phi(0)^2\epsilon+O(\epsilon^2).
\]

For clarity, the small-angle limit used here follows directly
on these graphs. At angle \(\theta\) take initial point \((x,y)\)
and endpoint \((x',y')=(x,y)\cos\theta+(u,v)\sin\theta\) with
independent standard Gaussian coordinates. When \(y,y'\) are
on the same side of zero, crossing a side graph \(x=f(y)\)
amounts to \(x\) lying between \(f(y)\) and
\((f(y')-u\sin\theta)/\cos\theta\). Dividing the conditional
probability by \(\theta\) gives the limit
\(\phi(f(y))|v f'(y)-u|\). A multiple of
\(1+|u|+|v|+|y|\) dominates it by the slope bound and linear
growth. On opposite sides, \(y\) lies between zero and
\(-v\tan\theta\). Integrate in \(y\) first. After division by
\(\theta\), bounded convergence on the rescaled interval followed
by domination by a constant times \(|v|\) gives
\(\phi(0)|v|\) times the Gaussian mass in \(x\) where the
two limiting labels differ. These are exactly the horizontal
parts of the boundary. Averaging gives disagreement divided by
\(\theta\) tending to \(\sqrt{2/\pi}\) times perimeter.

For each fixed small \(\epsilon\) it follows that as \(t\to0\)
\[
 \frac{D}{t}\ \longrightarrow\sqrt{2/\pi}(2\Delta{\cal L}+B),
 \qquad
 \frac{\sum_i J_i}{t}\ \longrightarrow
                   \sqrt{2/\pi}(2\Delta{\cal L}+2B).
\]
For \(J_i\) the doubled angle cancels the factor one half
between binary disagreement and loss of single-set agreement.
Choose \(\epsilon\) first and then \(t\) to prove (BR6).
The omitted coupling has to allow for a single physical
junction where the separate binary descriptions charge two
horizontal segments.

## Finite controls

The [checker](check_three_cell_binary_return_split.py) enumerates
all 7,500 order, label and selector cases in (BR2). It includes
an optional scrambled Sobol test with \(2^{22}\) triples per
rate. Within radius \(h\) and angular distance \(<.2\) radians
of each reference ray, reassign to the spectator of that ray.
Keep the other labels. Cyclic symmetry preserves balance, and
reflection gives the frame used in (BR5).

The entries below are **numerical estimates**. The allowances
are the raw additive corrections to \(F\) with every change
selected, before maximizing over selectors. The earlier rule
is the one from (RC7). The sign of a very small estimate such
as the first earlier allowance is unresolved by this experiment.

| \(r\) | \(D\) | \(R\) | \(O\) | earlier allowance | (BR2) allowance |
|---:|---:|---:|---:|---:|---:|
| .899 | .009192 | .003660 | .004729 | -.000003 | .004360 |
| .950 | .005009 | .001770 | .002561 | .000167 | .002392 |
| .990 | .001085 | .000349 | .000547 | .000082 | .000515 |

The overlap reduction is pointwise. The experiment measures
its possible size. It supplies no upper bound for other
assignments or evidence of contact at any of the three rates.

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_binary_return_split.py --pilot
```
