# An antipodal partition constraint on the .920 low positive ray

Let \(f=(1_{A_1},1_{A_2},1_{A_3})\) be an ordinary balanced planar
partition. Let \(P_{\le N}\) be the Hermite projection through degree
\(N\) and \(R_m\) the radial projection in degree \(m\). All squared
norms sum over the three labels. Take the exact balanced consecutive
arcs \(g\) in the [rational packet](three_cell_d900_antipodal_energy_0920.json).
For every \(r\in[.9199,.9201]\), a partition with the finite
moments
\[
  \|P_{\le5}(f-g)\|_2\le .004,\qquad
  \left(\sum_{m=6}^{256}\|R_m(f-g)\|_2^2\right)^{1/2}\le .012
  \tag{PE1}
\]
has \(S_r(f)<S_r(T)\). The head conditions permit a common rotation
of \(f\). The first two D900 pairs of \(g\) are
enclosed near \((.218,.110)\) and \((.10117027,.05136802)\), in the
low positive ray's physical rectangle and second-head inequalities.
Membership in other width-only comparisons is a separate question.

At the exact reference \(r=.920\), there is a formal coefficient
completion with the simplex energy, the full radial field of \(g\),
the exact labelled Parseval Gram, and both equations
[MP1](GAUSSIAN_MEASURE_PRESERVING_HERMITE_VARIATIONS.md).
The completion satisfies these equations on the same formal Hermite
coefficients. The partition constraint below excludes it and every
other ordinary realization of that head with energy at least the
simplex value.

## Antipodal distances and the energy budget

Let \(N\) be odd and \(M>N\) be even. In the energy calculation, fix
the full degree-\(N\) head \(H=P_{\le N}f\) and the radial
coefficients at degrees \(N+1,\ldots,M\). Denote by \(E\) the mass of
the remaining spectrum, and by \(Q\) the energy of the fixed
coefficients. In full notation these are the quantities in
[ET2](THREE_CELL_D900_ENERGY_TRANSPORT_TEST.md#high-energy-constrains-the-adjacent-degree-transport-tail).
The available weight is at most \(r^{N+1}\) on the unknown block.
Its odd part uses degrees at least \(N+2\), so
\[
 Q+r^{N+1}E-S_r(f)
 \ge r^{N+1}(1-r)\|P_{>N}^{\rm odd}f\|_2^2.
 \tag{PE2}
\]
This sign is independent of the unknown even part in degree \(N+1\).

Write \(V=\{0\}\cup\{(e_i-e_j)/2:i\ne j\}\) for the actual
antipodal difference palette. The odd part
\(f^{\rm odd}(x)=(f(x)-f(-x))/2\) belongs to \(V\) almost everywhere.
In particular
\[
 \|P^{\rm odd}_{>N}f\|_2
 \ge \|\operatorname{dist}(P^{\rm odd}_{\le N}g,V)\|_2
       -\|P_{\le N}(f-g)\|_2.
 \tag{PE3}
\]
The bound follows from orthogonal decomposition and the triangle
inequality, using the pointwise distance to the finite palette.
It uses only the measured odd polynomial and introduces no unknown
coefficients in the leading omitted even block.

For use near the exact reference, write
\[
 \Delta_r(f)=Q+r^{N+1}E-S_r(T)
   =r^{N+1}-S_r(T)
      +\langle H,(T_r-r^{N+1})H\rangle
      +\sum_{m=N+1}^M(r^m-r^{N+1})\|R_m f\|_2^2 .
\]
Under head radius \(\eta\) and radial radius \(\zeta\) from \(g\),
bound its increase over \(\Delta_r(g)\) by
\[
 2\|(T_r-r^{N+1})P_{1,\ldots,N}g\|_2\,\eta
  +(r-r^{N+1})\eta^2
  +2\left(\sum_{m=N+1}^M(r^m-r^{N+1})^2\|R_m g\|_2^2\right)^{1/2}
        \zeta .
 \tag{PE4}
\]
The constant head is fixed by balance. The radial quadratic remainder
is nonpositive, including the zero coefficient at \(m=N+1\).

## Directed palette lower bound

The checker evaluates the odd Hermite polynomial in polar
coordinates \(u=|x|/\sqrt2\) and angle measured in turns.
For each positive odd harmonic \(\ell\), its complex radial
coefficient is a polynomial in \(u\) of the form
\(u^\ell\sum_j c_{\ell,j}u^{2j}\). The coefficients are obtained by
expanding the associated Laguerre polynomials in the
[directed Hermite basis](THREE_CELL_D900_TRANSPORT_WINNER_TUBE_0920.md).
The real odd polynomial is twice the real part of the sum of the
positive harmonics.

The cubature uses 96 equal \(u\)-panels on \([0,3]\) and 144 equal
angle intervals. At each center it computes a lower bound for
\[
 \operatorname{dist}(v,V)^2
    = |v|^2-\max(0,\max_i v_i-\min_i v_i-1/2).
\]
Interval evaluation of the radial polynomials and their
derivatives bounds the variation on a polar rectangle.
Subtract this variation from the lower distance at the center
and take the positive part. Squaring then gives a pointwise lower
bound on the rectangle. Its exact Gaussian mass is the difference
of the two exponential radial weights divided by 144. The omitted
exterior contribution is nonnegative.

The resulting squared palette distance is above \(.06300249\).
In (PE1), (PE3) gives required odd omitted mass greater than
\(.061010\). The upper bound from (PE2) and (PE4) for a partition
of at least simplex energy is \(.054841\) throughout the rate
interval. The directed difference exceeds \(.006169\).

## A formal completion preserving MP1

Retain the entire radial field of \(g\), its degree-5 head, and its
full labelled Parseval matrix. The latter requires an omitted
angular Gram \(K\), obtained by subtracting the fixed terms from
\(I_3/3\). As the exact reference is an ordinary partition, \(K\)
is positive semidefinite, has label sum zero, and has rank at most
two. Regard it as a matrix on the centered label plane. Place
\(\lambda K\) in angular degree 6 and \((1-\lambda)K\) in angular
degree 8. This preserves the matrix of label inner products. Their
weights at \(r=.920\) are \(r^6\) and \(r^8\).
The energy with all the missing mass put in degree 6 exceeds the
simplex value by more than \(4.9\cdot10^{-6}\). Allocating it all to
degree 8 instead gives deficit greater than \(.023\). The
checker encloses the radial contribution beyond degree 256 by
its weighted Parseval tail. It obtains the unique
\(\lambda\in(0,1)\) with energy exactly equal to the simplex value.

All missing angular blocks are even. The only possible change
in MP1 occurs where degree 5 meets degree 6. Write \(G G^{\mathsf T}
=\lambda K\) for the Cholesky factor \(\lambda K\) in
the centered label plane, returned to the three label coordinates.
The formal angular coefficients at degree 6 are \(XG^{\mathsf T}\),
where \(X\) is a real \(6\times2\) matrix in the angular target
space. They have the required Gram
precisely when \(X^{\mathsf T}X=I_2\).
The two first-variation equations are linear equations
\[
             \langle X,F_j\rangle_{\rm F}=b_j,\qquad j=1,2 .
\]
Here \(F_j=(A_{5,e_j}P_5 g)_{\rm ang}G\), and \(b_j\) is
the negative known adjacent-degree contribution divided by
\((1-r)r^5\). The known term includes the radial part of degree 6.

The checker solves these two equations in the span of \(F_1,F_2\),
using their positive Gram matrix, to give the minimum-norm solution
\(X_0\). Its squared operator norm is below \(.611\).
Add \(Y\) with column Gram \(I_2-X_0^{\mathsf T}X_0\), supported in
the spatial orthogonal complement of all columns of \(F_1,F_2\).
The complement has dimension at least two, so this is possible.
It preserves the two equations and makes the columns of \(X=X_0+Y\)
orthonormal. The degree-8 angular factor can be chosen independently.
Thus the formal completion obeys both first-variation equations,
the energy target, and the same measured coefficients and Parseval
matrix. Equation (PE3) is the added restriction from actual labels.

    .venv/bin/python -Bu research/plurality-stability/check_three_cell_d900_antipodal_energy_0920.py

[Directed replay](check_three_cell_d900_antipodal_energy_0920.py).
