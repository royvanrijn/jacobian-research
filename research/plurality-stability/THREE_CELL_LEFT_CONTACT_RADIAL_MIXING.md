# Higher-rate radial mixing at a first contact

Let \(A\) be a balanced ordinary planar partition, and suppose at
some \(r\in[22/25,9/10]\) it has simplex value and its correlation
slope is at least the simplex slope:
\[
 S_r(A)=S_r(T),\qquad S'_r(A)\ge S'_r(T).
\]
These are the slope conditions at a first boundary of a failure
interval.
Write \(p(t)\) for the circular widths of \(A\). For standard
planar \(s\)-correlated Gaussian points \(Y,Y'\), put
\[
  W_s(p)=\tfrac12\mathbb E\sum_i
                  |p_i(|Y|)-p_i(|Y'|)|.
\]
Every such contact satisfies
\[
                   W_{999/1000}(p)<.1098.                     \tag{LMC1}
\]
This test rules out an explicit family of exactly balanced widths
in \([1/4,5/12]\) throughout the whole correlation band. The
family passes the one-step width tests on \([0,9/10]\), the
two-step width test, and every same-rate independent-endpoint
path inequality (IP1) in the band.

## Uniform spectral extrapolation

Let \(F_r(U)=S_r(U)-1/3\), and use the nonnegative Hermite
weights \(W_j(U)\). For \(s\ge r\), \(t=s/r\), and any integer
\(k\ge1\),
\[
 t^j\ge t^k+(j-k)(t^{k+1}-t^k)\qquad(j\ge1).
\]
The two consecutive integer points of the exponential define a
supporting affine function on the discrete set of degrees.
Multiplying by \(r^jW_j(A)\) and summing gives
\[
 F_s(A)\ge
       t^k F_r(A)+(t^{k+1}-t^k)
                             [r F'_r(A)-kF_r(A)].
\]
At a left contact replace the quantities on the right by their
simplex values. The slope coefficient is nonnegative. Put
\(G(r)=F_r(T)/r^k\). Then the resulting condition is
\[
       F_s(A)\ge J_r^k(s)
       :=s^k[G(r)+(s-r)G'(r)].                               \tag{LMC2}
\]
For \(r\le s\), this lower bound is nondecreasing in \(r\).
Indeed the derivative is \(s^k(s-r)G''(r)\), and \(G''(r)\ge0\)
termwise by the Hermite expansion because each integer exponent
\(j-k\) has \((j-k)(j-k-1)\ge0\).
Thus the single evaluation
\[
   \frac23-J_{22/25}^{\,1}(999/1000)
               =0.1097235577869400\ldots
\]
is an upper bound for \(1-S_{999/1000}(A)\) throughout the stated
band. This evaluation uses the exact simplex formula (D0). Common
rotation invariance conditional on both radii bounds the conditional
label disagreement from below by half the label-width \(L^1\)
difference. This proves (LMC1).
The bound at the probe rate uses the contact data at \(r\).

For a Gaussian path with independent endpoints, let \(s_a\) be
the correlation of adjacent observations \(a-1,a\).
When all \(s_a\ge r\), summing the individual bounds (LMC2) gives
an upper bound on the same path-disagreement budget that appears
in (IP1), even for unequal step rates. For example, on an equal
angular quarter-circle path with four steps at
\(s=\cos(\pi/8)\), at \(r=9/10\) the resulting excess budget
\[
            4[2/3-J_r^2(s)]-2/3
\]
is \(0.070112\ldots\), while four equal-\(r\) edges give
\(0.170060\ldots\).
Both calculations use only the extrapolated bounds from the contact.

## A balanced three-type separation

Use the radial uniform quantile \(v=1-e^{-t^2/2}\).
Let the width vector be the cyclic permutation of
\((5/12,1/3,1/4)\) indexed by
\(\lfloor3\{nv\}\rfloor\), where \(n\ge10^8\) is any integer.
The three types have Gaussian measures exactly \(1/3\),
and their average width vector is \((1/3,1/3,1/3)\).
For independent uniform types the half \(L^1\) width difference
is \(1/6\) for distinct types and zero otherwise. Its mean is \(1/9\).

Apply the pair version of (IP3) with the three equal subintervals
of a mesh cell in place of its two halves. For any one of the
three types, the primitive of its centered indicator is zero
at mesh endpoints and has absolute value at most \(1/(4n)\).
The last-cell error in expectation is at most \(1/(2n)\)
because the unconditional quantile is uniform and the integral
of the absolute centered indicator over a full cell is
\(4/(9n)\). Therefore each type probability has the
same expected absolute error bound
\[
  E_n(\tau^2)=
   \frac{2\log n+2\sqrt{2\log n}}{4n\tau^2}+\frac1{2n},
\]
where \(\tau^2=1-s\) for an \(s\)-correlated pair represented
as a shared common Gaussian plus independent residual Gaussians.
Conditional on that common Gaussian, the two types can be
coupled to independent uniform types. Their total variation
error is at most \(3E_n(\tau^2)\), since a single type
requires one half of the sum of its three probability errors.
It follows that
\[
                 |W_s(p)-1/9|\le \tfrac12 E_n(1-s).
\]
Here the range of the half \(L^1\) width difference is \(1/6\).
For \(s=999/1000\) the checker bounds the gap above (LMC1)'s
unrounded upper bound by more than \(13/10000\).
Thus all the profiles are excluded at every left contact in
the entire band.

For \(0\le s\le9/10\) the same coupling yields
\(W_s(p)\le1/9+10^{-6}<N_{9/10}(T)\le N_s(T)\).
The two-step marginal width lower bound is identically zero:
every individual width is at most \(5/12\), while the sum of
two individual endpoint widths is at least \(1/2\) and at most
\(5/6\).
For (IP1) at \(r\in[22/25,9/10]\), its admissible path lengths
satisfy \(q\ge4\). Along any path, \(V_i\le q/6\) and
\(C_i\ge1/2\), so
\((V_i-C_i)_+\le (1-3/q)V_i\).
The old left side is at most
\((q-3)(1/9+10^{-6}) < qN_r(T)-2/3\) for every \(q\ge4\).
The strict inequality follows from \(N_{9/10}(T)>.209\),
with the smallest margin in this bound at \(q=4\).

The extrapolated test limits fast radial oscillations in actual
left-contact candidates. It leaves slowly varying width profiles,
including smooth low radial modes, outside this explicit exclusion.

## Directed replay

Run the following command from the repository root.

```sh
.venv/bin/python -B research/plurality-stability/check_three_cell_left_contact_radial_mixing.py
```

The checker uses 128-bit Arb ball arithmetic for the simplex
value and derivative, the high-rate separation margin, and the
bounds used to verify that the example passes the earlier tests.
The analytic comparison is (LMC2).
