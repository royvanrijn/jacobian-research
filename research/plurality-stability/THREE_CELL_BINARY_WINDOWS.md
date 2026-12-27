# A binary window inside a three-label section

The [DPC2 threshold estimate](THREE_CELL_DOUBLE_PROJECTION.md#a-threshold-from-a-single-section)
works on the **first** recut, even if a third label occurs
farther out on the same sections. The two outer indicators
coincide inside the window after complementing one. The two
opposite shifts in the width calibration then cancel the signed
center displacement. Large normal displacements can be dropped
exactly.

## BCW1. Localizing the two-section excess

Use any outgoing ray frame of any measurable compact
modification of the regular planar tripod. Write \(s\) for the
coordinate along the ray, \(x\) for the normal coordinate,
\(J\) for the ordered relative Gaussian cut at unit noise,
\(\phi\) for the standard normal density and \(f=\phi(0)\).
Use the two descending indicators \(A\) and \(1-B\) of
[RSO3 (7a)](THREE_CELL_RADIAL_SORTING.md#sorting-all-fibers-with-one-width-correction).
Thus \(A,B\) are the two outer labels.

Fix \(w>0\). On any measurable set \(S\) of sections assume
that, up to null sets,

* \(A=1-B\) on \([-3w,3w]\),
* both descending indicators equal \(1_{x<0}\) on \(w<|x|\le3w\).

Extend their common restriction on \([-w,w]\) by \(1_{x<0}\)
on its complement. Write \(a_s\) for this binary section.
With
\[
 D_h(s,t)=\int |a_s(x)-a_t(x+h)|\,dx,\qquad
 W(s,t)=2\left(\int\phi(h)D_h(s,t)\,dh-2f\right),
\]
we have
\[
  \int_{\substack{s,t\in S\\s>t}}\phi(s-t) W(s,t)\,ds\,dt
           \le J .                                               \tag{1}
\]
The same conclusion holds for any measurable subset of these
ordered pairs. The sections outside the windows need no
agreement with one another or with the tripod.

Indeed, at \(s>t\), RSO3 gives two nonnegative pointwise
residues for the actual descending indicators \(P=A,1-B\).
They are
\[
 |P_s(x)-P_t(x+h)|-
        \operatorname{sgn}(h\pm b)(P_s(x)-P_t(x+h)),
\]
using one sign per indicator and a common shift magnitude
\(|b|\) determined by the two full widths. Their sum integrated
against \(\phi(s-t)\phi(h)\) and ordinary \(dx\,dh\,ds\,dt\)
is at most \(J\). In particular we may keep just
\(|h|\le2w,\ |x|,|x+h|\le3w\).
At these lags the corresponding differences for the extensions
vanish when either endpoint is outside the window. Thus the
restricted sum integrated in \(x\) is exactly
\[
  2D_h(s,t)-[\operatorname{sgn}(h+b)+\operatorname{sgn}(h-b)]
                          (h+\widehat c_s-\widehat c_t),
\]
where \(\widehat c_s=\int(a_s-1_{x<0})dx\).
The bracket is odd and has magnitude at most two. Against
\(\phi(h)\) on that symmetric range the result is therefore
at least the integral of \(2(D_h-|h|)\).

For \(h>2w\) the extensions satisfy \(a_s(x)\ge a_t(x+h)\)
everywhere almost surely, and the inequality reverses for
\(h<-2w\). Consequently \(D_h-|h|\) on the discarded lags
is exactly \(\operatorname{sgn}(h)(\widehat c_s-\widehat c_t)\).
Its integral vanishes, proving (1). In particular this argument
never bounds a third-label tail by its total mass. Nonnegativity
of \(W\) follows by integrating the absolute signed difference.

## BCW2. Replacing the first three-label selection

Use row 1 of [DPC2](THREE_CELL_DOUBLE_PROJECTION.md#geometry-and-simultaneous-verification)
after the first offset bound, with \(21800\le H\le35000\),
\(q=1.111,\ l=.55,\ u=.798\), and \(E=\sqrt{J/H}\le.0121\).
We obtain three simultaneous cuts with the same motion and
slope guarantees there, and
\[
                   4.04 I'_+\le422 E^2 .                        \tag{2}
\]
Here \(I'_+\) denotes the new positive mixed integral through
displacement 11. The case \(J=0\) uses exact rigidity as in DPC2.

In each frame take \(S=[lH-11,uH+11]\) and \(w=.086H\).
The rectangle through \(3w\) lies within the observation disk:
\[
    \sqrt{(.798+11/H)^2+(.258)^2}+.10<.96 .
\]
The spectator sector is in the backward half-plane and the two
other sectors are on opposite sides of the normal coordinate
zero. By DPC2 sector exclusion, BCW1 applies. On all observed
flat crossings the actual labels are given by the extensions,
including beyond the window by the same exclusion.

By (1) use the
[TSA3 inversion estimate](THREE_CELL_TWO_SIDED_ANCHORS.md#selection-costs)
on these extensions. Both lag directions through three are
available. Thus for \(\widehat\delta_s\) the error from the
mass-matching halfline of \(a_s\),
\(\int_{lH}^{uH}\min(\widehat\delta_s,1)^2ds\le3J\).
Take \(\widehat\delta_s\le\min(.15,24E)\), losing at most
\((3/24^2+134E^2)H\). The threshold \(\lambda_s\) of DPC2 (2)
satisfies \(|\lambda_s-\widehat c_s|\le12.1E\).

To pin it from the right, keep the full-section center
\(c_s\) and errors \(\delta_i(s)\) for the two descending
indicators. Require both errors at most \(65E<1\). This
loses at most \(20H/65^2\) by RSO3 (7a). Both mass-matching
thresholds lie in \([-3w,3w]\), since outside that window
an entire interval of length \(2w>1\) would be wrong.
For either indicator the signed mismatch from its matching
step inside the window has magnitude at most \(\delta_i/2\),
since the positive and negative errors on the whole line
are equal. Inside the window this signed mismatch equals
\(\widehat c_s\) minus the matching threshold. Averaging the
two estimates gives \(|c_s-\widehat c_s|\le32.5E\).
Thus the first right pin of DPC2, excluding another \(.001H\),
gives \(|\lambda_s|\le CEH\), with
\[
 C=4.68\sqrt{q-l}+17.3E+
               (\sqrt{6250}+10000E+45)/H.
\]
We have \(C/l<7,\ 1.46CE<.067\). These suffice for DPC2
slope and motion with the new intercepts.

The retained length is at least \(DH\), with
\[
 D=u-l-.001-20/65^2-3/24^2-134E^2>.217 .
\]
Use (1) in both directions and [DPC2 (3)](THREE_CELL_DOUBLE_PROJECTION.md#a-threshold-from-a-single-section)
against each retained threshold. With the slope contribution
\(14fE<5.6E\), the selection argument of DPC2 (5) now gives
averaged mismatch at most
\[
       E\left(\sqrt{7/D}+5.6+7E/D\right)<11.8E .
\]
All three choices are independent since the slope bound is
uniform. The [flat crossing product](THREE_CELL_TRANSVERSE_REFITTING.md#contraction)
gives (2) by \(3.03(11.8)^2<422\).

## Effect on the comparison

Across the 132 original radius intervals the previous first
selection coefficient in DPC2 (6) reaches more than 47 at the
upper root used by that check. The new uniform coefficient
is below 11.8. This replaces only the first mixed cost in the
recursion. All later upper tests may still use the original
larger allowance. The area term in DPC2 (7) persists even
at zero mixed cost, so (2) alone gives no new unrestricted
interval.

Run the [scalar checks](check_three_cell_binary_windows.py)
and the [DPC margins](check_three_cell_double_projection.py)
with assertions enabled and python-flint installed.

    python3 check_three_cell_binary_windows.py
    python3 check_three_cell_double_projection.py
