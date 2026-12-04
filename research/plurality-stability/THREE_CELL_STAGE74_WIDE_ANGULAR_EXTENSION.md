# Stage-74 endpoint comparison through amplitude 21/250

At \(\rho=197/250\), the strict adjusted endpoint comparison on
the actual stage-74 state excludes the additional closed amplitude
strip \(2/25\le A_{74}\le21/250\). The penalty \(D_{\rm wide}\) is
the original fixed band-wide stage-74 wide-cube penalty. Together
with the prior stage-74 and modal-transfer certificates, this
excludes all nonconstant adverse profiles for \(X-D_*\) with
\(A_{74}\le21/250\), where \(D_*=\max(D_{66},D_{\rm wide})\).
The larger-amplitude branch still enters the right endpoint.

[Stage-74 wide angular comparison and fixture](THREE_CELL_STAGE74_WIDE_ANGULAR_TERMINAL.md)
· [Modal transfer and the preceding coverage](THREE_CELL_STAGE74_MODAL_TRANSFER.md)

## Directed replay

The proof uses the same clipped scalar and common-good angular
minorants as the stage-74 comparison. The raw-ratio intervals are
its 16 consecutive closed intervals from zero through \(71/40\).
The checker lists the new rational modal, balance and raw prices
in the order of those intervals. All are tested over the same
amplitude strip \([2/25,21/250]\). The scalar quadrature uses
8000 panels except in raw interval \([47/50,423/400]\),
where it uses 22000 panels. The directed normalized margin is
greater than \(1/5000\) on every row.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_stage74_wide_angular_extension.py

The checker validates the wide-cube proof pins and the existing
stage-74 fixture digest. It replays the extended strip on that
fixed fixture. The cited stage-74 checker supplies the upstream
live reconstruction command.

[Directed extension checker](check_three_cell_stage74_wide_angular_extension.py)
