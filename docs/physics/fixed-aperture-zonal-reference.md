# Fixed exterior aperture: independent well-mixed comparison

Refs #4, #63 and [coupled campaign #88](https://github.com/Jonamarti/thermoFlow/pull/88).
Diagnostic only. This does not change or validate a solver, a physical discharge
coefficient, an acceptance tolerance, or a dynamic opening.

## Assumptions and reduction

Use the [fixed aperture reference geometry](fixed-aperture-refinement.md):
room volume 4 m³; vertical clear width 0.5 m, height 1 m; reservoir fixed at
300 K; initial room at 305 K; insulated walls, no wind. The reference
g = 10 m/s², beta = 0.01/K, density = 1.2 kg/m³ and cv = 718 J/(kg K) are
the numerical experiment inputs, not a calibrated model of air in a house.

For a centered neutral plane, constant density anomaly and the same discharge
coefficient Cd on both halves, the hydrostatic pressure perturbation divided
by density is g beta D z, with signed contrast D = T_room − T_out and z measured
upward from the neutral plane. Integrating the magnitude of the orifice law
over each half gives equal directional exchanges Q = k sqrt(|D|), with
k = (2/3) Cd B sqrt(2 g beta) (H/2)^(3/2). Reversing D reverses both directions;
with D = 0 there is no exchange. This reference presumes quasisteady flow at
each instant, including the initial time. The coupled model instead starts
at rest. Do not equate their initial or transient momentum assumptions.

Only the outgoing well-mixed air differs in temperature from the reservoir.
In the mixed box, V dD/dt = −Q D, giving
D(t) = D(0) / [1 + k t sqrt(|D(0)|)/(2 V)]².
An independent midpoint integration by height and a separate RK4 integration
check these analytic expressions in the unit test. The heat ledger is
density × cv × V × [T_room(t) − T_room(0)].

## Recovered endpoint comparison (0.5 s)

The six final CFD rows come from the structured summary line in
[run 47556453384, job 145787760897](https://github.com/Jonamarti/thermoFlow/actions/runs/47556453384/job/145787760897),
head 256ac396c49ad586785eba2fabb558985712a343. The original seven-day artifact
15948037525 is not available; the log did not publish the intermediate
per-case mean temperatures and gross volumes. Only the six final observations
are transcribed in the fixture. The experiment was not rerun.

| h (m) | dt (s) | CFD gross inflow (m³) | CFD mean (K) | CFD mean minus same-volume reference (K) |
| ---: | ---: | ---: | ---: | ---: |
| 0.5 | 1/64 | 0.008471740 | 304.98941554 | −0.00000599 |
| 0.5 | 1/128 | 0.008319373 | 304.98960594 | −0.00000565 |
| 0.25 | 1/64 | 0.010115961 | 304.98736207 | −0.00000896 |
| 0.25 | 1/128 | 0.009921592 | 304.98760492 | −0.00000846 |
| 0.125 | 1/64 | 0.010112111 | 304.98736575 | −0.00001007 |
| 0.125 | 1/128 | 0.009912701 | 304.98761491 | −0.00000955 |

The independent zonal reference, before conditioning, gives cumulative
inflow 0.0294087 / 0.0352774 / 0.0587096 m³ and mean 304.963374 / 304.956097 /
304.927149 K for hypothetical Cd = 0.5 / 0.6 / 1. These values are sensitivity
samples, not a justified confidence interval or a calibration. The gross
volumes are 2.97 / 3.56 / 5.92 times the finest observed CFD cumulative inflow.

A separate conditional question uses the **observed** cumulative inflow G:
the mixed-box relation is D = D(0) exp(−G/V), independently of the shape or
amplitude of Q(t). The residuals in the table are small compared with the
unconditioned comparison. That separates the estimated air exchange from heat
transport at matched gross exchange for this specific short fixture and does
not validate the flow, its height profile, or the spatial field. Computing
mean temperature from the archived heat ledger gives agreement within
9.16×10⁻¹⁰ J after conversion back to room energy, consistent with subtraction
of two absolute temperatures and archive precision.

Still required: a source-grounded reference and uncertainty budget for actual
discharge, finer verification where the original study reported temporal
contamination, and evidence over a suitable time window. Keep #4 and #63
open; do not lower existing acceptance criteria or use a tuned Cd.
