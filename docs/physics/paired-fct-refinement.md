# M03-B — Paired scalar-advection cavity refinement

Refs #4/#29/#17, #47 and #52. The first paired steady-screening result at Ra=1000, Pr=.71, n=4, dt*=1/256, t*=1 gave conservative Nu 1.2229659921525695 (donor-cell) vs 1.131243053064594 (FCT), relative error +14.30% vs +5.72%. Native positive velocity maxima errors u +2.64% vs +6.25%, v -49.68% vs -43.48%, w +5.45% vs +8.82%. Thus thermal accuracy improved but velocity accuracy did not improve uniformly. Both accepted 256 of 256 requested steps, zero mass exchange; absolute relative energy residuals below 4e-16. Observed .678/.780 s on one runner, not a robust performance result. CI 47285038926; donor regression 47285038920 all six jobs green. Default remains donor-cell.

## Predeclared matrix

Each row runs both schemes on the same runner, code SHA, Node version, Ra, Pr, geometry, initial state, wall laws, requested dt and physical horizon, in separate Node processes. Keep independent original CSV/JSON artifacts plus a paired summary. The order is donor then FCT; measured time ratio is indicative only (single measurement, order and runner load can bias it). No changes to the existing cavity runner, coefficients, discretization or acceptance tolerances.

| n per axis | steps per diffusion time | horizon t* | purpose |
| --- | --- | --- | --- |
| 4 | 1024 | 1 | refined coarse comparison |
| 8 | 1024 | 1 | common-dt spatial comparison with n4 |
| 8 | 2048 | 1 | fixed-mesh temporal sensitivity |
| 8 | 4096 | 1/8 | matched transient reference for n16 |
| 16 | 4096 | 1/8 | bounded finer transient pilot |

Both schemes must pass all existing runner checks; summary checks equal configuration except scheme, physical coefficients except scheme, reference, execution provenance, sampled time grid, correct methods, finite metrics, and exact requested/accepted partitions with no rejected attempts before marking matched-step. Require both existing steady screenings and a full diffusion-time horizon before quoting steady reference error changes. Otherwise report fixed-time differences without presenting the steady reference discrepancy as accuracy. Preserve negative or positive changes; no threshold tuned to make FCT win. Report Nu, native u/v/w maxima, signed and absolute reference errors where eligible, elapsed time, relative heat residual, wall-normal mass flow, pressure work and final limiter activity. The donor-cell mixing diagnostic on FCT states remains reference-only, never an actual FCT dissipation.

The new workflow is independent of the existing donor-only regression matrix; runs for changes to its own workflow/summary/contract or explicit dispatch. Five paired jobs, at most three parallel, 18-minute job bound, read-only permissions, artifact retention seven days. Do not start a full n16 steady FCT job before examining pilot cost and selecting a bounded budget. This is a comparison of scalar observables, not full-field convergence or quantitative physical validation. Do not promote FCT, change default, or introduce open boundaries solely from these results.
