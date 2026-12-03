# M03-B — Cavity refinement campaign, phase 1

Refs #4/#29/#17 and #42. The first 64-cell result (PR #42, CI 47097830498, artifact 15714421553, t*=1, dt*=1/256) passed numerical invariants and the steady screening but not the proposed accuracy targets: Nu_cold=1.222965992 (+14.2959%), u_max=3.637044921 (+2.6382%), v_max=.087207924 (-49.6810%), w_max=3.738009441 (+5.4538%). No solver modification is authorized by this evidence alone.

## Controlled matrix

At Ra=1000, Pr=.71, use the same physical parameters, initial/boundary conditions and solver as #42.

| n per axis | steps per diffusion time | horizon t* | purpose |
| --- | --- | --- | --- |
| 4 | 256 | 1 | repeat coarse baseline at identical campaign SHA |
| 4 | 512 | 1 | temporal refinement |
| 4 | 1024 | 1 | temporal refinement and common requested dt |
| 8 | 1024 | 1 | spatial comparison at common requested dt |
| 8 | 2048 | 1 | temporal refinement at finer mesh |
| 16 | 4096 | 1/8 | transient pilot; runtime, work and stability only |

Compare the first three rows at fixed n=4 and the next two at fixed n=8; use identical requested dt*=1/1024 for the n4/n8 spatial comparison. Confirm accepted substeps match requested partitions (otherwise report the actual schedule and do not call it a matched-step comparison). Require both final runs to pass the existing approximate-steady screening for steady differences. Report signed relative discrepancy to each published reference and absolute changes in Nu and native positive velocity maxima. Do not infer formal spatial order from two grids or infer full-field convergence from scalar maxima. The n16 pilot is explicitly not a steady validation case: estimate full-run cost from the measured wall time with caveats; proceed to n16 4096/8192 horizon 1 only after assessing budget and recorded diagnostics. A fixed-time transient comparison is a separate measurement, not a steady comparison.

The dedicated read-only GitHub Actions workflow runs the six cases independently, with 18-minute job limits, at most three parallel jobs, fail-fast disabled and CSV/JSON artifacts even when other jobs fail. It runs only for cavity-related PR changes or explicit workflow dispatch, not every main push. Routine CI retains the original inexpensive n4 run. No new dependencies, no relaxed tolerances and no modified physical coefficients.

Before final acceptance, obtain a third adequately resolved steady grid and independent time-step checks, verify the original reference table images (source-text values currently provisional for final acceptance), and document unresolved discretization or runtime limitations. Do not introduce openings before #29 criteria are satisfied.
