# M03-B — Fast coupled n64 velocity campaign

Refs #4/#29/#55/#66/#68/#69/#70. The dense DCT campaign resolved the pressure-work blocker at n32. It reproduced identical physical results, but the n8/n16/n32 common-support velocity RMS differences were nearly flat; at n32 halving dt changed velocity by only 2.65–2.97% of the corresponding n16→n32 spatial difference. Isolated FFT at n64 agrees with the original residual gate. This campaign extends the same physical experiment, not the physical acceptance criteria.

## Matched cases

All use the original unit cube, exact cell-average lateral cosine initial field, adiabatic sealed walls, FCT, gravity 9.81, viscosity .01 m²/s, conductivity 8.616 W/(m K), and common dt=1/512 s. Full run: FFT n8/n16/n32/n64 and dense-DCT n32, 64 requested accepted steps each, t=.125 s, 320 total. Smoke: FFT n4/n8/n16 and dense-DCT n8, eight steps each at the same dt, t=.015625 s. The n8 full FFT control enables a common-support comparison with the previous campaign. The dense control is run first. A matched same-grid dense/FFT field difference above 1e-8 K or 1e-10 m/s RMS is rejected as implementation disagreement, not a physical convergence criterion.

Use the original per-step schedule, sealed mass/energy/mechanical/finite-field/temperature/CFL/divergence checks and conservative restriction. Each call advances one fixed step; preserve CG, dense and FFT pressure budgets and track the FFT work separately. Full-run series: n8/16/32 on n8 support and n16/32/64 on n8 and n16 support. Compare regional X/Y/Z wall-adjacent and interior RMS and consecutive signed difference cosines. No requirement to obtain a favorable ratio. Report all differences even if not monotone. n64 resolves the indicative diffusion length sqrt(nu*t) ~.03536 m with 2.26 cells; this scale alone is not proof of convergence.

## Evidence and bounds

Separate diagnostic workflow, standard runner, maximum 45 minutes for this campaign only; all solver limits remain unchanged. Print checked-step progress every eight steps including sampled resident memory, preserve JSON/CSV provenance and final outcomes, and write a failure artifact when a recoverable exception occurs. An OOM or hard timeout can prevent file writing; the streamed logs remain evidence. Report matched checked-step wall time (excludes initialization, runner-specific) and peak sampled RSS, not hardware-independent speed or true memory peak. Do not retry with a relaxed physical tolerance, changed heap/work caps, coarser mesh or partial duration if it fails. Diagnose actual failing operator, allocation, or cost separately.

The outcome remains diagnostic-only. A successful campaign is not sufficient to assert full spatial convergence, validated household airflow, or permission to implement open boundaries. Further n64 temporal sensitivity or independent forced-transient reference may be needed. No changes to historical experiment APIs, output shapes or solver defaults.
