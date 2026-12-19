# M03-C — Aligned multi-aperture comparison support

Refs #88/#90/#105/#106. This first increment generalizes the verified single-window restriction only; it is independent of the pending plural clock. Reuse cell-volume and coincident staggered normal face-area averaging. Require identical building/room geometry, equal canonical active opening IDs and physical orientation, nested integer ratios and exact alignment of every aperture rectangle. Check the owner ID as well as solid/interior/open classification for every sampled face. Return owned Float64 arrays. Preserve the singular arithmetic, no change to physical or numerical tolerances.

For a uniform rectangular mesh, T_coarse is the arithmetic mean of the nested fine cell averages and u_coarse the arithmetic mean of fine normal-face values on the coincident coarse plane. These preserve integrated temperature and signed flux on each aligned opening. **Gross inflow/outflow are not conserved under spatial restriction**: opposite signed fine subfaces can cancel, so gross rates and thermal powers must be evaluated on native faces, before restriction. The common-support velocity RMS is a sampled comparison, not a proof of full-field convergence. Do not mix openings with equal areas but different IDs or active masks.

Four tests: a 2 x 1 x 2 m room with low-x, two touching high-x and adjacent low-y apertures (each .5 x .5 m), nested h=.5/.25/.125 m, manufactured linear fields and independent analytic per-opening signed flux and total temperature integral; opposite fine subface cancellation illustrating why native gross reports are mandatory; mismatched active masks, nonnested grids and invalid fields; exact singular parity.

Campaign (#109, depends on #108): use the same common-support convention as #88 for a warm opposite-height pair of .5 x .5 m apertures (low-x sill 0, high-x sill 1.5 m, both y offset 0). Full matrix h=.5/.25/.125, dt=1/64 and 1/128 s, duration .5 s with matched observations at 0,.125,.25,.375,.5 s; start with the existing enhanced numerical-reference transport coefficients and 305/300 K initial/reservoir values. Reject any hidden subdivision, record native per-opening gross/net and height-resolved exchange, cumulative ledgers and residual/work budgets. Compare both spatial pairs on common coarse support, fine pair on middle support, each temporal pair on common and native support. Report finite difference ratios and temporal contamination; null for zero denominator; no presupposed convergence order. Review full campaign artifacts before any mesh-adequacy or real-world accuracy claim. Add separate equal-area A/B geometry and external physical benchmark only after numerical evidence.

The campaign shares the singular experiment's fixed-step driver and comparison schedule. Native per-opening height profiles and signed/gross instantaneous volume rates are checked against the accepted pressure projection, alongside the cumulative per-opening volume, mass and signed/gross absolute-temperature heat ledgers. Every sample preserves both global and per-opening data. Each candidate must meet the existing pressure, donor, viscous, thermal and cumulative checks; no changes to solver or limits. Record max divergence, dual divergence, true residual, relative heat and absolute mechanical error over the full trajectory.

Smoke: four cases (first two spacings and both time steps), duration 1/32 s, samples 0,1/64,1/32 s. Full: six cases, 32/64 accepted steps per case. Compare signed net flux by opening, not just global net, with native gross rates retained. No requirement that any opening be exclusively an inlet or outlet. Common-support ratios are diagnostics, not acceptance thresholds. A zero denominator yields null.

Reproduce with npm ci, npm run build, then node scripts/fixed-multi-aperture-refinement.mjs full. Bounded separate PR/manual workflow (30 minutes) writes JSON (all profiles, comparisons, cumulative metrics, commit, configuration and host provenance) and CSV (one row per opening and sample, with global metrics alongside). The existing singular full workflow remains a regression check. Review the actual full-run evidence; no physical validation or adequate resolution claim until further comparison. Enhanced coefficients (nu=.05 m2/s, alpha=.01 m2/s) are numerical-reference values, not real air properties.

## Localisation of spatial differences

Full campaign #109 (run 50203904794, head d7a86e3) reproduces the initial six-case results. At .5 s and dt=1/128 s, common-support coarse/fine spatial difference ratios are .53109 (T) and .90594 (u). Neither establishes spatial convergence. Fine-pair temporal contamination ratios are .20072 and .045997. Do not equate conservation or successful CI with convergence.

For plural comparisons partition support samples by Euclidean distance to the nearest physical opening rectangle: near <= .5 m, bulk > .5 m. Use cell-center temperature volumes and active staggered face dual volumes (half at apertures), not counts of native fine samples. The squared error integrals and weights of both disjoint regions must reconstruct the global norm. Empty regions report null RMS. This is a fixed physical diagnostic distance, not a physical boundary or solver coefficient; no change to the singular campaign. The regional breakdown locates errors but cannot establish their cause. The next independent finer mesh pilot must obey the explicit diffusion limit and compare on common support with matched clocks.

## Fourth aligned mesh: bounded pilot

After #109, retain the original six-case experiment unchanged. Add a separate short pilot on h=.25/.125/.0625 m at a common dt=1/256 s with samples through .125 s in 1/32 s increments (32 steps). Smoke runs the same three grids for one step. The fine grid contains 16,384 cells and 128 aperture faces. At h=.0625 m, a conservative upper bound for the clipped dual viscous row sum is 12*nu/h^2: full faces have area h^2, half dual tangential faces have area h^2/2, and solid conductance uses distance h/2. Thus h^2/(12*nu) is approximately .00651 s at nu=.05 m2/s; dt=.00390625 s is below this sufficient bound. The actual solver caps and work budgets still apply, and the shared fixed-step runner rejects any subdivision or retry. No limits are changed.

Compare .25→.125 and .125→.0625 on .25 m support; also report the latter on .125 m support. Include the regional weighted norms, native per-window profiles, thermal/mechanical budgets and pressure work. Spatial ratios are diagnostics, not gates. This pilot covers the early transient only: it does not resolve the late reversal at .375–.5 s or separate temporal error at the fourth spacing. Decide whether to extend the duration and halve dt after measuring actual cost and stability. Do not extrapolate physical accuracy from these synthetic coefficients.

Run npm ci, npm run build, then node scripts/fixed-multi-aperture-fine-pilot.mjs full. Bounded separate workflow stores a JSON report with git SHA, host, timing, all cases and comparisons. No expensive pilot triggered by unrelated PRs.

## Short viscosity attribution control (#90)

After `npm run build`, run
`node scripts/fixed-multi-aperture-viscosity-ablation.mjs smoke` (one mesh,
one physical step per arm), or explicitly request `full` (25, 12.5 and
6.25 cm, eight steps per arm to 1/32 s). The fixed geometry, thermal start and
all other coefficients match the prior transient experiment. This changes
only kinematic viscosity to 0.05, 0.025 and 0 m²/s; the JSON includes native
height bands and balances. Use equal physical band support when comparing
meshes. This is a bounded sensitivity experiment, not a way to tune the
normal viscosity or to validate zero viscosity. No workflow requests the
full mode automatically.
