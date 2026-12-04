# ADR-0005 — Thermal advection selection in the sealed convection viewer

Status: proposed, pending #61 integration and viewer CI. Refs #4/#29/#30/#55, #54/#58/#60/#61.

## Decision and scope

Prefer FCT-SSPRK2 as the initial method of the interactive sealed convection viewer; retain donor-cell as an explicitly selectable reference. Do not silently change the lower-level SealedConvectionOptions omission behavior, the existing independent cosine factory, the CLI default or any historical baseline. The viewer explicitly passes its selection into the solver; there is no alternate physical implementation in the UI. Do not change momentum advection. No claims of calibrated dwelling prediction, unrestricted Rayleigh accuracy or full-field convergence.

Evidence: for Ra1000/Pr=.71, n16 FCT meets all four scalar reference targets at 4096 and 8192 steps per diffusion time, with changes below .49% under time refinement (#54/#58). #60 both methods pass all 12 Robin cooling experiments. #61 initial matched steady-screened observations reproduce #54 native maxima; FCT n16 numerical/viscous momentum ratio .019574714610959016 and local transverse line uplift .014698950509975358. These observations do not establish causal error shares. FCT n4 accuracy is mixed; the viewer is coarse and not a quantitative reference. The original source table images remain unverified; transient spatial velocity convergence is not demonstrated. FCT is the preferred interactive option, not a universal recommendation for every configuration.

## UI contract

Select method while paused (disabled while running). A method change explicitly starts a new run at time zero with the same initial case, thermal boundary laws, scenario and physical parameters, clearing cumulative ledgers, pressure and tracer history. It is not a mid-step hot swap or conservative continuation. Construct/validate the new simulation before replacing the current one. On rejection restore the selector to the accepted configuration and show the error/last valid snapshot. Ordinary reset retains the chosen method and boundary laws; changing initial case retains the chosen method but resets boundaries to adiabatic as before. Show the method from the accepted snapshot, not inferred from the HTML selection. Do not mutate snapshots.

The current instantaneous donor-cell internal-energy flux on FCT states is a reference visualization only, not the actual integrated FCT stage flux. Label that distinction prominently in the layer label and explanation; keep the quantity, units and renderer mapping otherwise unchanged. The real temperature, pressure, velocity, gradients, conductive flux, balance and tracer fields remain based on accepted solver snapshots. Keep source and convergence limitations visible.

## Verification

Run the existing browser suite with its historical donor-cell path explicitly selected, and cover the initial FCT default, FCT actual accepted advance, reset and case change, switching schemes with nonzero elapsed time and applied thermal condition, zeroed ledger and tracer/pressure reset, method switch back and FCT-only reference-flux label. Verify mobile layout, no page errors, identical core/CLI regression cases and no hidden method switch due to view controls. Integration and publication only after current-base CI and #61 evidence. This change does not close #29 or introduce openings.
