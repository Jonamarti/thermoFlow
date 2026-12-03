# M03-B — Donor-cell thermal numerical mixing

Refs #4/#29/#17 and #48. The independently reconstructed isothermal wall gradient has manufactured second-order accuracy (ratios 4, CI 47150270617), but increases the stationary cavity Nusselt discrepancy: at dt*=1/1024, n4 conservative/reconstructed 1.248510322/1.391846801; n8 1.138355209/1.164844522. The n16 pilot is transient. This does not isolate a unique cause or justify replacing the physical boundary ledger.

## Algebra and scope

For a frozen signed normal face speed u, area A, normal spacing h and adjacent cell means Tm,Tp, the donor-cell volume temperature flux is exactly

F = A u (Tm+Tp)/2 - A |u| (Tp-Tm)/2.

The second term has the form of a diffusive face flux with local numerical diffusivity alpha_num=|u|h/2 (m²/s), in addition to the molecular diffusivity alpha. This is a semidiscrete decomposition of the spatial flux, not a fully discrete modified equation: explicit Euler, operator splitting, pressure correction, evolving carriers and numerical divergence can change actual time-integrated effects.

For the functional integral(T²/2)dV, the internal face dissipations associated with the diffusive terms are D_num=sum(A |u| (Tp-Tm)²/2) and D_mol=sum(alpha A (Tp-Tm)²/h), in K² m³/s. They are nonnegative, depend only on temperature differences, and are not internal-energy loss or wall heat transfer. At exactly divergence-free velocity the central advective flux makes no net contribution to this quadratic functional; the accepted solver has small numerical divergence, so do not equate this isolated sink with the full derivative. Exclude all wall contributions, including Dirichlet/Robin and any source. Report max(alpha_num), max face Peclet=2 max(alpha_num)/alpha, both interior dissipations and their ratio (null when D_mol=0 or Peclet when alpha=0). A large local maximum alone does not measure total mixing; compare the gradient-weighted integrated ratio. A high ratio motivates investigating bounded higher-order scalar transport; a low ratio directs attention to momentum, wall discretization and peak sampling. No automatic threshold or replacement of alpha.

## Implementation and verification

Diagnostic only in experiments, using public simulation snapshot/grid types, SI units, compensated sums and strict finite/shape/sealed velocity checks. Flat observation columns; all prior values, physical update, ledger, tolerances and convergence screening remain untouched. Analytical anisotropic closed four-cell cycle: signed velocities with exact divergence zero, known numerical/molecular sinks, and exact Euler quadratic correction; rest, uniform, no physical diffusion, invalid input and ownership. Cavity smoke and existing phase-1 refinement report the quantities at the same observations. Compare stationary cases at matched dt; n16 pilot only demonstrates transient diagnosis. Report measured values and limits before changing any numerical operator. Momentum advection's analogous donor-cell term is a separate investigation, not included in this thermal ratio. No ventilation.
