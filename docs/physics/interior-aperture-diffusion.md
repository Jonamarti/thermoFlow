# Fixed interior doorway: isolated diffusion check (#90)

Two 1 m cubes, exterior adiabatic, constant heat capacity and a fixed aligned
door. The test-only scalar stencil uses one internal face per pair of cells:
thermal conductance is `k A / h` (W/K), and the equal/opposite transfer is
`dt k A (T_− − T_+) / h` (J). No solid-wall conduction or fluid motion is
represented. The diffusivity 0.05 m²/s is a manufactured coefficient, not air.
The nonnegative explicit weights require dt times the sum of incident
conductances not to exceed cell heat capacity. Invalid steps are rejected.

For a fully open interface, the 2 m sealed box has the independent Neumann
cosine mode with exact cell means and wavenumber π/2 m⁻¹. Its continuum
amplitude decays as exp(−α k² t); the discrete eigenvalue is
−4 α sin²(kh/2)/h², and forward Euler multiplies the discrete mode by
`(1 + dt λ_h)^steps`. Compare distinct errors against the fully discrete
solution, the exact evolution of the spatial stencil, and the continuum.
Also compare cellwise against the existing single-box sealed diffusion
implementation. At 1 s with 16, 128 and 1,024 cells, the full opening
matches the independent single box to roundoff; halving the timestep at
fixed mesh halves the temporal error relative to the spatial stencil.
The continuum RMS errors at dt = 0.00625 s are 0.03770, 0.00951 and
0.00218 K, respectively; space and time errors can partly cancel.

For the 0.5 m × 1 m partial door, the same step gives approximately
306.4, 328.2 and 346.9 J of signed inter-room exchange. Its signed heat
balance closes in both rooms; the closed door and uniform field exchange
zero. There is no independent partial-opening solution in this test
and no claim of geometric or physical convergence, prediction of a real
room, coupling to buoyancy, or a runtime/default change.
