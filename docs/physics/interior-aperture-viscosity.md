# Fixed interior viscosity: closed and fully open controls (#90)

This test-only predictor compares two aligned 1 m cubes at 0.25 s with a
closed shared wall or that wall entirely open. It uses constant synthetic
kinematic viscosity 0.02 m²/s and density 1.2 kg/m³; no pressure or
advection is applied. These are isolated numerical checks, not properties
recommended for a real building.

Use the actual fixed-interior geometry and its opening aliases. With the
whole interface open, a duplicated normal face denotes one unknown and
one full interior dual mass, not two overlapping full masses or two
independent inlet/outlet boundary conditions. Both tangential components
have their own same-component neighbors across the interface. With the
wall closed, keep two independent sealed boxes, stationary normal faces
and no-slip tangential wall ghosts. A partial aperture is rejected by
this test reference, not approximated by a fully open connection.

On each component lattice, an active neighbor contributes
`ν/h² (u_neighbor − u)`, a prescribed zero normal neighbor contributes
`−ν/h² u`, and a tangential no-slip wall half a cell away contributes
`−2ν/h² u`. The positivity bound is the inverse maximum row rate.
Check the equal and opposite interior exchanges through the independently
computed impulse change: only stationary wall terms sink fluid momentum.
Kinetic energy must decrease for the nonzero manufactured field. The
staggered separable sine mode has the discrete Laplacian eigenvalue
`−4ν/h² Σ sin²(πh/(2L_i))`; forward Euler gives the amplitude multiplier
`(1 + dt λ_h)^steps`.

At spacings 0.5, 0.25 and 0.125 m the facewise field matches the existing
sealed viscosity operator on independent boxes (closed) or on one
rectangular box (open), and agrees with the discrete mode to roundoff.
Scatter writes both aliases and a mismatched pair cannot be packed.
Zero stays zero. At 0.125 m the entire opening has 64 shared normal
unknowns and 224 directed tangential crossing links. This does not
derive mixed dual subfaces for a finite open/solid edge or enable a
multi-room viscous solver.
