# Manufactured transport through a fixed finite interior aperture (#90)

A diagnostic on two 1 m cubes with a closed exterior and a fixed,
unobstructed 0.5 m × 1 m doorway. There is no viscosity, momentum equation,
buoyancy, physical thermal diffusion or moving geometry in this check. It
does not enable an interior solver in the interface or change production
limits.

A prescribed streamfunction is separable in x, y and z. Write
(F(x)=x^2(2-x)^2, G(z)=z^2(1-z)^2); the spanwise envelope is
(Y(y)=16(2y)^2(1-2y)^2) for (0 leq y leq 0.5), zero elsewhere.
The open-domain velocities are (u_x=9FG'Y, u_z=-9F'GY, u_y=0).
Values are in SI with the coordinate arguments measured relative to 1 m.
For the closed control use a separately vanishing x polynomial in each
room: (F(2(x-mathrm{roomOffset}))). Hence neither closed walls nor the
closed part of the central wall carry flux. The actual volumetric rates
are analytic face integrals, not centre-point velocity approximations;
cancellation within each cell is a discrete check. The open doorway has
zero signed net rate and 0.30 m³/s sum of absolute rates at both resolutions.

Temperature (300+120FGY) K is constant along the manufactured flow, so
the exact purely advected solution is stationary. Initial values are exact
cell averages. Add an artificial pressure gradient to the analytic rates
and remove it using the sparse pilot, then compare the corrected rates
directly to the analytic rates. At 16 cells also compare to the independent
dense pressure and donor-cell implementations. The time integrator in this
test is a local explicit donor transfer with equal-and-opposite signs; it
uses a fixed step, checks local carrier balance, extrema, CFL and conserved
volume-weighted temperature. These are not measurements of runtime physics.

At 1 s with common dt = 0.03125 s, the open native RMS is approximately
0.306 K on 16 cells versus 0.325 K on 128 cells. The same 128-cell result
averaged back onto the identical 16 observation cells has RMS about 0.152 K.
The closed 16-cell observation masks subcell variation entirely; a zero
coarse error does not imply a zero fine error. At 1024 cells only exact
prescribed advection rates are used (no pressure solve). Halving dt there
changes RMS from about 0.320 K to 0.319 K. These are controlled numerical
diffusion and observation-scale results, not evidence of monotone native
mesh convergence or physical predictive accuracy.
