# Short buoyant-transport check for a fixed finite interior door (#90)

This is an isolated QA bridge after the [manufactured transport test](interior-aperture-manufactured-transport.md).
Two 1 m cubes have a sealed exterior and a fixed 0.5 m × 1 m open doorway.
Starting from rest at 310/290 K (or a uniform 305 K control), use existing
per-room Boussinesq acceleration with reference 300 K, density 1.2 kg/m³,
thermal expansion 1/300 K⁻¹ and gravity 9.81 m/s². Keep the last
door-normal velocity in both aliases; add the force only on real
interior vertical room faces. Project using the actual connected
cell graph, then advect temperature with a test-only donor step.
No momentum advection, viscosity, thermal diffusion, ambient exchange,
sash geometry, or operational solver is represented. Dynamic openings
and real-room prediction remain outside this check.

At 0.50 m (16 cells/2 door faces), the open and closed cases and the
uniform-temperature case agree with the dense MAC projection and
existing donor implementation. At 0.25 m (128 cells/8 door faces) this
test does not have a second independent coupled oracle. It checks signed
volume at each cell and the shared aliases, zero net door volume,
signed room heat transfer, and global conservation, extrema and CFL.
The closed and uniform controls have no advective exchange, as expected.
Only the 16-cell case uses the ordinary bounded thermal reference; no
cap or runtime is changed.

Time is common (1 s). For 0.125, 0.0625 and 0.03125 s at 0.25 m,
integrated absolute doorway flow is 0.07331, 0.06929 and 0.06729 m³;
advected loss of the hot room is 0.72878, 0.68807 and 0.66783 K·m³.
At the finest tested step the 0.50 m case gives 0.05217 m³ and
0.51827 K·m³. The spatial change is larger than the last timestep
change in this fixture, so simply taking a smaller timestep does not
remove the observed mesh sensitivity. This is not a spatial convergence,
order, or physical validation claim.
