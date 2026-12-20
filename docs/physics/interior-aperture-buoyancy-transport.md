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

## Whole-door chain control (three rooms)

The #90 three-room fixture uses three adjacent 1 m cubes at 0.5 m grid spacing
(24 cells). The starting temperatures are 310/290/290 K. It advances 16 fixed
steps at 0.0625 s using the same physical Boussinesq predictor but separate
pressure and thermal discretization implementations. The room graph uses the
dense graph projection and graph donor-cell reference. The comparison uses the
existing sealed rectangular separable pressure projection and sealed donor cell,
with no room graph: one 3 m box for two whole doors, or one 2 m box plus an
independent 1 m box when the second door is closed.

Compare temperature and every velocity face after each step in physical
coordinates, including both aliases at each shared seam. Each step also checks
cell and door volume balance and reconciles each room's change in
temperature-times-volume (K m³; proportional to sensible heat for uniform
volumetric heat capacity) against the signed donor transport at its actual
doors. C gains measurable heat only through the open B/C door; B and C start
equally cold, so first-step transfer at that door is zero to roundoff even
though the pressure field is coupled. Closing B/C leaves C at 290 K.

Run `npm run build && node --test tests/unit/interior-three-room-coupled.test.mjs`.
This tests topology and coupling for aligned whole apertures, not partial-jamb
accuracy, a viscosity model, spatial convergence, or a runnable multi-room
solver. No browser or runtime setting changes.
