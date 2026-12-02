# M03 — Compatible MAC divergence and gradient

First slice of #4. Spatial operators only, on the validated sealed rectangular MAC grid from M02. No pressure solve, velocity evolution, advection, viscosity, buoyancy, open boundary or no-slip tangential model yet.

## Discrete fields and boundary conditions
Use SI and x/y/z normal orientations from sealed-mac-grid.md. Scalars (for example perturbation pressure in Pa) live at cell centres. Normal velocity components in m/s live in separate x/y/z face arrays with the grid's x-fastest order and axis-local indices. A face field is an object containing exactly these three Float64Array components of the corresponding face counts. The impermeable boundary requires every exterior normal component to be exactly zero. Reject a nonzero boundary input; do not silently overwrite it. This condition is not a tangential no-slip discretization. The scalar gradient uses homogeneous Neumann conditions on boundary faces (zero normal gradient); this is appropriate for the pressure correction of an already impermeable predictor, not a general physical pressure boundary condition.

## Discretization
For an interior face f oriented from its minus cell m to plus cell p, centre distance d_f is the grid spacing along the normal. Gradient G(s)_f=(s_p-s_m)/d_f. It is zero on sealed faces. For a face vector u, finite-volume divergence D(u)_i=(sum outward A_f u_f)/V. On this regular rectangular grid A_f/V=1/d_f; add u_f/d_f to m and subtract it from p, exactly once per interior face. Therefore the global volume integral of D is zero in exact arithmetic, and each interior flux is conservative. Gradient of any spatially constant scalar is exactly zero.

With scalar inner product sum_i V a_i b_i and face inner product sum_interior A_f d_f v_f w_f (A_f d_f=V here), summation by parts gives <s,D u> = -<G s,u>. Thus A=-DG is symmetric positive semidefinite; <s,A s>=<G s,G s>>=0. The connected sealed box has a one-dimensional null space of constant scalars, including the one-cell case. A has units scalar/m2; adding a constant pressure gauge does not change G or A (up to floating roundoff). Future projection will solve on the mean-zero subspace, document its stopping rule, verify compatibility and check the divergence after correction. Do not prescribe an arbitrary absolute pressure or solve a singular system without handling its null space.

## Contract
createSealedMacOperators(grid) consumes the public sealed MAC grid. zeroFaceField allocates a fresh zero field; gradient, divergence and negativeLaplacian return new fields without mutating their inputs. The operator/face-field records are frozen; typed array contents belong to the caller. Reject wrong array type/length, nonfinite values, nonzero normal boundary velocities and nonfinite output (including overflow). Deterministic x/y/z traversal and ascending face indices. The reference uses the authoritative topology and pairwise face contributions, not a duplicate wall mask. No timing or real-time guarantee, and no new dependency.

## Independent verification
- One-cell and spatially constant scalar / zero velocity fields: exact zero.
- Single-face flux: verify signs and magnitudes using independently specified u/d and the area-volume balance.
- Linear manufactured scalar on a nondividing anisotropic 3D grid: interior gradient (2,-3,4), exact zero at boundary. The linear scalar does not satisfy homogeneous Neumann data, so its boundary values are not compared to the unbounded linear derivative.
- Deterministic nonuniform fields: integrated divergence, adjunction, symmetry, nonnegative quadratic form, gauge invariance and equality A=-DG. A closed 2x2 circulation has exactly zero divergence.
- Cosine Neumann mode on the independent 1 x 0.01 x 0.01 m sealed domain, n=8,16,32: A cos(pi*(i+1/2)/n)=lambda_h cos(...), lambda_h=4 n^2 sin^2(pi/(2n)); continuum eigenvalue pi^2. RMS error against continuum must decrease with successive ratios 3.5–4.5 (second order). Report errors and ratios in test diagnostics. An anisotropic 3D separable cosine has eigenvalue sum_a 4 sin^2(pi/(2n_a))/d_a^2. These are algebraic/spatial operators, so no temporal integration or time refinement is applicable.
- Arithmetic checks use absolute tolerance 1e-10 for these small manufactured quantities and 1e-9 for sums of many terms/adjunction and symmetry. Tolerances allow ordinary Float64 rounding, not a pressure residual acceptance criterion. Reject malformed or overflowing fields; verify input isolation.

Next: pressure Poisson solver with mean-zero gauge and bounded iterations, residual diagnostics and projection tests. No physical flow claim until the remaining momentum/transport operators and coupled benchmarks are verified.
