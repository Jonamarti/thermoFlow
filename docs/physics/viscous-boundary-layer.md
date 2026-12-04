# M03-B — Independent transient viscous wall-layer verification

Refs #4/#29/#55/#64. Existing #27 tests verify smooth sine eigenmodes and the stationary no-slip stencil. The coupled early-time transient shows nonmonotone velocity grid differences concentrated at walls; eliminating viscosity removes this trend but changes the physical problem. Isolate a sharply developing no-slip wall layer before considering a stencil change.

## Independent solution

Use a synthetic rectangular box Lx=Lz=0.25 m, Ly=1 m, nu=.01 m²/s, rho=1.2 kg/m³. Only the x component is initialized on active native MAC faces to U sin(pi x/Lx) sin(pi z/Lz), U=1 m/s, constant across y. All wall-normal samples are zero. The initial tangential trace at y=0,Ly is incompatible with stationary no-slip; the diffusion problem for positive time has a well-defined Fourier-series solution:

u_x(x,y,z,t)=U sin(pi x/Lx) sin(pi z/Lz) sum_{m odd >=1} [4/(m pi)] sin(m pi y/Ly) exp[-nu pi² t (1/Lx²+m²/Ly²+1/Lz²)].

u_y=u_z=0. The mode is not divergence-free; this tests only the independent component-wise viscous predictor, not the projected Navier-Stokes or buoyant flow. No pressure, heat or momentum advection. No ghost-cell values compared as real samples. Evaluate the analytic solution at actual MAC centers, at t=.125 s. Sum odd modes through 201; the tail is negligible at this positive time (exponential bound <1e-200 m/s). Diffusion length sqrt(nu*t)=.035355 m.

A second independent reference is the exact discrete modal expansion of the initial constant tangential sample vector, via sine basis sin(m*pi*(j+1/2)/n), m=1..n; use dot product divided by squared norm for coefficients, including the final mode. The normal x and tangential z modes contribute eigenvalue 4 nu [sin²(pi/(2 nx))/dx²+sin²(pi/(2 nz))/dz²]; each y mode adds 4 nu sin²(m*pi/(2 ny))/dy². Compare the actual explicit Euler result to the expansion with factor (1-dt lambda)^steps; use exp(-lambda*t) separately for temporal error. The reference does not use the predictor stencil, returned rates or its time update.

## Bounded plan and gates

Use n_y=8,16,32,64 with uniform spacing 1/n_y and n_x=n_z=n_y/4. Common dt=1/1024 s (128 steps), plus n_y=64 at dt=1/512 s (64 steps), each t=.125 s. All within existing explicit stability bound; no change to physical coefficients or cap. Check exact zero normal walls, zero other components, maximum and energy nonincrease, finite results, and maximum absolute error against discrete Euler modal reference <=1e-10 m/s (existing arithmetic check). Record native x RMS continuum difference, RMS on the first and last y layers, max error, and RMS temporal difference to semidiscrete exponential. Require decreasing continuum RMS and wall-layer RMS with refinement for this specified case; do not fit a formal global order to unresolved initial data. At fixed finest mesh require temporal-error ratio in the existing [1.8,2.2] first-order band. Report actual values. An independently computed modal prediction before implementation gives centerline continuum RMS approximately .0631/.0318/.00648/.00110 m/s; these are predictions, not solver outputs. No tuned thresholds or weakened tests.

One bounded test in the existing CPU unit suite; no dependencies, no changed numerical operator, no claim of coupled spatial convergence. If it passes, next investigate the coupled wall layer with spatial resolution adequate for this time scale and fixed common support; preserve #34 and #64 observations. If it fails, localize the discrepancy before modifying any stencil. This does not satisfy #29 or #4 by itself and does not authorize opening the geometry.
