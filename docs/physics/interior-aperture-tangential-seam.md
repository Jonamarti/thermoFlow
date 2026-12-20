# Partial fixed aperture: tangential viscous seam diagnostic

Extends the closed/full diagnostic in [interior-aperture-viscosity.md](interior-aperture-viscosity.md), not the active solver. Two one-metre cubes share an x-normal plane. A fully rotated, grid-aligned door can cover part of that plane and must start at the floor in this geometry contract. There is no moving geometry, seam-normal closure, pressure, advection, or full viscous Laplacian in this check.

At an interior tangential MAC sample, the dual seam face overlaps two neighbouring primal faces by half an area each. Count each x-normal opening edge once after checking its two room aliases. Its overlapping half-area contributes to the shared open area of the y- or z-velocity dual face. For $h$ cell size, $A=h^2$, open area $A_o$, and equal dual mass $M=\rho h^3$, isolate the seam terms only:

- Open: equal and opposite flux with conductance $g_o=\rho\nu A_o/h$.
- Solid: stationary no-slip closure on the remaining area at half-cell distance, $g_s=\rho\nu(A-A_o)/(h/2)$ for each side.

This gives $M\dot u_L=g_o(u_R-u_L)-g_s u_L$ and its symmetric counterpart. The impulse change is only wall drag $-g_s(u_L+u_R)$; the kinetic energy rate is $-g_o(u_L-u_R)^2-g_s(u_L^2+u_R^2)$. The even/odd discrete Euler modes have factors $1-\Delta t g_s/M$ and $1-\Delta t(g_s+2g_o)/M$. These equations test the assumed local closure, not continuum accuracy at jambs or lintels.

The independent geometry oracle intersects the physical door rectangle with each full or half dual strip in square metres. On the outer wall, the half strip is counted toward area coverage but belongs to a stationary sample, not a moving degree of freedom. On the 0.5 m × 0.5 m offset aperture, y strips cover 0.25 m² in moving samples; z moving area is 0.1875, 0.21875 and 0.2375 m² for 4, 8 and 20 cells per room side. The complementary z strip at the floor is 0.0625, 0.03125 and 0.0125 m². This geometric split is not a mesh convergence result. Controls include fully open, closed, mirrored off-centre openings, and one-cell openings. At a mixed moving face the two conductances per mass in $\nu/h^2$ units are 0.5 (exchange) and 1 (wall).
