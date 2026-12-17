# M03-C — Solid-wall diffusion with multiple fixed apertures

Refs #90/#84/#102/#103. Reuse the single-window thermal diffusion kernel. The independent physical input is the actual solid/open face classification, not a particular opening ID. Every aperture has zero conductive flux in this approximation; exterior heat is transported by the separate advective operator. The six surface laws apply to remaining solid faces only, including the closed-window portions of the fixed mask. Reject a nonadiabatic law on any surface with zero solid area. No new wall material model or conductive aperture exchange.

Cell heat capacity C=rho0*cv*V is unchanged. For internal faces, G=k*A/d and P=G*(T_minus-T_plus), equal and opposite in the two cells. Solid face power into air is zero (adiabatic), A*j (prescribed), 2*k*A/d*(T_wall-T_cell) (fixed temperature), or A*(T_ext-T_cell)/(d/(2*k)+1/h) (exchange). When k=0, only prescribed flux acts. Euler uses old-field power and dt<=1/max(sum G/C) with the unchanged roundoff guard. Source-driven nonpositive temperatures are rejected, not clamped. Surface energy sums and internal-energy change are checked independently at the existing relative tolerance 1e-12. Preserve the existing single-window result shape, ownership and arithmetic.

Independent fixtures:
- Four partial windows on a 4x2x3 anisotropic grid; remaining x wall areas 1.2 m2 each, y wall areas 2 m2 each, floor/ceiling 2.4 m2 each. Check signed prescribed powers and each cell update, and independently assemble the four-wall fixed-temperature stencil and row cap.
- Opposite fully open faces in one unit cell: x conduction zero, floor fixed 310 K and ceiling exchange 290 K yield row 3/s for k=rho*cv and h=2*rho*cv, starting at 300 K; dt=.25 s yields 302.5 K.
- Both ends open in a thin one-dimensional room with adiabatic remaining surfaces. For T=300+5*cos(pi*x), discrete decay lambda_h=4*alpha*n^2*sin^2(pi/(2*n)), continuum alpha*pi^2. RMS error n8/16/32/64 expected refinement ratio 3.5–4.5. This is a smooth insulated conductive mode, not a ventilation validation.
- One-cell floor Robin cooling from 300 K toward 280 K with decay rate 1/s, first-order time convergence ratio 1.8–2.2. Exact singular parity, invalid full-open wall laws, source rejection and ownership.

Independent of the pending buoyancy PR; no coupled advance, clock, wind or default change. Verify current-head CI and combined integration before any coupled multi-aperture claims.
