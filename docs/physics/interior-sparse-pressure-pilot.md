# Sparse pressure pilot for a fixed interior aperture (#90)

This test-only companion to the [dense reference](fixed-interior-door-topology.md)
does not change the simulation, a package export or the web build. It asks a
narrow numerical question: can a small aligned finite aperture support a
larger, independently checked pressure calculation without a dense matrix?

For the sealed exterior on the actual Cartesian cell graph, each real
minus-to-plus edge contributes this flux to its minus node and the negative
to its plus node:

    q_ab = g (p_a - p_b),  g = (dt / rho) A / h

Here pressure is in Pa, conductance in m³/(s Pa), and the source and oriented
rates in m³/s. All edge weights are uniform. Each connected component must
balance to its own Float64 roundoff allowance, with the lowest cell index
anchored to zero. A globally balanced but individually imbalanced disconnected
case is invalid. With projection, the source is minus the provisional
outward cell sum; adding the gradient flux should cancel it.

The pilot normalizes the source by its own component maximum, then uses
matrix-free conjugate gradients with a graph-degree Jacobi preconditioner on
the non-anchor cells. The residual is recomputed from the complete operator,
including the anchor, before accepting it, and checked a second time on
physically reconstructed rates. Internal target 1e-12 and reconstructed
limit 1e-10 are relative to the component source maximum, not physical
error estimates or production solver settings. Unrepresentable values,
unbalanced components, exhausted budgets and malformed edges fail closed.
It accepts 1–256 cells, at most six distinct incident edges per cell, at most
256 iterations per component and at most one million total iterative/recheck
edge visits. Topology construction and final reconstruction are bounded
separately by the same graph size.

The cases use two one-metre cubes and a fixed 0.5 m × 1 m shared aperture.
At cell widths 0.5 m and 0.25 m the 16- and 128-cell graphs have 2 and 8
open faces respectively. Tests compare manufactured pressure, an independently
prescribed four-edge circulation plus a gradient, and the dense result where
it supports the same graph. In the closed case the circulation stays wholly
within one room; zero, incomparable component magnitudes and failed solve
controls are separate. These checks do **not** establish physical mesh
convergence, pressure accuracy for a real building, or readiness for dynamic
geometry, thermal coupling on the finer mesh or a production solver.

After building, run:

    node --test tests/unit/interior-sparse-pressure-pilot.test.mjs
