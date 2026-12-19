# Fixed interior-door topology (#90)

This increment describes a subset of static geometry only. It does not open doors in the existing solver. Each input must pass the canonical building/scenario validators. Rooms, all active door bounds, and the common lattice are exact at the existing millimetre geometry precision. The requested cell size must be a positive whole number of millimetres. Reject off-grid edges instead of rounding a door into a different area. The sum of room cells respects the existing mesh budget.

Only fully open, unobstructed hinged doors on a shared wall are accepted in this path. All exterior openings must remain closed. Sash angle, thickness, pressure loss, cut cells, temperature, room-specific meshing, gauge selection and dynamic remapping are not implemented. Existing single-room solvers retain their original validation.

The opening owns a single oriented interface: from the negative-side room to the positive-side room along the wall axis. The interface returns the centre, square area, and the two local cell indices (x-fastest). A door range describes all its faces without allocating separate face copies per room. Two adjacent doors may share an edge, not a face. Room components come from explicit open door edges. Wall adjacency alone and corner contact do not connect air. A closed door has no owned face or connecting edge. All returned components are enclosed in this first cut, not mixed sealed/exterior pressure components.

The next operator must use one shared signed flux per interface and apply it with opposite signs in the two cells. Component-specific gauges, pressure solvability, and mass and energy conservation require separate experiments. No claim is made about exchange rates or physical validation.
