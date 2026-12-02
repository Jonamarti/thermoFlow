# ADR-0002 — Rectangular building geometry v1

Status: implementation in M01; scenario, gallery and spatial solver are separate work.

## Contract
A BuildingDocument v1 consists of an ASCII stable ID, common ceiling height, axis-aligned rectangular air volumes (room IDs, lower-left x/y, width/depth), and openings attached to derived wall segments. All dimensions in metres; physics uses z up, x east, y north. Floor at z=0. Renderer will explicitly transform the coordinate system. There is no physical wall thickness in this initial idealized geometry; slabs and exterior walls are closed by default when meshed. A geometry record does not decide the active state of any opening.

Geometry is validated at integer millimetre precision: accept only numbers within 1e-6 mm of an integer mm to account for floating-point arithmetic, normalize to metres. Coordinates bounded to ±1000 m; lengths/height positive and at most 1000 m, endpoints within bounds. At most 128 rooms and 512 openings. These are input guards, not guarantees of feasible spatial grid size. No overlapping room interiors, duplicate IDs, orphan references, nonfinite quantities, unknown fields or unsupported versions. Touching corners do not connect volumes. Disjoint volumes are permitted as independent sealed components.

## Walls
For each axis and fixed coordinate, split edges at all endpoints, omit uncovered intervals and derive negative/positive-side room IDs. Shared wall segments occur once. ID = axis:coordinate_mm:start_mm:end_mm; the segment coordinate runs along the other axis. IDs independent of room ordering. Structural edits that alter wall segmentation may invalidate opening references; the future editor must explicitly remap or reject them. Never silently relocate openings. Wall and floor area bookkeeping use the exact integer topology.

An opening is a rectangle measured from the low-coordinate end of its parent segment and the floor. No spanning segment boundaries, positive-area overlap or out-of-bounds rectangles. Touching aperture edges are allowed in this ideal geometry. Doors are floor-level hinged elements without shutters; windows are exterior only (fixed, casement or tilt-turn). Operable elements specify hinge start/end and swing side relative to the wall's fixed-coordinate normal; fixed windows have neither. A shutter is a static capability, not a flow coefficient. Actual opening angle, shutter travel and gap belong to Scenario/runtime, implemented next. The contract does not calculate flow, conductance, sash swept volume or a mesh.

## Serialization and compatibility
Validate untrusted JSON without coercion; reject unsupported versions rather than silently reinterpret. Sort rooms and openings by ASCII ID and derive walls in axis/coordinate/interval order. Deep freeze returned records and arrays. Serialization is canonical for equivalent input order. Reparse to create an independent validated copy. No v0 migration exists: the sealed-room analytical fixture is a separate legacy reference contract and remains unchanged until an explicit adapter is added. No automatic migration of arbitrary files.

## Verification
Tests cover single room volume, full and partial shared walls, T junctions, corner-only contact, disjoint volumes, deterministic round-trip, immutable copies, invalid geometry and overlapping apertures. These are geometry tests, not thermal or CFD validation. M01 still requires scenario validation, synthetic house templates and migration policy. M02 will consume this geometry after M01 acceptance.
