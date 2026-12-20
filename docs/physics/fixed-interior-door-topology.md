# Fixed interior-door topology (#90)

This increment describes a subset of static geometry only. It does not open doors in the existing solver. Each input must pass the canonical building/scenario validators. Rooms, all active door bounds, and the common lattice are exact at the existing millimetre geometry precision. The requested cell size must be a positive whole number of millimetres. Reject off-grid edges instead of rounding a door into a different area. The sum of room cells respects the existing mesh budget.

Only fully open, unobstructed hinged doors on a shared wall are accepted in this path. All exterior openings must remain closed. Sash angle, thickness, pressure loss, cut cells, temperature, room-specific meshing, gauge selection and dynamic remapping are not implemented. Existing single-room solvers retain their original validation.

The opening owns a single oriented interface: from the negative-side room to the positive-side room along the wall axis. The interface returns the centre, square area, and the two local cell indices (x-fastest). A door range describes all its faces without allocating separate face copies per room. Two adjacent doors may share an edge, not a face. Room components come from explicit open door edges. Wall adjacency alone and corner contact do not connect air. A closed door has no owned face or connecting edge. All returned components are enclosed in this first cut, not mixed sealed/exterior pressure components.

The next operator must use one shared signed flux per interface and apply it with opposite signs in the two cells. Component-specific gauges, pressure solvability, and mass and energy conservation require separate experiments. No claim is made about exchange rates or physical validation.

## Interface volume-flux diagnostic

For prescribed normal velocity (u) on a shared door face, the oriented volume rate is (q=A u), positive low-to-high. The low room's boundary contribution in its adjacent cell is (+q) **outward**, and the high room's is (-q). These cancel on every face before roundoff in the later per-room reductions. Gross flow in each direction is reported separately from net flow; two-way flow must not vanish just because its net is zero. Closed edges have no velocity field and connected components have no net door volume source. The pure diagnostic emits only contributions (m³/s per cell), not complete divergence, mass at varying density or a closure for pressure/heat.

## Closed room-graph reference

The room-level diagnostic accepts explicit positive conductances (G) in
m³/(s Pa), supplied by the test. They are **not** calibrated or derived as
door physics. Each open edge contributes (q=G(p_{-}-p_{+})) once with
opposite outward signs. The resulting graph Laplacian is symmetric and
(p^TLp=sum G(p_{-}-p_{+})^2); a constant pressure in each connected
component produces no edge flux. One reproducibly chosen room per closed
component fixes its reference. A zero sum of all sources is insufficient
if any disconnected closed component has its own nonzero net source.
The validator allows Float64 summation roundoff only and does not subtract
a residual.

For small manufactured cases, a dense Float64 reference solves (Lp=s)
with the above gauge, independently for each closed component of at most
32 rooms. It assembles the grounded Laplacian, scales it by the largest
conductance in that component, and applies Cholesky. An unrepresentable
coefficient or lost positive pivot fails explicitly. It reapplies the
original outward-flux operator to the full solution, including the
reference row. The largest absolute residual must not exceed the existing
component compatibility allowance plus 64 n ε times the largest absolute
source in the component (Float64 roundoff guard, not a physical tolerance).
Zero source has exact zero flux. Manufactured series and disconnected
cases check flow direction, conservation, and pressure work. The bounded
reference is not a MAC pressure projection, boundary-face pressure, a
door calibration, or part of the simulator's runtime.

## Interface pressure-gradient diagnostic

For aligned full cells of width `h`, the two adjacent centres are
separated by `h` along the positive face normal. The shared sample is
`Gp = (p_plus - p_minus) / h` in Pa/m, paired with the existing signed flux
`q = A u`. On the cell side, door-only divergence is the outward cell
sum divided by `V = h³`. On the face side the work weight is `A h`.
Thus the cell and face work sums have opposite sign:
`Σ V p (D u) = −Σ A h u (G p)` (W). A constant offset
per connected component changes neither face sample nor this identity.
The discrete identity checks orientation and cell pairing, not aperture
calibration, the within-room operator, cut cells, velocity projection or
predictive pressure accuracy.

## Full-cell connectivity diagnostic

Each room occupies a disjoint range of global cell indices, using
x-fastest order within that range. The graph streams each internal face
once along the positive x, y or z direction, and adds a shared face only
for each actual open door sample. Closed walls, touching corners and the
closed exterior add no edges. The uniform weights are cell volume h³,
face area h², and centre separation h. Component tests include room
interiors; a graph built only from door faces has different connectivity.
This is geometry only, not a pressure matrix or production projection.

The address stream retains the edge order. An internal face is owned by its
room-local staggered slot (x-fastest, one extra slot along the face normal).
A door sample is instead owned once by its opening ID and topology ordinal;
the two adjacent rooms' slots are aliases with the same positive-axis
orientation. They are not independent velocities. Closed faces have no
entries. The address lookup does not read or write solver fields.

## Bounded actual-cell projection reference (diagnostic)

With fixed aligned doors, all interior cell edges and the actual shared door
edges form one graph. For uniform density and spacing the volumetric edge
conductance is `g = (dt/rho) A/h`. A prescribed outward correction source
`s` is solved as `Lp = s`, where each edge has positive response
`g*(p_minus-p_plus)` along the stored orientation; add that response to
the provisional face volume rate, choosing `s` as minus its outward
divergence. In the closed case, each connected cell component requires zero
net prescribed source and a separate gauge (its lowest global cell index).
The dense diagnostic allows at most 32 actual cells in total. It checks all
rows of the ungrounded residual, including each gauge cell. It rejects a
component with stranded source after closing a door even when the building
sum is zero. This is a manufactured verification oracle, not the live MAC
projection, moving-door handling, or a calibrated model of door flow.

The detached projection adapter accepts one provisional volumetric rate per
actual oriented edge, in graph iteration order. Blocked faces are absent, not
zero-weight edges. It rechecks the reconstructed balance per cell after
adding the face correction, with the solve's own component tolerance plus
Float64 roundoff scaled by the rates incident on that cell. A high-rate closed
component cannot mask an unresolved low-rate component. The adapter does not
replace the runtime storage or apply a geometry change.

The bounded MAC diagnostic reads one Float64 staggered field per room (m/s).
Both aliases of an open door use the same signed global-axis velocity; a
mismatch or a nonzero closed face fails rather than being averaged or erased.
It packs each physical edge once as (q=A u), runs the detached projection
and scatters (u=q/A) into new room fields. A shared door's two aliases
receive the same value; closed faces remain zero. This does not update a
runtime field or handle moving apertures.

The separate bounded donor-cell step accepts projected (q) and a positive
cell temperature. For each cell it retains (1-Delta tsum q_{out}/V) of
its old temperature and adds each incoming donor contribution once, with
weight (Delta t |q|/V). It rejects local carrier imbalance or CFL above
one, and checks conservation of (sum T) (proportional to internal energy
for this uniform-density, uniform-volume reference) and temperature bounds
after the step. The two-room open/cut cases are compared against the
established one-box MAC advection. No time scheduler or active solver uses
this reference.

### Reproducción transitoria con caudal prescrito

El laboratorio de referencia repite el paso donante con la misma topología,
un caudal dado por cara y un `dt` fijo. No integra velocidad ni flotabilidad.
Cada habitación verifica que su energía después del paso menos la anterior
(`Σ ρ cᵥ V T`) coincide con el intercambio neto por sus puertas
(`Σ ±ρ cᵥ q dt T_donante`); cada cara de puerta se contabiliza una vez
y su signo se invierte para la habitación adyacente. El umbral del balance es
relativo a la energía de las habitaciones, no una calibración física.
El checkpoint JSON liga índice de paso, temperatura y configuración exacta
de geometría, caudales y dt. Cambiar cualquiera exige una nueva reproducción.
El laboratorio no modifica el reloj ni el almacenamiento del simulador activo.

Verificación temporal: un circuito de cuatro celdas que cruza la abertura lleva
un caudal fijo (`q/V = 2 s⁻¹`). La perturbación alternada de 20 K cumple
`dA/dt = −4 A`; a 0,5 s se contrasta con `20 exp(−2)` y se reduce dt dos
veces para verificar el primer orden temporal de Euler en esta malla fija.
Es una solución del sistema semidiscreto, no una prueba de convergencia
espacial ni de predicción física de un edificio.

### Acoplamiento de flotabilidad, presión y calor (prueba de referencia)

Composición de prueba, sin añadir un operador ni activar el simulador:
a cada paso se calcula la aceleración vertical con el operador Boussinesq
existente y la temperatura anterior, se conserva la velocidad anterior en
la puerta, se proyecta en el grafo común y se transporta temperatura con
las velocidades corregidas. El caso excluye viscosidad, advección de
momento, difusión térmica y fuentes de contorno.

En dos salas de 8 celdas, malla 0,5 m, 310/290 K, 8 pasos de 0,125 s:
con paso abierto circulan 0,102464 m³ acumulados (suma del volumen en ambos
sentidos), con caudal neto máximo de 1,5×10⁻¹⁷ m³/s. La sala inicial caliente
cede 1,018788 K·m³, consistente con el flujo donante y las temperaturas
finales celda a celda de una única caja MAC con geometría equivalente.
CFL máximo 0,04462. Cortar el paso produce intercambio cero; el campo
uniforme de 305 K conserva su temperatura y solo da velocidades de
redondeo. La prueba verifica el acoplamiento discreto en malla gruesa, no
la convergencia espacial ni la predicción de un recinto real.
