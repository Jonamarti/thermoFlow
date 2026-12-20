# #4/#63 · Diagnostic temporal flows at fixed aperture faces

The test-only observer in `tests/unit/fixed-aperture-temporal-observation.test.mjs` observes committed, projected face velocities at the right
endpoint of each physical step. Opening identifier, face index/axis, area,
and outward orientation stay fixed for the duration. For each face,
\(F=A\,s\,u\), and the observer sums \(dt\max(0,F)\) and
\(dt\max(0,-F)\) as volumes. Do not recover face identity from height bins.

Report for each opening: cumulative inflow, outflow and outward net (m³),
half the time-average gross flow, half the gross flow of the time-averaged
signed flux, and their difference (m³/s). These half-gross indicators are
descriptive; when net flow is nonzero neither is automatically supply flow.
A tracer-derived exchange or a physical validation is a separate observable.

For a first contract, only consecutive fixed-topology, one-accepted/one-attempt
observations are supported. A request accepted internally in several steps
does not expose the intermediate fields in its final snapshot; reject it.
Do not sample render frames or add observers with external effects to the
solver loop (a later substep can roll back the entire interval).
The existing experiment's strict aligned clock provides a possible observation
point, without changing its default configuration or acceptance thresholds.

The focused sample uses unequal physical steps ending at 0.03125, 0.125,
0.1875, 0.3125 s. The two opening ledgers agree face sums to 1e-14 m³.
A synthetic reversal with unchanged per-band instantaneous inflow and outflow
distinguishes the two metrics: mean instantaneous half-gross 2 vs gross of
mean 0, while fixed direction gives 2 in both. Invalid count, retry, topology,
face input and nonfinite accumulation are rejected without advancing observer.
No new physical campaign; this is an observation contract, not validation.


## Relationship to validation evidence

Jiang and Chen (2003), Eqs. 9–10 ([author PDF](https://engineering.purdue.edu/~yanchen/paper/2003-3.pdf)),
provide distinct velocity-derived temporal operators. This note uses their
half-gross definitions as observation operators only. Their heated room and
finite exterior enclosure at quasi-steady conditions and their independent
tracer measurement do not match ThermoFlow's synthetic early transient.
Do not calibrate a discharge coefficient from this test. In particular,
a matched accumulated mass/volume ledger is not validation of the velocity
field or turbulence model. The isolated zonal reference and this observer
test answer different questions; neither replaces convergence, balances,
or the experimental checks in #4 and #63.
