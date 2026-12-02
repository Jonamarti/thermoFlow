# ADR-0004 — Synthetic templates and explicit legacy adapter

Status: proposed for M01 (#2). Data and geometry only; no new solver or UI.

## Catalogue
Five versioned synthetic examples are exported through the templates public API (TEMPLATES/getTemplate). A template combines separately validated immutable BuildingDocument and Scenario v1 documents, an ID, a name, an experiment purpose and a reference (null where no validated result exists). All use a ceiling of 2.6 m, a prescribed outdoor reservoir of 278.15 K (5 C), requested cell size 0.2 m, duration 3600 s and maximum step request 1 s. The last two settings do not assert numerical stability. The original sealed analytic experiment retains its own independent 24-hour configuration and baselines.

| ID | Plan area | Initial temperatures | Opening intent |
| --- | ---: | --- | --- |
| sealed-room-v1 | 12 m2 | 293.15 K | original closed window and door; zero flux |
| kitchen-v1 | 12 m2 | 293.15 K | one exterior tilt-turn window, casement mode pi/3, shutter raised |
| two-rooms-v1 | 21 m2 | 295.15 / 289.15 K | hinged interior door pi/2; no exterior aperture |
| cross-ventilation-v1 | 24 m2 | 293.15 K each | opposing exterior casements and connecting door pi/2; no wind prescribed |
| dwelling-v1 | 48 m2 | kitchen 294.15, living 293.15, bedroom 291.15, hall 292.15 K | kitchen tilt 0.2 rad; two interior doors open, bedroom door and other windows closed |

Only the sealed fixture has an analytic thermal reference: invariant temperature, zero mass exchange, zero energy error. The other four have geometry checks but no calculated/reference airflow or temperature evolution. Cross ventilation describes the aperture layout, not a guarantee of through-flow under a given pressure condition. M02 will start with sealed geometry; M03/M04 must validate open boundary physics before using open scenarios in a solver.

## Identity, cloning and import/export
Use cloneTemplate(templateId, newBuildingId) to construct independent canonical immutable documents, preserving room/opening IDs and initial conditions, assigning a non-catalogue building ID and explicitly rebinding the scenario's exact geometry key. The caller must ensure uniqueness among its own saved copies; there is no mutable global registry. Structural changes require revalidation and explicit rebinding. JSON import/export uses the existing domain serializers/parsers separately. This does not implement storage, an editor or a new format; unknown schema versions and invalid inputs remain rejected. No implicit migration.

## Legacy conversion
The SealedRoom v1 fixture and independent analytical simulation remain unchanged, including existing app/CLI imports and baselines. Its explicit adapter accepts only an adiabatic-impermeable single-room v1 with closed openings, at most one per north/west wall (the legacy renderer's supported layout). The new room occupies x=0..width, y=0..depth, z=0..height. The legacy renderer uses a signed centre-relative offset along each wall's local x axis; positive local x maps to east on north and north on west. Convert to the new low-coordinate opening edge: offsetM = wallLengthM/2 + legacyOffsetM - widthM/2. For the original fixture, north window offset is 1.25 m, west door offset is 1.17 m. Reject geometry that cannot be represented at v1 millimetre precision. Never silently relocate openings.

Legacy does not encode operation, hinge, swing or shutter capabilities: the explicit defaults are hinged doors, casement windows, hinge at start, inward swing, no shutter; all remain closed, so these defaults do not change the sealed physics. Initial/outdoor temperatures and mesh/time requests are mandatory separate adapter settings, not inferred from geometry. No reverse conversion or general automatic migration is provided: the old contract cannot represent multi-room/open scenarios. Future version migrations must be explicit, tested and preserve or report changes to physical semantics.

## Verification
Tests check all five plans independently (area/volume, shared walls, actual opening connectivity), scenario and building round-trips, exact reference/clone isolation, unsupported legacy inputs, centre-to-edge coordinate conversion and the sealed analytical invariant through the adapted dimensions/temperatures. This is domain verification and a legacy analytical regression, not spatial or experimental validation. UI gallery integration belongs to M05.
