# ADR-0006 — Contrato de edición del constructor móvil

**Estado: propuesta para revisión · #150, épica #6.** Este corte documenta el diseño y comprueba límites de v1; no implementa el editor ni aprueba topología nueva.

## Una sola geometría

Se propone reutilizar las habitaciones rectangulares ortogonales de [ADR-0002](0002-building-geometry.md) como única geometría editable del MVP. Un proyecto de edición persistido envolvería el documento v1 validado y metadatos separados (nombre, uso de estancias y, cuando se implemente, acabados u orientación). Una propuesta incompleta durante el gesto, incluido el proyecto vacío, no es un BuildingDocument v1 listo para exportar. No serializar paredes derivadas ni render 3D como una segunda fuente de verdad.

```text
gesto móvil/teclado → comando tipado → propuesta temporal
   → derivación y validación v1 → commit de un estado válido → vistas 2D y 3D
                                         → persistencia local del proyecto
                                         → adaptador #161 → BuildingDocument / Scenario → simulación
```

El editor no escribe Scenario, malla, reloj ni campos físicos. Que el plano sea válido no autoriza a simularlo. Compatibilidad con cada backend y validación física son estados distintos. Una edición estructural no se ejecuta en una simulación activa: requiere malla y reinicio explícitos, o un remapeo conservativo validado en otro incremento. Un corte visual o una textura no cambia volumen, cierre ni condiciones físicas.

La alternativa de grafo planar permite perímetros en L, tabiques parciales y diagonales, pero exige detectar caras, cruces, huecos y volúmenes abiertos. Se aplaza a #160 con su ADR. Tampoco se añaden plantas, alturas por estancia o grosor físico en v1. #159 y #156 necesitan contratos explícitos; el adaptador debe rechazar lo no soportado, no aplanar plantas ni inventar propiedades térmicas.

## Comandos e identidad

- Familia propuesta de comandos discriminados por tipo: altas, bajas, traslado y redimensión de estancia; división/unión rectangular; alta/edición/baja de abertura. Los identificadores de estancia y abertura no dependen de su posición. Editar o trasladar no cambia el ID. Al dividir/unir, el comando declara qué IDs sobreviven o se crean y qué referencias necesitan resolución. La selección de un segmento derivado incluye la revisión a la que pertenece.
- **Previsualizar** contra una revisión de origen, sin escribir proyecto ni historial. **Cancelar** descarta la propuesta. **Confirmar** revisa origen, valida el documento completo y confirma un único gesto. Si la revisión ha cambiado, pedir una nueva previsualización, no aplicar el comando sobre otra geometría. Solape, abertura ambigua o fuera de límites dejan proyecto e historial intactos.
- **Undo/redo** se aplica al estado validado completo, incluidas las referencias. No recalcular un remapeo histórico ni generar IDs nuevos al deshacer. Una edición posterior invalida redo. #155 fija el presupuesto de historial y cómo se recupera el último guardado válido si falla el almacenamiento.
- Un segmento v1 tiene ID derivado `axis:coordinate_mm:start_mm:end_mm`, no es identidad persistente de una pared editable. Buscar correspondencia usando eje/soporte, adyacencias con lado, intervalo longitudinal absoluto y compatibilidad interior/exterior. Si hay una sola correspondencia que conserva la abertura completa, convertir su intervalo al offset desde el nuevo extremo bajo y volver a validar. No moverla al centro ni al segmento más cercano. Si el tramo cambia de posición, permitir traslado de la abertura sólo cuando el comando lo haya indicado explícitamente. Si la abertura cruza una subdivisión, no cabe, pierde su anfitrión o hay más de una correspondencia, devolver conflicto con el ID afectado; no borrar ni recolocar en silencio. Lo mismo rige para acabados de una cara cuando se implementen.

Un ID de segmento sin cambios tampoco garantiza identidad semántica. Si se
extiende una estancia hasta el otro lado de una pared del mismo tamaño, sus
coordenadas y su ID pueden seguir iguales, pero pasa de exterior a compartida.
V1 acepta una puerta en ambos documentos; antes de conservarla, el editor debe
detectar el cambio de adyacencias, informar del conflicto y requerir resolución
explícita. No usar la coincidencia del ID como atajo de remapeo.

En v1, para un eje y soporte fijos, los segmentos derivados se particionan por
los extremos ordenados y sus interiores no se solapan. Una abertura de ancho
positivo no puede caber completa en dos de esos segmentos; que sus extremos
toquen la unión sí es compatible si el intervalo completo pertenece a uno.
No tratar un cruce como dos candidatos válidos. La salida de conflicto
ambiguo sigue siendo parte del contrato para correspondencias candidatas
inconsistentes o para una futura topología; no relajar esa señal ni inventar
un segundo segmento v1.

### Ejes, límites y formatos

x este, y norte y z arriba; una planta z=0 y altura común en v1. Efectuar topología en milímetros enteros y entregar SI (m) al validador. Snap táctil de interfaz separado del contrato físico; la entrada exacta a milímetro no se redondea a la cuadrícula. Usar límites vigentes de v1 (128 estancias, 512 aberturas, coordenadas ±1000 m y dimensiones positivas hasta 1000 m). No confundirlos con límites de malla ni con capacidad del dispositivo. Guardado de editor versionado independiente, con migración explícita y rechazo de versiones desconocidas; no cambiar el esquema del solver ni las plantillas existentes. Versiones y longitud máximas del archivo local se cerrarán con #155 antes de persistir proyectos reales. Sólo fixtures sintéticas en el repositorio. Errores accionables propuestos: revisión obsoleta, geometría inválida, anfitrión ausente o ambiguo, abertura fuera de límites, formato o backend no admitido.

## Evidencia y salida de #150

La suite `tests/unit/editor-geometry-contract.test.mjs` caracteriza la base: ampliar una pared cambia su ID aunque la abertura pueda conservar su posición; un remapeo explícito conserva ID e intervalo; partir un borde en una unión T no permite pasar una ventana que cruza dos segmentos. También comprueba un cambio de adyacencia con ID idéntico y el límite de un hueco en una planta de cuatro estancias. La suite existente de plantillas sigue comprobando el round-trip canónico sin cambios. Estas pruebas no implementan el remapeo automático ni la máquina de transacciones. Antes de cerrar #150 quedan revisión del ADR y pruebas del contrato de comandos, identidad en edición, conflicto ambiguo y undo/redo. #151 y #162 necesitan el contrato mínimo de coordenadas y edición; después se pueden preparar piezas independientes según #6, sin bloquear la validación física.

## Comandos tipados de rectángulos v1 (borrador)

El módulo puro de aplicación `apps/web/src/editor/geometry-transaction.ts` usa
sólo los tipos y el validador geométrico del dominio. Acepta `resize-room`
para ancho y fondo (origen fijo), `add-room` para crear un rectángulo con ID
provisto y `remove-room` para una baja explícita. Los campos geométricos de
los comandos son mm enteros. Una baja de la última estancia devuelve
`LAST_ROOM`: un proyecto vacío no se finge un documento v1 válido. Se propone
además `move-room` para cambiar el origen absoluto sin redimensionar. En el
prototipo de contrato, por defecto no desplaza huecos. La lista opcional
`carryOpeningIds` autoriza sólo los huecos nombrados en una pared exterior
del propio recinto. Se conserva el mismo lado de ese recinto, su intervalo
relativo y sus propiedades; el intervalo absoluto y el apoyo se trasladan
en mm con el rectángulo. IDs desconocidos o repetidos son inválidos; un
hueco de otro recinto o de una pared compartida se rechaza explícitamente.
Los huecos no listados conservan su posición o bloquean toda la operación.

En particular, borrar o mover una estancia no convierte una puerta interior en
exterior ni una ventana exterior en un hueco interior en silencio. Si la nueva
geometría no da una pared única y compatible, se rechaza toda la edición
y permanece intacto el documento aceptado. La prueba de cuatro rectángulos
verifica identidad y round-trip del formato v1, no el guardado de proyecto.
No se conecta a páginas, persistencia, Scenario ni solver.


La propuesta contiene un documento completo validado e inmutable. El commit
puede adoptar esa misma instantánea validada sólo si sigue siendo una
propuesta viva de la revisión actual. Deshacer y rehacer restauran el
documento, no el token ni su revisión: una confirmación demorada sigue obsoleta
aunque Undo haya vuelto a los mismos bytes; ese rechazo tampoco consume Redo.
El resto de comandos, tamaño del historial persistido y revisión del ADR quedan
pendientes. No es el editor móvil ni habilita nueva topología.

### Desplazar un tabique compartido: alcance mínimo validable

Una selección de pared pertenece a la revisión desde la que se obtuvo. El
comando recibe el ID derivado y una coordenada perpendicular en mm; un solo
commit ajusta ambos rectángulos y conserva el contorno conjunto. Las aberturas
del tabique se desplazan únicamente con ese gesto explícito, sin cambiar sus
IDs, posición longitudinal, dimensiones ni sentido. Las de otras paredes
conservan su posición absoluta o bloquean el gesto si no caben o cambian de
soporte. Undo/redo restaura todo el conjunto.

El primer caso acepta sólo lados completos de dos rectángulos. No permite
colapsar habitaciones, arrastrar tramos parciales ni resolver encuentros con
una tercera estancia en la zona barrida. El rechazo no altera el plano ni el
historial. Sin interfaz táctil, nuevas paredes libres, persistencia, materiales
ni cambios en Scenario o el solver. No cierra #153 ni #154.
