# ThermoFlow — instrucciones para agentes y contribuidores

## Objetivo y fuentes de verdad
- Laboratorio web interactivo de física de viviendas: diseño 3D, ventilación, transporte de calor y futuras extensiones. La visualización representa resultados calculados; no simula física por su cuenta.
- Leer este archivo, [arquitectura](docs/architecture.md) y la issue vigente antes de tocar código. Las issues son el plan temporal; los contratos, decisiones (ADR), documentación de uso y métodos validados permanecen en el repo.
- Priorizar corrección física, verificabilidad y mantenibilidad sobre gráficos y optimización prematura. No declarar precisión predictiva sin validación experimental.

## Estructura y límites
- Monorepo TypeScript estricto, nombres de código en inglés, documentación técnica legible. Usar paquetes con APIs públicas explícitas; prohibir dependencias circulares y accesos a internals entre paquetes.
- Núcleo de física puro, independiente de DOM, Three.js, UI, almacenamiento, red y GPU. CPU de referencia antes de acelerar. Backend GPU intercambiable por contrato; no duplicar lógica de dominio.
- Separar documento de edificio, condiciones de escenario, estado físico transitorio, malla, planificación temporal y renderizado. La UI envía comandos tipados y consume snapshots; nunca muta arrays del solver.
- Módulos físicos con dependencias explícitas, configuración y pruebas aisladas. Rechazar combinaciones inválidas. Deshabilitar un módulo no deja fuerzas, fuentes, eventos ni datos obsoletos. No multiplicar abstracciones sin un caso real.
- Evitar singleton global mutable, constantes mágicas, funciones gigantes, cálculos en componentes UI y callbacks ocultos. Usar unidades SI internamente (K, m, s, Pa, kg); convertir °C y otras unidades en los límites.

## Matemática y reproducibilidad
- Documentar ecuaciones, supuestos, condiciones de contorno, discretización, estabilidad, tolerancias y fuentes antes de implementar cada operador. No introducir aproximaciones ad hoc para obtener una imagen bonita.
- Usar pasos temporales físicos, independientes de FPS; respetar CFL/difusión y criterio de convergencia. Informar dt, residuales, balance de masa/energía y celdas no finitas. Si no converge o falla estabilidad, detener/marcar resultado inválido; no ocultar con clamps arbitrarios.
- CPU Float64 de referencia, orden de operaciones estable; semillas explícitas solo si necesarias. Repeticiones CPU en mismo entorno reproducibles; paridad GPU Float32 por tolerancias justificadas, no igualdad bit a bit.
- Cada nuevo operador: test unitario, solución analítica/manufacturada cuando exista, conservación y convergencia de malla/tiempo; distinguir verificación numérica y validación física. Baselines versionadas, con origen, unidades, tolerancias y procedimiento reproducible. No ajustar baselines/tolerancias para hacer verde una regresión.
- Cambios de aberturas: comandos en límites de paso, actualización local de coeficientes/máscaras y nueva proyección de presión. Mantener campos y reloj. Resolver cambios de volumen conservativamente o declarar aproximación geométrica; no borrar temperatura/velocidad ni inventar caudales.

## Trabajo y revisión
- Un cambio cohesivo por rama/PR. Vincular issue, declarar alcance, supuestos, dependencias, pruebas, resultados, riesgos y limitaciones. No incluir cambios no relacionados.
- Ejecutar lint, formato, typecheck, unit/integration, build y casos físicos pertinentes. Agregar pruebas de regresión para bugs. Probar camino de error, no solo el feliz. No saltar checks ni marcar pruebas omitidas como aprobadas.
- CI obligatorio cuando esté implementado: CPU headless en runners estándar públicos, workflows de experimentos manuales/nocturnos con límites de duración y artefactos pequeños. GPU real opcional y explícitamente identificada; no confundir software rendering con validación en hardware.
- Dependencias justificadas y bloqueadas con lockfile; acciones con permisos mínimos, versiones fijadas (SHA cuando sea posible), no ejecutar código de PR no confiable con secretos ni usar pull_request_target para ello.
- No introducir datos de viviendas reales identificables, credenciales ni assets sin licencia en este repo público. No cambiar licencia, visibilidad, descripción, settings de facturación o protecciones sin autorización.
- No fusionar resultados que fallen criterios de aceptación. Documentar bloqueo y avanzar solo tareas independientes. No presentar documentación, mocks o artefactos sin verificar como implementación terminada.

## Definition of done
Código revisable y modular; pruebas y CI verdes relevantes; trazabilidad de ecuaciones/supuestos; diagnósticos y errores claros; documentación/ADR actualizados; evidencia reproducible (comandos, versión, configuración, métricas); issue actualizada; sin regresiones ni ocultación de fallos.
