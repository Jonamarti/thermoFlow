# ThermoFlow

Laboratorio web de dinámica de fluidos y transferencia de calor. Primer caso: recinto cerrado adiabático (solución analítica 0D, no CFD).

## Desarrollo

Node.js 22, `npm ci`, `npm run check`, `npm run serve`. Abrir http://127.0.0.1:4173/thermoFlow/. Las pruebas de navegador requieren `npx --no-install playwright-core install chromium` (en Linux CI, añadir `--with-deps`); después `npm run test:browser`. `npm run experiment` escribe CSV/JSON en artifacts. Tras publicar, ejecutar la misma prueba contra la web con BASE_URL=https://jonamarti.github.io/thermoFlow/ npm run test:browser.

## Publicación

En Settings → Pages → Build and deployment → Source, seleccionar GitHub Actions. El workflow Check and publish publica dist únicamente desde main después de validar. Si se configura Pages después de una ejecución fallida, ejecutar el workflow manualmente desde main. URL prevista: https://jonamarti.github.io/thermoFlow/. No se confirma disponibilidad hasta verificar el despliegue. Todos los recursos de ejecución son relativos y se empaquetan localmente (sin CDN). Las capturas y resultados se guardan en Actions. Tras el deploy, el job verify-live comprueba que version.json corresponde al SHA publicado (con reintentos limitados), repite el smoke de Chromium sobre la URL pública y genera published-site-evidence. Si Pages no está habilitado o la fuente no es GitHub Actions, el job deploy falla con diagnóstico explícito; no se intenta eludir la configuración de administrador. Consulta version.json para identificar la versión pública. Una prueba local verde no equivale a un despliegue verificado.

## Experimentos y arquitectura

`npm run check` comprueba también límites de importación entre paquetes y compila el núcleo sin DOM ni tipos de Node. Los contratos de dependencia se prueban mediante AST de TypeScript. Biome 2.3.8, fijado por versión y lockfile, añade lint de errores básicos y formato de TypeScript, JavaScript, CSS y JSON seleccionados. Ejecuta `npm run lint`, `npm run format:check` o `npm run format` (este último modifica archivos). `npm run check` incluye ambas comprobaciones. HTML, Markdown, YAML y package-lock.json no están sujetos aún al formato de Biome.

En Actions → CPU experiments → Run workflow se pueden configurar horas simuladas (1–168), paso temporal (divisor entero de 3600 s), temperatura interior (-30 a 50 °C) y temperaturas exteriores (1–16 valores distintos). El CLI acepta las variables EXPERIMENT_HOURS, EXPERIMENT_STEP_S, EXPERIMENT_INITIAL_C y EXPERIMENT_EXTERIORS_C. La ejecución por defecto conserva las 125 muestras de la primera versión; los barridos están limitados a 2 millones de avances. Los informes incluyen SHA, configuración, CPU, tiempos y balances. Este experimento analítico no mide rendimiento de CFD espacial. El workflow también ejecuta una configuración corta no predeterminada en PR que modifican el flujo de experimentos; las pruebas de integración comprueban los archivos CSV/JSON y el rechazo de entradas inválidas.

En el CI de PR, pages-status proporciona un informe de solo lectura de la configuración visible de Pages, los últimos workflows de main y los códigos HTTP de la URL pública y version.json. Una ejecución correcta del diagnóstico no prueba que el despliegue haya funcionado: consultar las conclusiones de deploy y verify-live, y el SHA servido. No se modifican permisos ni configuración del repo.

El banco de pruebas espacial sellado se ejecuta con `npm run experiment:diffusion` tras `npm run check`. Genera CSV/JSON con siete casos, conservación, convergencia espacial/temporal y campos finales calculados; la configuración y los criterios están en [docs/physics/diffusion-experiment.md](docs/physics/diffusion-experiment.md). Se ejecuta también en CI y no sustituye al experimento 0D. La aplicación publicada sigue mostrando el modelo analítico, no un campo CFD.

## Alcance

Paredes, techo, suelo, puerta y ventana idealmente impermeables y adiabáticos. Cambiar exterior no modifica temperatura interior ni reinicia el reloj; reiniciar aplica el interior inicial. El corte 3D es únicamente visual. Las aberturas dinámicas y el campo espacial se implementarán en fases posteriores.

Consultar AGENTS.md, docs/architecture.md y docs/physics/sealed-room.md. La decisión de conservar la herramienta estática actual, los módulos ES nativos, node:test y los límites de paquetes comprobados, en vez de migrar ahora a Vite, npm workspaces o Vitest, se documenta en [ADR-0001](docs/adr/0001-toolchain.md). El adaptador gráfico JS aislado sigue pendiente de tipado cuando se amplíe la interfaz del renderer.
