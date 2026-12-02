# ThermoFlow

Laboratorio web de dinámica de fluidos y transferencia de calor. Primer caso: recinto cerrado adiabático (solución analítica 0D, no CFD).

## Desarrollo

Node.js 22, `npm ci`, `npm run check`, `npm run serve`. Abrir http://127.0.0.1:4173/thermoFlow/. Las pruebas de navegador requieren `npx --no-install playwright-core install chromium` (en Linux CI, añadir `--with-deps`); después `npm run test:browser`. `npm run experiment` escribe CSV/JSON en artifacts. Tras publicar, ejecutar la misma prueba contra la web con BASE_URL=https://jonamarti.github.io/thermoFlow/ npm run test:browser.

## Publicación

En Settings → Pages → Build and deployment → Source, seleccionar GitHub Actions. El workflow Check and publish publica dist únicamente desde main después de validar. Si se configura Pages después de una ejecución fallida, ejecutar el workflow manualmente desde main. URL prevista: https://jonamarti.github.io/thermoFlow/. No se confirma disponibilidad hasta verificar el despliegue. Todos los recursos de ejecución son relativos y se empaquetan localmente (sin CDN). Las capturas y resultados se guardan en Actions. Tras el deploy, el job verify-live comprueba que version.json corresponde al SHA publicado (con reintentos limitados), repite el smoke de Chromium sobre la URL pública y genera published-site-evidence. Si Pages no está habilitado o la fuente no es GitHub Actions, el job deploy falla con diagnóstico explícito; no se intenta eludir la configuración de administrador. Consulta version.json para identificar la versión pública. Una prueba local verde no equivale a un despliegue verificado.

## Alcance

Paredes, techo, suelo, puerta y ventana idealmente impermeables y adiabáticos. Cambiar exterior no modifica temperatura interior ni reinicia el reloj; reiniciar aplica el interior inicial. El corte 3D es únicamente visual. Las aberturas dinámicas y el campo espacial se implementarán en fases posteriores.

Consultar AGENTS.md, docs/architecture.md y docs/physics/sealed-room.md. En esta primera sección vertical usamos TypeScript estricto para dominio, física, simulación y UI, módulos ES nativos y un adaptador gráfico JS aislado en vez de añadir Vite/workspaces prematuramente. Node test sustituye provisionalmente Vitest; el empaquetado estático mínimo utiliza tsc y copia de recursos. Pendiente completar lint/formato, tipado de Three.js y demás requisitos de #1; no se declara M00 completo.
