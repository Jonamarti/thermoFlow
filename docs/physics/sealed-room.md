# Caso analítico de referencia: recinto adiabático (0D)

Supuestos: aire seco de masa fija, volumen fijo, temperatura uniforme inicial, propiedades constantes, ninguna fuente, intercambio de masa, trabajo o calor. La cara interior de todas las paredes, techo, suelo y elementos cerrados tiene flujo normal de masa y energía nulo. La primera ley da dU/dt = Qdot - Wdot = 0. Para aire ideal con cv constante, U = m cv T, por tanto dT/dt = 0. Exterior arbitrario, sin efecto en el balance.

Dimensiones 4 × 3 × 2.6 m (31.2 m³). Densidad de referencia 1.2 kg/m³; cv = 718 J/(kg K). Se usa masa constante de referencia para diagnósticos; no se resuelve presión ni variación de densidad. Temperatura interna en kelvin. La solución exacta no necesita discretización espacial ni restricciones de estabilidad; se conserva el estado y se avanza el reloj con segundos físicos. No hay proyección de presión. La variación de energía y caudal deben ser exactamente cero en este caso, no por una tolerancia ajustada. Verificación: exteriores -30 a 50 °C, 24 h, partición temporal, cambios exteriores, entradas inválidas y reinicio. Esto no es una validación de una vivienda real.

Geometría: 4 paredes, suelo, techo físicos; la visualización oculta techo y paredes próximas a la cámara sin modificar la física. Los marcos y el vidrio son representaciones visuales, no materiales con conductividad.

Próximos operadores: difusión espacial, proyección/momento, flotabilidad y condiciones de apertura según issues #2–#5. No activar aperturas antes de disponer de un modelo comprobable. La solución sellada seguirá siendo un caso de regresión independiente.
