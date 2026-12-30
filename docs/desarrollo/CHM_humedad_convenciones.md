# Humedad relativa en CHM 1.5.4: dos convenciones de saturación entre módulos

Nota para discutir con James McPhee y el equipo de CHM (30-dic-2026). Es un antecedente: no es
una línea de desarrollo de forkairos. forkairos no modifica CHM ni MeteoIO, y no corrige el
problema por su cuenta.

Marcas: [C] comprobado, [H] hipótesis, [T] pendiente.

## Resumen

CHM recibe la humedad como `rh` (%) en cada estación del forzante. Para pasar de `rh` a presión
de vapor y de vuelta, sus módulos no usan la misma presión de saturación:

- La interpolación de la humedad (`rh_from_obs`) y la radiación de onda larga (`Sicart_ilwr`)
  usan la de MeteoIO, que bajo 0 °C es **sobre hielo**.
- FSM y PBSM3D usan una saturación **sobre agua líquida**.

Un mismo `rh` representa entonces distintas cantidades de vapor según el módulo. Bajo 0 °C la
diferencia es del 5 % a −5 °C, del 10 % a −10 °C y del 22 % a −20 °C. Ninguna base para el `rh`
del forzante es correcta para todos los módulos a la vez.

## Evidencia

### Código

CHM 1.5.4, etiqueta `1.5.4`, commit `eec931d` [C]:

| Módulo | Archivo (líneas aprox.) | Qué hace con `rh` | Saturación |
|---|---|---|---|
| `rh_from_obs` | `src/modules/interp_met/rh_from_obs.cpp` (68–118) | `e = rh/100 · e_s(T)` en cada estación; ajusta `e` contra la altitud; interpola `e` a cada cara (IDW); vuelve a `rh` con la `T` de la cara; limita a 10–100 % | MeteoIO |
| `kunkel_rh` | `src/modules/interp_met/kunkel_rh.cpp` (92–93) | limita a 10–100 % | — |
| `rh_no_lapse` | `src/modules/interp_met/rh_no_lapse.cpp` (69–70) | limita a 10–100 % | — |
| FSM | `src/modules/fsm.cpp` (~235) | `Qa = rh/100 · Qs` | Magnus sobre agua |
| PBSM3D | `src/modules/PBSM3D.cpp` (775, 927) | sublimación del transporte por viento | `saturatedVapourPressure` de `physics/Atmosphere.cpp`, sobre agua |
| `Sicart_ilwr` | `src/modules/Sicart_ilwr.cpp` (55–57) | presión de vapor para la emisividad | MeteoIO |
| `Walcek_cloud` | `src/modules/Walcek_cloud.cpp` (86–93) | acota `rh_700` a 0–1 | — |

Las líneas son aproximadas: conviene revisarlas con el equipo de CHM. `Kunkel_monthlyTd_rh` no
se leyó en detalle [T].

### La biblioteca compilada

En NLHPC, el módulo `chm/1.5.4-mpi-zen4-j` enlaza MeteoIO 2.8.0 (`ldd` del ejecutable). Se
llamó a `Atmosphere::vaporSaturationPressure` de esa misma biblioteca por ctypes, a −10 y
−20 °C [C]; el valor a −5 °C es de la réplica descrita abajo:

| T | MeteoIO | Sobre agua | Razón agua/MeteoIO |
|---|---|---|---|
| −5 °C | 401,6 Pa (réplica) | 421,9 Pa | 1,051 |
| −10 °C | 259,574 Pa | 286,8 Pa | 1,105 |
| −20 °C | 102,806 Pa | 125,8 Pa | 1,224 |

La columna sobre agua usa la saturación de forkairos: la forma de Magnus de Alduchov y
Eskridge (1996), doi:10.1175/1520-0450(1996)035<0601:IMFAOS>2.0.CO;2 [C]. Bajo 273,16 K,
MeteoIO usa los coeficientes de Magnus sobre hielo. `forkairos.writers.chm.meteoio_saturation`
reproduce la función de MeteoIO con un error menor a 2e-3 Pa (prueba
`test_meteoio_saturation_matches_the_compiled_library`).

## Consecuencias

forkairos calcula `rh` sobre agua líquida a toda temperatura: desde la humedad específica
(`Q2` de WRF-SAAG, que no tiene base de saturación) o desde el punto de rocío (ERA5, HRES).
Es la base por omisión de todos sus forzantes de CHM.

**Con `rh` sobre agua (omisión de forkairos):**
- FSM y PBSM3D reciben aproximadamente el vapor del producto.
- La interpolación de `rh_from_obs` y `Sicart_ilwr` trabajan con menos vapor: 4,8 % menos a
  −5 °C, 9,5 % a −10 °C y 18,3 % a −20 °C.
- En la interpolación, el ajuste de `e` contra la altitud y la conversión de vuelta en cada cara
  usan la misma saturación de MeteoIO. Por eso el `rh` de la cara queda cerca del de las
  estaciones, pero no es exactamente el que daría la base sobre agua [H].

**Con `rh` sobre la base de MeteoIO** (`chm.write(rh_basis="meteoio")`, experimental, solo si
se elige explícitamente):
- la interpolación y `Sicart_ilwr` recuperan la presión de vapor del producto;
- FSM y PBSM3D reciben más vapor: 10,5 % más a −10 °C y 22 % a −20 °C;
- además se alcanza antes el límite de 100 % en las caras.

**Sobresaturación.** CHM limita `rh` a 100 % en las caras. El vapor sobre la saturación del
producto, que en WRF-SAAG llega a `rh` de 164 % en junio de 2020, se pierde en el modelo con
cualquier tratamiento del forzante.

### Corridas de comparación

Caso W, El Yeso, 17–19 de junio de 2020, 88 872 caras; datos en
`verification/results/chm_humidity_preserve.json` [C]. El forzante con `clip` (`rh` ≤ 100 %) y
el con `preserve` (`rh` hasta 134,7 %) dan:

| | `clip` | `preserve` |
|---|---|---|
| Caras-hora con `rh` = 100 % | 8,0 % | 8,6 % |
| `rh` máximo en las caras | 100 % | 100 % |
| SWE medio final | 134,81 mm | 134,79 mm |
| Sublimación media acumulada | −52,47 mm | −52,45 mm |
| Transporte por viento | 8,14 mm | 8,12 mm |

En el balance del dominio la diferencia es menor al 0,02 %. Ambas corridas usan la base sobre
agua, así que no miden el efecto de la base. Ese efecto no se ha corrido: compararía la omisión
con `rh_basis="meteoio"` [T].

## Preguntas para el equipo de CHM

1. ¿Qué base espera CHM en el `rh` del forzante: agua o la de MeteoIO?
2. ¿Es intencional que FSM y PBSM3D usen la saturación sobre agua mientras la interpolación usa
   la de MeteoIO?
3. ¿Se podría interpolar directamente la presión de vapor o la humedad específica, en vez de
   `rh`, para que la base dejara de importar?
4. El límite de 10 % en las caras, ¿tiene una razón física o numérica?

## Qué hace forkairos

- Escribe `rh` sobre agua por omisión.
- Ofrece `rh_basis="meteoio"` como alternativa experimental, elegida explícitamente en la API,
  la línea de comandos y la aplicación. La procedencia registra el factor aplicado y los valores
  que quedan sobre 100 %.
- No toca el formato intermedio ni los datos descargados.

Decisión del usuario, 30-dic-2026.
