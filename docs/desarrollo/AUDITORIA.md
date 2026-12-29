# Auditoría técnica de forkairos v0.2.0rc1 (rama `v2`)

Fecha: 29-dic-2026. Corresponde al estado del código en el commit 38190db y siguientes.

## Alcance y método

La auditoría responde a la directiva del usuario «consolidación operacional, delimitación del
alcance y preparación para desarrollo humano paralelo». Se hizo con estas fuentes:

- la lectura del código;
- las importaciones entre módulos, obtenidas con `verification/module_graph.py`;
- los tests (`pytest -m "not network"`: 259 pasan, 2 se omiten y 4 de red quedan fuera);
- las verificaciones con datos reales de `verification/`.

**No se hizo ningún refactor masivo.** Los cambios de arquitectura que aparecen abajo son
**propuestas**: requieren la aprobación del usuario.

Los niveles siguen la directiva:

- **1 (núcleo):** adquisición, datos locales, selección espacial y temporal, caché,
  normalización, validación, faltantes, procedencia, formato intermedio y errores.
- **2 (integración):** modelos, remuestreo documentado y métodos existentes opcionales.
- **3 (experimental):** se conserva, pero no puede bloquear los niveles 1 y 2.

La interfaz gráfica (`app`) no es un nivel en sí: usa los niveles 1 y 2.

La naturaleza de cada pieza se clasifica así:

- **integración:** usa una herramienta o servicio existente;
- **reproducción documentada:** implementa un método publicado como está publicado;
- **adaptación:** parte de un método publicado y lo cambia; el cambio se declara;
- **desarrollo propio:** no hay método publicado detrás.

Las referencias con DOI están verificadas en el capítulo de referencias del manual
(`docs/manual/sec_referencias.tex`, todas [C] al 29-dic-2026). Aquí se citan por autor y año.

## 1. Inventario por módulo

Leyenda:
- *Val.* es el estado de validación: **F** funcional (tests), **R** con datos reales
  (`verification/`), **M** compatibilidad con un modelo y **C** convención del proveedor
  comprobada.
- *Líneas* incluye comentarios y docstrings.

### Nivel 1: núcleo

| Módulo | Líneas | Responsabilidad | Dependencias externas | Implementación | Val. |
|---|---|---|---|---|---|
| `domain.py` | 62 | Cuenca o recuadro, con un margen (`buffer_km`) y el CRS | geopandas, shapely | completa | F |
| `vocabulary.py` | 126 | Variables canónicas: nombre, unidad, `standard_name` CF y rango aceptado | — | completa | F |
| `units.py` | 130 | Conversión a unidades canónicas; viento; saturación (Magnus sobre agua; IFS sobre agua, hielo y fase mixta); humedad relativa ↔ punto de rocío | numpy, xarray | completa | F, C |
| `schema.py` | 388 | Validación (rangos, paso, cobertura), versión de formato, historial por variable, `cf_encode`/`cf_decode` | numpy, pandas, pyproj, xarray | completa | F, R (cfchecker) |
| `provenance.py` | 132 | Registro JSON de procedencia: entradas con md5, configuración, notas y decisiones de escalamiento | — | completa | F |
| `io.py` | 240 | Lectura y escritura del formato intermedio; escritura atómica; escritura incremental; migración del formato 1 | netCDF4, xarray | completa | F, R |
| `adapters/base.py` | 334 | Lo común a los adaptadores: convenciones por proveedor (`CONVENTIONS`), período y marcas de tiempo, cobertura, recorte, variables derivadas | numpy, pandas, xarray | completa | F |
| `adapters/era5.py` | 339 | ERA5 desde el CDS (cola, reintentos, archivos mensuales) | cdsapi (requiere clave) | completa | F; **red sin test** |
| `adapters/era5_arco.py` | 365 | ERA5 desde la copia ARCO de Google (zarr público, lectura por fragmentos) | numcodecs, requests | completa | F, R (caché); uso en vivo 23 y 24-dic-2026 desde la app, sin test de red |
| `adapters/ecmwf_open.py` | 445 | ECMWF HRES desde ECMWF Open Data (GRIB por rangos de bytes, pasos de 3 h) | eccodes, requests | completa | F, R, C (red, 29-dic-2026) |
| `adapters/open_meteo.py` | 268 | Open-Meteo, archivo y pronóstico; caché en disco | requests | completa | F, R, C (solo el modelo `era5`) |
| `adapters/local.py` + `products/*.yaml` | 200 | NetCDF local descrito por un YAML de producto (nombres, unidades, convenciones) | pyyaml | completa | F, R (HRES-MBCn) |
| `dem.py` | 320 | Descarga de DEM (Copernicus GLO-30/90, NASADEM, AW3D30) reproyectado, con licencia y DOI en la procedencia | rasterio, pyproj | completa | F, R (red) |

Todos son **integración** de servicios y formatos existentes, y siguen las convenciones de cada
proveedor (ECMWF; Hersbach et al. 2020; Zippenfenig 2024 para Open-Meteo). Hay dos excepciones:

- `units.py` reproduce fórmulas publicadas: Alduchov y Eskridge 1996, y la documentación del IFS
  (ECMWF 2021).
- `schema.py` y `provenance.py` son **desarrollo propio de infraestructura**, no de método.

Ninguno tiene problemas de licencia. Las dependencias son libres:
- cdsapi, eccodes y numcodecs con licencia Apache-2.0;
- xarray, requests y pyyaml con licencias permisivas.

Los datos tienen sus propias licencias:
- ERA5 y HRES Open Data: licencia Copernicus/ECMWF, CC BY 4.0;
- Open-Meteo: CC BY 4.0, con límites de uso gratuito;
- DEM: con atribución, que el módulo registra.

### Nivel 2: integración con modelos y métodos opcionales

| Módulo / pieza | Líneas | Responsabilidad | Naturaleza | Referencias | Val. |
|---|---|---|---|---|---|
| `regrid.py` | 131 | Remuestreo lat-lon → lat-lon (conservativo para la precipitación, bilineal para el resto), sin física | reproducción (remapeo conservativo de primer orden) | — | F |
| `scaling/target.py` | 157 | Objetivo: grilla proyectada desde un DEM, o puntos; pendiente, orientación, horizonte y factor de cielo visible | reproducción | Dozier y Frew 1990 | F, R |
| `scaling/solar.py` | 84 | Posición solar, media del intervalo, radiación al tope de la atmósfera | reproducción | Spencer 1971; Iqbal 1983; Kopp y Lean 2011 | F |
| `scaling/remap.py`: `conservative` | 131 (total) | Remapeo de la precipitación a la grilla proyectada, conservando la masa | reproducción | — | F, R |
| `scaling/methods.py`: temperatura y humedad desde niveles de presión | — | Interpolación vertical entre niveles (TopoSCALE) | reproducción | Fiddes y Gruber 2014; Filhol et al. 2023 (TopoPyScale, MIT) | F, R |
| `methods.py`: presión hipsométrica, humedad específica constante | — | Corrección por altura estándar | reproducción | — | F |
| `methods.py`: onda corta con terreno | — | Fracción difusa, haz sobre la ladera, sombras y cielo visible | adaptación (geometría media del intervalo) | Erbs et al. 1982; Fiddes y Gruber 2014 | F, R |
| `methods.py`: onda larga por altura (`elevation_emissivity`) | — | Término de nubes aditivo de TopoSCALE, con cielo visible | reproducción, con una **limitación conocida** (sección 3) | Konzelmann et al. 1994; Gubler et al. 2012; Fiddes y Gruber 2014 | F, R |
| `scaling/__init__.py` | 796 | Planificador (decide, por variable, si se escala y con qué método, y deja escrita la razón), ejecución por bloques, salida a archivo | desarrollo propio de infraestructura | — | F, R |
| `writers/chm.py` | 143 | Forzante CF para CHM 1.5 | integración | Marsh et al. 2020 | F, **M: igual al original; equivalencia con el CF que CHM 1.5.4 leyó y corrida pendientes** |
| `writers/musa.py` | 145 | Forzante, DEM y máscara para MuSA/FSM2 | integración | Alonso-González et al. 2022; Essery 2015 | F, **M preliminar** (open loop corto) |

### Nivel 3: experimental (se activa solo si el usuario lo pide)

| Pieza | Opción | Naturaleza | Por qué es experimental |
|---|---|---|---|
| `remap.bilinear_conserving` | `precipitation_remap="bilinear_conserving"` | desarrollo propio | No tiene referencia publicada. Conserva la masa por construcción, pero la media sobre una celda de origen no es su valor (está documentado en el módulo). |
| `methods.local_lapse_rate` | `lapse_rate="local"` | desarrollo propio | Regresión entre celdas del producto, con límites fijados sin referencia |
| `lapse_rate="levels_anchored"` | — | adaptación de TopoSCALE | Combina `tas` a 2 m con la diferencia entre niveles. No se ha validado contra observaciones. |
| `cloud_fraction_crawford_duchon` en medias diarias | `rlds_parameterization="crawford_duchon"` | adaptación | El método original es horario y se aplicó aquí a medias diarias |
| `precipitation_factor` | `precipitation_gradient=` | reproducción del `p_lapse` de CHM | El gradiente no tiene valor por defecto ni calibración |
| Emisividad de Gubler | `clear_sky_emissivity="gubler"` | reproducción | Es la alternativa a la de Konzelmann; no tiene validación local |

**Ninguna de estas piezas está activa por defecto** (`ScalingOptions`), y cada una se puede
desactivar. No bloquean los niveles 1 y 2.

### Interfaz

| Módulo | Líneas | Responsabilidad | Dependencias | Val. |
|---|---|---|---|---|
| `app/core.py` | 991 | Lógica de la app: proveedores, estimaciones, trabajos, series, exportaciones a CHM y MuSA | geopandas, rasterio, psutil | F (32 tests) |
| `app/ui.py` | 583 | Interfaz Streamlit | streamlit, plotly, PIL | F (se renderiza en el test) |
| `app/runner.py` | 103 | Proceso que ejecuta un trabajo (descarga y escritura) | — | F |
| `app/window.py` | 120 | Ventana de escritorio | ctypes (Windows) | manual |

## 2. Hallazgos

### 2.1 Complejidad innecesaria o concentrada

1. **`scaling/__init__.py` (796 líneas)** junta el planificador, la elección de métodos, el
   historial, la ejecución por bloques y la acumulación de diagnósticos. La complejidad viene de
   las reglas que hay que dejar escritas, no de la física.

   *Propuesta:* separar `plan.py` (decisiones y razones) de `run.py` (`_Run` y `_apply`) sin
   cambiar la API. **No se hizo.**
2. **`app/core.py` (991 líneas)** mezcla tres cosas:
   - lógica de interfaz (estimaciones, textos en español);
   - operaciones de biblioteca: `export_chm`, `export_musa` y `musa_grid` arman la grilla,
     escalan por bloques y escriben;
   - gestión de procesos.

   Sección 2.4.
3. `ScalingOptions` tiene 16 campos. Es manejable, pero la combinación de `lapse_rate`,
   `extrapolation_policy` y `rlds_method` produce muchas rutas. Están cubiertas por
   `test_scaling` (36 tests) y `test_pressure_levels` (16), pero no todas las combinaciones.

### 2.2 Duplicación

1. **Dos remapeos conservativos:** `regrid.conservative` (lat-lon → lat-lon, solapes separables
   exactos) y `scaling.remap.conservative` (lat-lon → proyectada, polígonos). La geometría es
   distinta y la duplicación está justificada, pero el concepto se repite. Conviene documentarlo
   en ambos (ya está en sus docstrings).
2. **`arco_cached`** está en tres scripts de `verification/`. No afecta al paquete.
3. El ensamblado `downscale` + `musa.write` existe en la API (`downscale_to_file` + `musa.write`)
   y en `app.core.export_musa`, con la grilla y la máscara de la cuenca. Esto es parte de 2.4.

### 2.3 Acoplamientos entre capas

`verification/module_graph.py` encontró cuatro importaciones invertidas, todas diferidas (dentro
de una función):

| Importa | Qué | Por qué es un acoplamiento | Propuesta |
|---|---|---|---|
| `schema` (núcleo) | `adapters.base.coverage_problems` | El núcleo depende de un adaptador | Mover `coverage_problems` a `schema` y dejar un alias en `base` |
| `io` | `adapters.base.coverage_problems` | ídem | ídem |
| `dem` (nivel 1) | `scaling.Target` (nivel 2) | Solo para `DemResult.target()`, una conveniencia | Dejarlo diferido (no carga `scaling` al importar) o moverlo a `Target.from_dem_result` |
| `provenance` | `schema` | Ciclo `schema ↔ provenance`, resuelto con importación diferida | Aceptable |

No hay acoplamiento entre el núcleo y lo experimental: el nivel 3 vive en `scaling` y solo se
alcanza por opciones.

### 2.4 Coherencia entre API y app

No hay una CLI: las entradas son la API de Python y la app. Tres operaciones solo existen en la
app:

- la grilla MuSA ajustada a la cuenca (`musa_grid`);
- la máscara de la cuenca;
- la exportación CHM con un gradiente elegido (`export_chm(lapse=...)`).

Un usuario de la API las arma a mano, como hacen los scripts de `verification/`.

*Propuesta:* un módulo de biblioteca `forkairos.export`, al que la app llamaría. **No se hizo**
porque es un cambio de arquitectura.

### 2.5 Comportamiento implícito

| Comportamiento | Dónde | Estado |
|---|---|---|
| `ScalingOptions(model="chm")` no escala nada | `scaling.plan` | Documentado en el código y en el manual |
| `rlds_method="auto"` (opcional desde el 29-dic-2026; el predeterminado es `"interpolation"`) elige entre altura y cielo visible, solo cielo visible o ninguna corrección según reglas | `scaling.plan` | Documentado; la decisión y su razón quedan en la procedencia |
| `extrapolation_policy="fallback"`: fuera de los niveles, usa el gradiente del producto o uno fijo | `scaling` | Documentado; queda en la procedencia |
| `relief_min_m=50`, `slope_min_deg=5`: por debajo, no se corrige | `ScalingOptions` | Son umbrales operacionales sin referencia, **[H]**, y figuran como tales |
| `fixed_lapse_rate=0.0065` K/m cuando no hay otra fuente | `ScalingOptions` | Es el valor de la atmósfera estándar, declarado en la procedencia |
| Las marcas de tiempo son el fin del intervalo; el período `start..end` va de `start 01:00` a `end+1 00:00` | `adapters.base.period_bounds` | Documentado en el formato 2; comprobado en CHM (mismas marcas que SnowDA7) y en MuSA |
| La dirección del viento indefinida (calma) es NaN; el escritor CHM falla salvo que se elija qué hacer | `writers.chm` | Explícito |

No se encontró ningún comportamiento silencioso que produzca resultados inválidos.
`downscale` valida su salida, y los escritores rechazan datos inválidos.

### 2.6 Hipótesis poco documentadas o interpretaciones probablemente erróneas

1. **Convención de precipitación de Open-Meteo:** se marcaba [C] por una comprobación en la que
   no llovió. Se corrigió a [H] (commit b20bf24).
2. **Humedad sobre niveles en ECMWF Open Data:** que use fase mixta es la convención documentada
   del IFS [H]; no se comprobó numéricamente.
3. **Presión superficial de Open-Meteo:** no es la del modelo (de 2,5 a 3,5 hPa menos que ERA5).
   Está documentado. Ningún método la usa para corregir por altura sin pasar por
   `pressure_hypsometric`.
4. **Onda larga por altura:** el término de nubes negativo viene del método (sección 3). Ya no
   produce resultados inválidos en silencio.
5. **Constantes de `local_lapse_rate` (−0,005 a 0,0098 K/m):** no tienen referencia. Son nivel 3.

## 3. Onda larga en Río Toro (directiva §6)

1. **Condiciones.** El caso se da en Río Toro el 12-sep-2026 a las 16:00, a 500 m, con ERA5 ARCO.
   En el objetivo, la humedad relativa a 2 m es del 0,02 %; en el origen es del 27,7 %, con
   262,6 K.
2. **Test reproducible.** `tests/test_longwave_limitation.py` lo reproduce: emisividad efectiva
   < 0,2 y rlds < 60 W m⁻², con Konzelmann y con Gubler.
3. **Origen.**
   - Los datos son un estado extremo legítimo del reanálisis: 0,11 % de humedad a 550 hPa.
   - Las convenciones no son la causa: la humedad está sobre agua, comprobado.
   - El **método** sí lo es: el término de nubes de TopoSCALE (todo cielo menos cielo despejado)
     es negativo en el 55 % de los valores con Konzelmann y en el 30 % con Gubler. Se traslada
     sin recortar, como en TopoPyScale.
   - Detalle en `verification/results/lw_origin.json`.
4. **Exportación válida sin el método.** Con `rlds_method="sky_view"` o `"interpolation"`
   septiembre se escribe válido (rlds de 104,9 a 293,1).
5. **Opcionalidad.** El método es opcional y, desde la revisión del 29-dic-2026, no se aplica por
   defecto (`rlds_method="interpolation"`); está documentado. Si da un valor inválido, el
   proceso se detiene: no escribe ni deja archivos parciales, y la nota de procedencia lo
   explica.
6. **Alternativas reconocidas** (no se implementaron; requieren la aprobación del usuario porque
   cambian la física):
   - recortar el término de nubes a ≥ 0;
   - usar la emisividad todo cielo del origen sin descomponerla;
   - una parametrización de onda larga dependiente de la nubosidad (p. ej. con la fracción de
     nubes de Crawford y Duchon, que ya existe como opción).

## 4. Recomendaciones (ordenadas)

| # | Recomendación | Tipo | Estado |
|---|---|---|---|
| 1 | Escritura atómica de todos los archivos | corrección acotada | **hecha** (38190db) |
| 2 | Convención de precipitación de Open-Meteo a [H] | corrección | **hecha** (b20bf24) |
| 3 | Mover `coverage_problems` a `schema` | arquitectura menor | propuesta |
| 4 | `forkairos.export` con la lógica de exportación de la app | arquitectura | propuesta |
| 5 | Separar planificación y ejecución en `scaling` | arquitectura | propuesta |
| 6 | Tests de red para ARCO (un día) y CDS (requiere clave) | verificación | propuesta; el de CDS requiere autorización |
| 7 | Decidir la alternativa para la onda larga por altura (sección 3) | física | requiere la decisión del usuario |
| 8 | Corrida CHM según `verification/chm/PROCEDURE.md` | verificación | requiere la autorización del usuario |
