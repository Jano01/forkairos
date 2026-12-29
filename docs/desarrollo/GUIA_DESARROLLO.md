# Guía técnica para el desarrollo humano de forkairos

Esta guía es para quien vaya a estudiar, revisar o reimplementar forkairos por su cuenta (la
línea B de la directiva del 29-dic-2026). Describe la versión 0.2.0rc1, rama `v2`.

Los otros documentos de esta carpeta:
- el inventario por módulo y los hallazgos están en `AUDITORIA.md`;
- el estado de validación y los criterios de aceptación están en `VALIDACION.md`.

El método de cada corrección está en el manual (`docs/manual/forkairos_manual.pdf`).

## 1. Qué es y qué no es forkairos

forkairos **adquiere, prepara y entrega** forzantes meteorológicos. No es una metodología nueva
de reducción de escala. Su valor está en que:

- convierte cada producto soportado (y los que se agreguen con un adaptador) a un **formato intermedio único** con convenciones explícitas;
- **deja escrito** qué se hizo con cada variable y por qué;
- **rechaza** lo que no puede hacer bien, en vez de entregar algo silenciosamente malo.

Los métodos físicos son opcionales y, en lo posible, métodos publicados (TopoSCALE). Los
desarrollos propios están marcados como experimentales (`AUDITORIA.md`, nivel 3).

## 2. Mapa de la arquitectura

```
                  ┌──────────────────────────── núcleo (nivel 1) ───────────────────────────┐
 producto ──▶ adapters/{era5, era5_arco, ecmwf_open, open_meteo, local} ──▶ formato intermedio
 (servicio      │  base.py: período, cobertura, convenciones (CONVENTIONS), derivadas        │
  o archivo)    │  units.py · vocabulary.py · schema.py (validar, CF) · provenance.py · io.py│
                └─────────────────────────────────────────────────────────────────────────────┘
                                                   │
             ┌───────────── integración (nivel 2) ─┴──────────────────────────────────┐
             │ regrid.py (lat-lon → lat-lon, sin física)                               │
             │ scaling/: target (DEM, terreno) · plan + ejecución · methods · remap ·  │
             │           solar      ── opciones experimentales (nivel 3) por opción ── │
             │ writers/: chm (grilla nativa) · musa (grilla proyectada escalada)       │
             └─────────────────────────────────────────────────────────────────────────┘
                     dem.py (DEM para el objetivo)          app/ (interfaz: usa todo lo anterior)
```

**Diagrama de dependencias.** El diagrama completo sale de las importaciones:
`python verification/module_graph.py > grafo.mmd`, en formato Mermaid. Las flechas punteadas son
importaciones dentro de una función. Simplificado por capas:

```mermaid
graph LR
  vocabulary --> schema
  units --> adapters_base[adapters.base]
  vocabulary --> adapters_base
  schema --> adapters_base
  provenance --> adapters_base
  domain --> adapters_base
  adapters_base --> era5 & era5_arco & ecmwf_open & open_meteo & local
  schema --> io
  provenance --> io
  io --> writers
  schema --> scaling
  units --> scaling
  io -.-> scaling
  scaling --> writers_note[writers: chm, musa]
  dem -.-> scaling
  scaling --> app
  writers --> app
  era5 & era5_arco & ecmwf_open & open_meteo & local --> app
```

Las cuatro importaciones invertidas, todas diferidas, están en `AUDITORIA.md`, sección 2.3.

## 3. Flujo de datos

1. **Dominio** (`Domain`): una cuenca (GeoDataFrame) o un recuadro, con un margen en km.
2. **Plan de descarga** (`adapter.plan`): una lista de `Request`, cada una con su archivo de
   caché. Las descargas escriben en `.part` y renombran al terminar.
3. **Lectura** (`adapter.from_files` o `fetch`):
   - nombres y unidades canónicas (`units.to_canonical`);
   - selección del período (`base.select_period`): marcas de `start 01:00` a `end+1 00:00`;
   - recorte (`base.select_domain`);
   - derivadas (`base.complete_derived`): humedad, viento;
   - atributos de período y base de humedad.

   El resultado es un `Fetched(ds, provenance)`.
4. **Validación** (`schema.validate`): rangos, paso constante, período completo, cobertura e
   historial. Los errores impiden escribir.
5. **Formato intermedio** (`io.write_intermediate`): NetCDF4, float32 comprimido, metadatos CF
   (`schema.cf_encode`) y `<archivo>.json` de procedencia.
6. **Elección de destino:**
   - **CHM:** `writers.chm.write` sobre la grilla nativa. CHM hace su propio escalamiento.
   - **MuSA/FSM2:**
     - objetivo `Target.from_dem` (grilla proyectada, terreno);
     - `scaling.plan` decide por variable;
     - `downscale_to_file` escala por bloques de `chunk_days`;
     - `writers.musa.write`.
   - **Otro destino:** el formato intermedio mismo, o `regrid` a otra grilla lat-lon.

## 4. Formato intermedio (versión 2), en resumen

El detalle está en el manual, capítulos 4 y 13.

- Dimensiones: `time` más `lat`/`lon` (producto), o `y`/`x` (grilla proyectada), o `point`.
  Si hay niveles de presión, también `plev`.
- Variables canónicas en unidades SI (`vocabulary.py`):
  `tas`, `hurs`, `tdps`, `pr`, `prsn`, `rsds`, `rlds`, `sfcWind`, `sfcWindDir`, `uas`, `vas`,
  `ps`, `orog`, `ta`, `hur`, `zg` y `tas_lapse_rate`.
- **Tiempo:** cada marca es el **fin** del intervalo. Los atributos `time_coverage_start`,
  `time_coverage_end` y `time_coverage_resolution` dan el período físico, y `time_bnds` lo hace
  explícito en CF.
- **Humedad:** `hurs` y `hur` sobre agua líquida. La base va en `forkairos_hurs_basis` y
  `forkairos_hur_basis`, y solo cuenta como verificada si empieza por «liquid water».
- **Historial por variable:** `forkairos_history`. Escalar dos veces la misma corrección se
  rechaza.
- **Versión:** `forkairos_format = "2"`. Los archivos del formato 1 se rechazan
  (`IncompatibleFormat`), salvo que se migren con procedencia (`io.migrate_v1`).

## 5. Contratos de entrada y salida

| Etapa | Entrada | Salida | Garantías | Falla con |
|---|---|---|---|---|
| `adapter.fetch` | `Domain`, `start`, `end` (días), variables, niveles | `Fetched` | período completo; unidades canónicas; procedencia con md5 de los archivos | `ValueError` si el período está incompleto o falta cobertura; error del servicio con su mensaje |
| `io.write_intermediate` | dataset válido + `Provenance` | `.nc` + `.json` | escritura atómica; CF-1.7 | `ValueError` si el dataset es inválido |
| `io.open_intermediate` | ruta | dataset decodificado | formato 2 | `IncompatibleFormat` |
| `scaling.plan` | dataset, `Target`, `ScalingOptions` | decisiones con su razón y diagnósticos | no modifica datos | `ValueError` si una opción es imposible |
| `scaling.downscale_to_file` | dataset, `Target`, opciones, ruta | archivo + procedencia | igual a `downscale` en memoria (test); sin archivo parcial si falla | `ValueError` si la salida es inválida |
| `writers.chm.write` | dataset en lat-lon **no escalado** | NetCDF CF para CHM 1.5 | nombres, `standard_name` y unidades de SnowDA7 | rechaza grillas escaladas, direcciones indefinidas (salvo elección) y unidades no ASCII |
| `writers.musa.write` | dataset escalado en `y`/`x` | archivos por mes o día, DEM y máscara aparte | `date_ini` y `date_end` en la procedencia | rechaza datos inválidos o sin las variables de FSM2 |

## 6. Decisiones de arquitectura

Para cada decisión se indica dónde está escrita y si se escribió **cuando se tomó** o se
**reconstruye ahora** a partir del código y del historial.

| Decisión | Fuente | Momento |
|---|---|---|
| forkairos tiene un doble rol: producto propio y capa de forzantes de SPTC y SnowDA7. El núcleo no depende de ellos; los escritores viven en forkairos. | `docs/EVALUACION_v2.md` §6, FK-1 (el usuario, 22-dic-2026) | cuando se tomó |
| Rama `v2`; `main` queda como v0.1 | FK-2 | cuando se tomó |
| Open-Meteo como fuente secundaria | FK-3 | cuando se tomó |
| Código en inglés, documentos de método en español | FK-4 | cuando se tomó |
| Umbrales de «necesario» configurables | FK-5 | cuando se tomó |
| La cadena adaptador → formato intermedio → escritor | `EVALUACION_v2.md` §3 | cuando se tomó, como propuesta de v2 |
| Escalar «cuando se pueda y sea necesario», decidido y explicado por variable | `EVALUACION_v2.md` §4 | cuando se tomó |
| Implementación propia frente a TopoPyScale (M2a-3) | `EVALUACION_v2.md` §4.3 | cuando se tomó |
| Las 12 correcciones de estabilización (formato 2, marcas al fin del intervalo, viento, cobertura, extrapolación, historial, CF, escritura incremental, etc.) | manual, cap. 13; `CHANGELOG.md`; mensajes de commit F01–F12 | cuando se tomaron |
| `rlds_method`; escritura atómica; convenciones de Open-Meteo | commits de7576c, 38190db, 87386be y b20bf24 | cuando se tomaron |
| Unidades con tabla explícita, sin una biblioteca de unidades | docstring de `units.py` | **reconstruida** (está en el código, pero no hay un registro de la alternativa evaluada) |
| La app con Streamlit en un proceso aparte por trabajo | código de `app/`; FK-6 menciona la app | **reconstruida** en lo técnico |
| Caché por petición con el nombre derivado del área y las variables | código de los adaptadores | **reconstruida** |

## 7. Convenciones

- **Nombres:** las variables siguen CMIP/CF (`tas`, `pr`…). Las funciones y la API van en inglés.
- **Unidades canónicas:** K, %, kg m⁻² s⁻¹, W m⁻², m s⁻¹, grados desde el norte (de dónde viene
  el viento), Pa, m.
- **Tiempo:** UTC; la marca es el fin del intervalo.
- **Marcas de las referencias:** [C] comprobado, [H] hipótesis, [P] propuesta, [T] pendiente.
  Toda referencia lleva un DOI verificado.
- **Procedencia:** toda decisión que cambie datos queda en `provenance.notes` o en
  `provenance.scaling`, con su razón.
- **Errores:** si algo no se puede hacer bien, se lanza `ValueError` con un mensaje que dice qué
  pasó y qué hacer. No hay recortes silenciosos.
- **Commits:** un cambio por commit, con la trailer `Assisted-by` cuando hubo asistencia de IA
  (sección 13).

## 8. Métodos y referencias

Están en `AUDITORIA.md` (tablas de los niveles 2 y 3) y en el manual (capítulo 7 y
referencias). En resumen:

- **Integración:** adaptadores y escritores.
- **Reproducción de TopoSCALE:** Fiddes y Gruber 2014; la implementación de referencia es
  TopoPyScale, Filhol et al. 2023, MIT. Cubre la interpolación vertical desde niveles y la onda
  larga por altura.
- **Adaptaciones declaradas:** onda corta en la media del intervalo; Crawford y Duchon en medias
  diarias.
- **Desarrollos propios experimentales:** `bilinear_conserving` y `local_lapse_rate`.

## 9. Bibliotecas externas

| Biblioteca | Uso | Módulos | Obligatoria |
|---|---|---|---|
| numpy, pandas, xarray | arreglos, tiempo, datasets | casi todos | sí |
| netCDF4 | lectura y escritura NetCDF4 | `io` (vía xarray) | sí |
| geopandas, shapely | cuencas, polígonos de solape | `domain`, `scaling.remap`, `app` | sí |
| pyproj | CRS, transformaciones | `schema`, `scaling.target`, `writers.musa`, `dem` | sí |
| rasterio | lectura y escritura de DEM | `dem`, `scaling.target`, `app.core` | sí |
| scipy | interpolación, filtros | `scaling.remap`, `scaling.target` | sí |
| pyyaml | especificaciones de producto | `adapters.local` | sí |
| requests | HTTP | `era5_arco`, `ecmwf_open`, `open_meteo` | según el proveedor |
| cdsapi | CDS (requiere clave) | `era5` | solo para el CDS |
| eccodes | GRIB | `ecmwf_open` | solo para ECMWF Open Data |
| numcodecs | descompresión zarr | `era5_arco` | solo para ARCO |
| streamlit, plotly, PIL, psutil | app | `app` | solo para la app |

Las dependencias exactas están en `pyproject.toml`. Las verificaciones usaron entornos aislados
(`verification/README.md`).

## 10. Orden de estudio recomendado

1. `vocabulary.py` y `units.py`: qué es cada variable y cómo se convierte.
2. `adapters/base.py`, en particular `period_bounds`, `select_period` y `CONVENTIONS`: el tiempo
   y las convenciones.
3. `schema.py`: qué se considera válido; historial; CF.
4. `provenance.py` e `io.py`: cómo se guarda todo.
5. Un adaptador simple, `adapters/local.py` con `products/hres_mbcn_courard.yaml`. Después uno
   de red, `open_meteo.py`, y uno con descarga por fragmentos, `era5_arco.py`.
6. `writers/chm.py`: el destino más simple, sin escalamiento.
7. `scaling/target.py` y `scaling/solar.py`: la geometría.
8. `scaling/methods.py` con el manual (capítulo 7) y Fiddes y Gruber 2014 al lado.
9. `scaling/__init__.py`: primero `plan` (decisiones), después `_Run` y `_apply` (ejecución).
10. `writers/musa.py`, y al final `app/`.

## 11. Secuencia propuesta de revisión y reimplementación humana

El orden permite usar los tests existentes como especificación en cada paso.

| Paso | Componente | Criterio de término | Tests que deben pasar |
|---|---|---|---|
| 1 | `vocabulary`, `units` | conversiones idénticas | `test_units` |
| 2 | `schema` (validar, historial) | mismos informes | `test_schema`, `test_history`, `test_time_coverage`, `test_format_version` |
| 3 | `provenance`, `io` (incluida la escritura atómica e incremental) | archivos equivalentes, CF limpio | `test_provenance`, `test_cf`, `test_incremental`, `test_atomic` |
| 4 | `adapters/base` + `local` | mismo dataset desde el HRES | `test_adapter_local`, `test_spatial_coverage` |
| 5 | Un adaptador de red | mismo dataset desde la caché | `test_adapter_open_meteo` (o el de ERA5) |
| 6 | `writers/chm` | equivalencia con el forzante de SnowDA7 | `test_writers` (CHM), `verification/chm_forcing_equivalence.py` |
| 7 | `regrid` | — | `test_regrid` |
| 8 | `scaling/target`, `solar`, `methods` | mismos valores método a método | `test_scaling`, `test_pressure_levels`, `test_longwave_limitation` |
| 9 | `scaling` (planificador y ejecución) y `remap` | mismas decisiones y salidas | `test_scaling`, `test_remap`, `test_incremental` |
| 10 | `writers/musa` | MuSA lee el forzante | `test_writers`, `verification/musa_wsl` |
| 11 | `dem`, `app` | — | `test_dem`, `test_app` |

Una reimplementación no tiene que mantener la estructura interna, pero sí los contratos de la
sección 5 y el formato intermedio. Así sus archivos siguen siendo comparables con los actuales.

## 12. Competencias por componente

| Componente | Competencias |
|---|---|
| Adaptadores | APIs HTTP, GRIB/eccodes, zarr, NetCDF; convenciones de reanálisis y pronóstico (acumulaciones, marcas de tiempo, humedad sobre agua o hielo) |
| `units`, `schema` | meteorología de superficie, termodinámica de la humedad, convenciones CF |
| `scaling` | radiación en terreno complejo, gradientes verticales, interpolación espacial y conservación de masa, SIG (proyecciones, DEM) |
| Escritores | formatos de CHM y MuSA/FSM2; lectura del código de esos modelos |
| `app` | Streamlit, procesos, gestión de trabajos |
| Verificación | entornos aislados (conda, WSL), cfchecker, Slurm (NLHPC) |

## 13. Tests de regresión

259 tests sin red, en 24 archivos, más 4 de red (`-m network`). Por componente:

- adaptadores: 54;
- escalamiento: 36 de `test_scaling`, 16 de niveles, 10 de `remap`, 6 de onda larga;
- formato e infraestructura: `schema` 14, CF 6, historial 7, cobertura 11, escritura incremental
  y atómica 8, formato 6;
- escritores: 12;
- DEM: 8;
- app: 32.

Las regresiones más importantes son:

- `test_incremental`: incremental = en memoria;
- `test_cf`: cfchecker, si está disponible;
- `test_writers`: equivalencia con el formato de SnowDA7;
- `test_longwave_limitation`: el caso de Río Toro;
- `test_format_version`: rechazo del formato 1.

Las verificaciones con datos reales están en `verification/` y no corren en `pytest`.

## 14. Alcance verificable de la asistencia de IA

Hechos comprobables en el historial de git hasta el commit 38190db (29-dic-2026, 61 commits):

| Hecho | Cifra | Cómo comprobarlo |
|---|---|---|
| Commits con la trailer `Assisted-by: Claude Code (Anthropic)` | 35 | `git log 38190db --format=%B \| grep -c "^Assisted-by"` |
| Commits con `Co-Authored-By` de Claude | 7 | `git log 38190db --format=%B \| grep -ci "co-authored-by:.*claude"` |
| Commits sin ninguna de las dos marcas | 19 | — |

**Lo que estas cifras no dicen.** No permiten calcular una proporción de contribución humana:

- un commit marcado puede contener decisiones, correcciones y texto del usuario;
- un commit sin marca no prueba que no hubo asistencia;
- el tamaño de un commit no mide el trabajo intelectual.

Por eso no se da ningún porcentaje.

**Lo que sí está documentado como decisión del usuario:**
- las decisiones FK-1 a FK-6 (`EVALUACION_v2.md` §6);
- la elección del alcance y de las correcciones F01–F12;
- la elección de cuencas, productos y modelos;
- las restricciones de trabajo (no correr en NLHPC ni hacer push sin autorización, entornos
  aislados);
- la directiva de consolidación del 29-dic-2026.

Las ideas de fondo del proyecto son del usuario: el doble rol, escalar solo cuando se pueda y sea
necesario, y la procedencia explícita.

**Recomendación para la línea humana:** marcar en cada commit si hubo asistencia (`Assisted-by`)
y, en los commits humanos, no poner marca o usar una explícita como `Human-authored`. Así la
proporción futura sí será verificable.

## 15. Estrategia de ramas para el desarrollo humano (propuesta, no creada)

```
main ── v0.1 (público)
v2   ── línea operacional A: correcciones, mantenimiento → etiqueta v0.2.0
  └── human/<componente>  ← línea B: una rama por componente de la sección 11
```

- **La línea A sigue en `v2`.** La etiqueta `v0.2.0rc1` marca el punto de partida común.
- **La línea B usa una rama por componente**, creada desde `v0.2.0rc1` (p. ej. `human/units`,
  `human/schema`). Así se compara con la versión asistida en el mismo punto. La alternativa es
  un único `human/main` con un commit por paso.
- **Comparación:** los tests de `v2` en el estado de `v0.2.0rc1` son la especificación. Una rama
  humana se considera equivalente cuando pasa esos tests y, cuando corresponde, los scripts de
  `verification/`.
- **Integración:** cuando un componente humano sea equivalente o mejor, se integra a `v2` por un
  pull request, revisado como cualquier otro. Las correcciones operacionales de `v2` no esperan a
  la línea B. Si cambian un contrato, se anotan para que la línea B las incorpore.
- **Etiquetas:** `v0.2.0` sale de `v2`. Una versión con componentes humanos llevaría su propia
  numeración, p. ej. `v0.3.0`.
