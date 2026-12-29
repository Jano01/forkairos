# Estado de validación, limitaciones y criterios de aceptación (v0.2.0rc1)

Fecha: 29-dic-2026, rama `v2`. Las evidencias están en `tests/` (sin red) y en `verification/`
(datos reales, red, modelos). Cada resultado se marca según cómo se obtuvo:

- **[E] ejecutado:** se corrió y el resultado se guarda o se cita.
- **[A] espera autorización:** necesita el permiso del usuario (clúster, claves, descargas
  grandes).
- **[P] propuesta:** solo está planteado.

## 1. Categorías de validación (directiva §7)

| Categoría | Qué demuestra | Estado |
|---|---|---|
| **Funcional** | El flujo hace lo que dice: períodos, cobertura, caché, errores, escritura | [E] 259 tests; integración sin red con datos reales |
| **Convenciones meteorológicas** | Cada proveedor se interpreta bien: tiempo, acumulaciones, base de la humedad | [E] parcial: ERA5 (CDS = ARCO), ECMWF Open Data (GRIB 157), Open-Meteo `era5` (radiación y humedad); el resto [H] o [T] (sección 3) |
| **Numérica de transformaciones** | Conversiones y remapeos correctos: masa, unidades, ida y vuelta | [E] tests de unidades, `remap` y `regrid`; ida y vuelta idéntica; incremental = en memoria |
| **Compatibilidad de formato con modelos** | El modelo lee el archivo | MuSA [E] preliminar; CHM: equivalencia con su forzante [E], corrida [A] |
| **Científica de métodos** | El método representa bien la física | **No hecha** en forkairos: los métodos son publicados (TopoSCALE). Su limitación en aire muy seco está documentada. |
| **De resultados de simulación** | La simulación es realista | **Fuera del alcance** de forkairos (es de SPTC y SnowDA7) |

## 2. Demostración funcional, puntos 1 a 12

La numeración sigue el orden del flujo que pide la directiva, desde la definición de la cuenca
hasta los errores.

| # | Punto | Evidencia |
|---|---|---|
| 1 | Definición de la cuenca y del dominio, con margen | `test_domain`; casos El Yeso y Río Toro de `integration_offline.py` |
| 2 | Selección del producto, las variables y los niveles | Tests de adaptadores; app: `test_app` (proveedores, estimación) |
| 3 | Selección temporal: días completos, marcas al fin del intervalo | `test_time_coverage`; las marcas son iguales a las del forzante de SnowDA7 (`chm_equivalence`) |
| 4 | Selección espacial y cobertura | `test_spatial_coverage`; Río Toro: 2852 celdas en el objetivo, sin error de cobertura |
| 5 | Descarga y caché: reutilización y reproducibilidad | El Yeso: una segunda lectura de la caché da datos y atributos idénticos; `test_adapter_*` (planes, nombres de caché) |
| 6 | Datos locales | `adapters.local` con HRES-MBCn; `test_adapter_local` |
| 7 | Normalización: nombres, unidades, convenciones | `test_units`, `CONVENTIONS`; `om_conventions`, `eod_conventions` |
| 8 | Validación y faltantes | `test_schema`; un NaN dentro del dominio y un período incompleto son errores (F02, F06) |
| 9 | Formato intermedio y procedencia | `test_cf` (cfchecker: 0 errores), `test_provenance`, `test_history`; ida y vuelta idéntica |
| 10 | Escalamiento opcional por variable, con su razón | `test_scaling`, `test_pressure_levels`; Río Toro de abril a agosto |
| 11 | Escritura para los modelos | `test_writers`; MuSA (open loop); CHM (equivalencia) |
| 12 | Errores, interrupciones y descargas incompletas | `test_atomic` (escritura atómica, caché truncada); `test_incremental` (sin archivo parcial); descargas por `.part`; Río Toro en septiembre se detiene sin dejar parciales; `test_dem` (teselas ausentes) |

Volumen y memoria con datos reales: Río Toro, de abril a agosto, se escala por bloques con un pico
de 1148 MB en Python y escribe 263 MB. La exportación de la app a MuSA usa 966 MB con bloques de
31 días y 260 MB con bloques de 7, y da los mismos archivos.

## 3. Matriz de proveedores

| Proveedor | Autenticación | Test de red | Endpoint | Volumen del test | Convenciones | Estado |
|---|---|---|---|---|---|---|
| ERA5, CDS | clave CDS | **no hay** | `cds.climate.copernicus.eu` | — | acumulaciones de la hora que termina en la marca [C]; igual a ARCO [C] | sin test de red; correr uno requiere la clave y autorización [A] |
| ERA5, ARCO (Google) | ninguna | **no hay** (se usó en vivo el 23 y 24-dic-2026 desde la app) | `storage.googleapis.com/gcp-public-data-arco-era5` | — | como ERA5; humedad de niveles derivada con la saturación del IFS | test de un día [P] |
| ECMWF Open Data (HRES) | ninguna | `test_real_day_0p25` | `data.ecmwf.int` (y espejos) | 1 día, 700 hPa: ≈ 66 MB | pasos de 3 h [C]; `r` = GRIB 157 [C]; fase mixta [H] | [E] 29-dic-2026 (script equivalente) |
| Open-Meteo, archivo (`era5`) | ninguna | `test_real_era5_headwaters` | `archive-api.open-meteo.com` | 1 día, 4 nodos: decenas de kB | radiación de la hora anterior [C]; precipitación [H]; `hurs` sobre agua [C]; `ps` no es la del modelo | [E] |
| Open-Meteo, pronóstico (`ecmwf_ifs025` y otros) | ninguna | `test_open_meteo_ifs_levels_real` | `api.open-meteo.com` | 1 día, 3 niveles | `zg` crece al subir [C]; la base de la humedad no está verificada [T]; la de niveles no se usa | [E] |
| Datos locales (YAML) | — | — | — | — | las declara cada especificación; HRES-MBCn verificada contra el original | [E] HRES-MBCn; otros productos [T] |
| DEM (Copernicus, NASADEM, AW3D30) | ninguna (Planetary Computer: token SAS anónimo de corta duración, no se guarda) | `test_real_cop90` (solo Copernicus) | AWS Open Data; Microsoft Planetary Computer | bloques de una tesela GLO-90: unos MB | alturas sobre EGM2008 o EGM96, registradas | [E] Copernicus; NASADEM usado en vivo para Río Toro (24-dic-2026) |

**Estrategia mínima de red.** Los 4 tests de red usan servicios gratuitos y sin clave, con
volúmenes chicos; corren con `pytest -m network`. Faltan:
- **ARCO** (un día, unos MB): se puede añadir sin autorización especial [P].
- **CDS**: necesita una clave y una cola de horas. Se propone una prueba manual de un día con la
  clave del usuario, cuando la autorice [A].

**Cambios de interfaz.** Los adaptadores fallan con el mensaje del servicio:

- Open-Meteo: código HTTP y texto;
- CDS: rechazo de la cola;
- ECMWF: índice ausente.

No hay un monitoreo automático de cambios. Los tests de red, corridos de vez en cuando, cumplen
esa función.

## 4. Matriz de modelos

| Modelo | Escritor | Qué se demostró | Qué falta |
|---|---|---|---|
| CHM 1.5 (1.5.4 en el NLHPC; 1.4.5 ya no está) | `writers.chm` | Con el forzante original HRES-MBCn, forkairos da valor por valor el forzante CF con el que CHM 1.5.4 ya corrió (`chm-da`, julio de 2020). Nombres y `standard_name` son los de SnowDA7. | La corrida con un archivo de forkairos [A] (`verification/chm/PROCEDURE.md`). Confirmar la etiqueta `W m-2` de `Qsi`. Un forzante de otro producto (ERA5). |
| MuSA/FSM2 (v2.5.1, commit `caa6685`) | `writers.musa` | Open loop: 1 miembro, 9 celdas, 6 días, 144 pasos, sin NaN | Asimilación; dominio completo; período largo. Es compatibilidad preliminar, no validación científica. |
| Otros (CF genérico) | formato intermedio | cfchecker sin errores | — |

## 5. Inventario de limitaciones

| Limitación | Tipo | Dónde está documentada |
|---|---|---|
| La onda larga por altura (TopoSCALE) puede dar emisividad < 0,2 en aire muy seco; se detiene, no escribe | método (nivel 2, opcional) | `AUDITORIA.md` §3; manual, cap. 13; `test_longwave_limitation` |
| La temperatura desde niveles de presión no ve inversiones ni la capa límite | método | razón en la procedencia; manual |
| Extrapolación por encima o debajo de los niveles: umbrales operacionales, no físicos (500 m, 10 %) | operacional | `ScalingOptions`; CHANGELOG (F05) |
| `relief_min_m` y `slope_min_deg` son umbrales sin referencia [H] | operacional | `ScalingOptions` |
| El horizonte se calcula sobre el DEM promediado a la resolución del objetivo | método | `scaling/target.py` |
| Presión de Open-Meteo de 2,5 a 3,5 hPa más baja que ERA5 | proveedor | procedencia del adaptador; `om_conventions` |
| Humedad de Open-Meteo verificada solo para `era5` | proveedor | `open_meteo.HUMIDITY_CHECKED` |
| Humedad de niveles de Open-Meteo no verificada: no se usa para escalar | proveedor | F09 |
| Fase mixta de ECMWF Open Data [H] | proveedor | `CONVENTIONS` |
| `tracemalloc` no ve la memoria de HDF5/NetCDF | medición | `verification/README.md` |
| La app es la única que arma la grilla y la máscara de MuSA de la cuenca | API | `AUDITORIA.md` §2.4 |
| Sin test de red para el CDS ni para ARCO | verificación | sección 3 |

## 6. Clasificación de pendientes (directiva §13)

| Pendiente | Clase |
|---|---|
| — | **Bloqueantes del núcleo:** ninguno |
| Test de red de ARCO; prueba del CDS con clave | **Bloqueantes de proveedor:** no bloquean la v0.2.0, pero hay que marcar estos proveedores como «sin test de red» |
| Corrida de CHM con un forzante de forkairos | **Bloqueante de modelo** para declarar CHM «demostrado». La compatibilidad de formato ya está anclada por equivalencia. |
| Etiqueta `W m-2` de `Qsi` en CHM | **Bloqueante de modelo** (se resuelve con la misma corrida) |
| Memoria de HDF5 no medida; la app muestra una advertencia para grillas grandes | **Limitación operacional no bloqueante** |
| `forkairos.export` (API = app); separar el planificador; mover `coverage_problems` | **Mejoras futuras** |
| Onda larga por altura en aire muy seco | **Limitación de un método de nivel 2 opcional:** no bloquea porque se desactiva y nunca escribe en silencio. Elegir una alternativa es una decisión física del usuario. |
| `bilinear_conserving`, `local_lapse_rate`, `levels_anchored`, Crawford y Duchon diario | **Limitaciones experimentales** (nivel 3) |
| Humedad de los otros modelos de Open-Meteo; fase mixta de Open Data | **Limitaciones de proveedor no bloqueantes**, marcadas [H] o [T] |

## 7. Criterios de aceptación para la v0.2.0 estable

| # | Criterio | Estado |
|---|---|---|
| 1 | F01–F12 corregidos, con tests de regresión | cumplido |
| 2 | Tests sin red: todos pasan | cumplido (259) |
| 3 | Archivos del formato 1 rechazados, o migrados solo con procedencia | cumplido |
| 4 | CF verificado con un verificador independiente | cumplido (cfchecker 4.1.0) |
| 5 | Integración sin red con datos reales, reproducible | cumplido (`verification/results/integration_offline.json`) |
| 6 | Escritura atómica: sin archivos truncados ante interrupciones | cumplido (`test_atomic`) |
| 7 | Convenciones de cada proveedor marcadas [C], [H] o [T]; nada [H] presentado como [C] | cumplido (precipitación de Open-Meteo corregida a [H]) |
| 8 | MuSA lee y simula un forzante de forkairos | cumplido (preliminar) |
| 9 | CHM lee y simula un forzante de forkairos | **pendiente [A]** |
| 10 | Ningún método opcional produce resultados inválidos en silencio; todo método opcional se puede desactivar | cumplido (`rlds_method`, validación de la salida) |
| 11 | Verificaciones reproducibles en el repositorio, sin datos ni credenciales | cumplido (`verification/`) |
| 12 | Documentación (README, manual, CHANGELOG, `docs/desarrollo/`) al día | cumplido en esta versión |

La decisión sobre la onda larga ya **no** es un criterio para la versión estable. Desde que el
método se puede desactivar y nunca escribe en silencio, es una mejora de un método de nivel 2.
Si el usuario prefiere mantenerla como criterio, basta con volver a ponerla en esta tabla.

## 8. Próximos pasos priorizados

1. **[A]** Autorizar y correr el caso A de CHM (`verification/chm/PROCEDURE.md`), con CHM 1.5.4.
   Con el criterio 9 cumplido, se etiqueta `v0.2.0`.
2. **[A]** Autorizar el `push` de `v2` y de la etiqueta `v0.2.0rc1`.
3. **[P]** Añadir un test de red de ARCO de un día.
4. **[P]** Decidir la alternativa de onda larga (`AUDITORIA.md` §3.6), o dejarla como está, ya
   desactivable.
5. **[P]** Mejoras de arquitectura de `AUDITORIA.md` §4, puntos 3 a 5, una por commit y con
   aprobación previa.
6. **[A]** Prueba del CDS con la clave del usuario.
7. **[P]** Caso B de CHM (ERA5): requiere una descarga chica de ARCO sobre la extensión de la
   malla.
