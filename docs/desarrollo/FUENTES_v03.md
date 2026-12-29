# Ampliación de fuentes meteorológicas (etapa v0.3)

Rama `v0.3`, creada desde `v2` (d207ffc). La línea operativa `v2` y la etiqueta `v0.2.0rc1`
no cambian. Todo lo de esta etapa se midió o probó el 29-dic-2026.

Marcas: [C] comprobado (dato, archivo o prueba citada); [H] hipótesis; [T] pendiente.

Forkairos **entrega** los datos de cada fuente con su procedencia. No los combina ni los
corrige: MBCn, mapeo de cuantiles, el factor R1→v2.5, la serie WRF–ERA5–HRES y la corrección
de costuras quedan fuera de esta etapa.

## 1. Disponibilidad y acceso

| Fuente | Cobertura temporal | Grilla | Acceso que funciona hoy | Volumen |
|---|---|---|---|---|
| **WRF-SAAG** (NCAR GDEX d616000, doi:10.5065/6XQW-ZB02, CC BY 4.0) | 1999-12-31 23:00 → 2022-01-01 00:00, horario [C: primer y último archivo] | Lambert conforme, 1471 × 2027 celdas de 4 km, esfera de 6370 km [C: atributos] | HTTPS con rangos de bytes en `data.gdex.ucar.edu` [C]. THREDDS: catálogo 502, OPeNDAP 503; bucket AWS del registro: 404; Globus pide cuenta (no probado) | Archivo horario de 0,74–0,80 GB (217 variables). Con rangos de bytes: 1,2–3,2 MB por variable y hora, porque se baja un bloque entero de 1014 × 736 celdas |
| **CR2MET v2.5** (CR2, doi:10.5281/zenodo.7529682) | v2.5: 1960-01 → 2021-12; R1: 1959-02 → 2026-09; NRT: 2022-11 → 2026-12; best: 1959-02 → 2026-12 [C: listado del servidor] | Lat-lon regular de 0,05°, 800 × 220 celdas [C] | HTTPS `ftp.cr2.cl/download/cr2met/` [C] | Un archivo mensual nacional por variable: pr 10–22 MB, txn 21 MB, tmean/sf 11 MB |
| **HRES** (ECMWF Open Data, CC BY 4.0) | Espejo de Google desde 2023-07-12 (1267 días el 29-dic-2026) [C]; data.ecmwf.int guarda ~3 días | 0,25° y 0,1° (0,1° desde 2026-10-21) | Espejos Google y AWS con rangos de bytes [C] | 0,45 MB por campo a 0,25° (medido); ~1,5 MB a 0,1° |
| **ERA5** | 1940 → ~5 días atrás (ERA5T) | 0,25° | ARCO de Google (sin cuenta) [C]; CDS (con cuenta, en cola) | ver `era5_arco`, `era5` |

**Corrección a un antecedente.** Según `SPTC/docs/PROPUESTA_forzante_continuo.md`, el HRES
abierto "solo guarda los últimos días". Eso vale para data.ecmwf.int, no para los espejos,
que guardan historia [C]. Aun así conviene archivar por dos razones: los espejos no garantizan
cuánto tiempo guardan, y se quieren todos los plazos de pronóstico.

**Diferencias con el readme de CR2MET** [C: servidor 29-dic-2026]:
- el readme da v2.5 hasta 2021-01-01, pero hay archivos hasta 2021-12;
- R1 y best empiezan en 1959-02, no en 1960-01;
- NRT empieza en 2022-11, no en 2023-01;
- los archivos de `et0` se llaman `et0hsm`;
- `sf` (nieve) solo existe en v2.5, desde 1979-01.

El readme **no dice** la ventana del día (hora local o UTC, ni hora de cierre) [T].

## 2. Variables de WRF-SAAG (comprobadas en los archivos, no supuestas)

| Pedida | Campo del archivo | Estado |
|---|---|---|
| Temperatura | `T2` (K) | [C] |
| Humedad | `Q2` ("QV at 2 M", razón de mezcla kg kg-1) → `huss` = Q2/(1+Q2); `hurs` sobre agua líquida con `PSFC` y `T2` | [C] |
| Precipitación total | `PREC_ACC_NC` (mm en `PREC_ACC_DT` = 60 min; `CU_PHYSICS` = 0, así que no hay parte convectiva) | [C] |
| Nieve | `SNOW_ACC_NC` (mm en 60 min) | [C] |
| Viento | `U10`, `V10` relativos a la grilla; se rotan con `COSALPHA`/`SINALPHA` | [C] |
| Rapidez y dirección | derivadas de las componentes ya rotadas (`complete_derived`) | [C] |
| Presión | `PSFC` (Pa) | [C] |
| Onda corta | `ACSWDNB` + `I_ACSWDNB` × `BUCKET_J` (J m-2 acumulados) → diferencia horaria | [C] |
| Onda larga | `ACLWDNB` + `I_ACLWDNB` × `BUCKET_J` | [C: mismo mecanismo; no comparada aparte] |
| Elevación | `HGT` en `INVARIANT/wrfconstants_SAAG.nc` | [C] |
| No existen | `RAINNC`, `RH2`, `TD2`, `U10E` | [C] |

Convenciones comprobadas con datos reales en El Yeso, 2020-07-04
(`verification/results/wrf_saag_live.json`):

- **Ventana de la precipitación.** Durante la noche, bajo cero y sin derretimiento,
  `PREC_ACC_NC(t)` es igual al aumento del equivalente en agua de nieve `SNOW` entre t−1 y t
  (RMSE 0,013 mm). Desfasado una hora, el RMSE sube a 1,40 mm. Es decir, la hora que termina en
  el instante. La entrada al modelo de suelo (`ACRAINLSM + ACSNOWLSM`) coincide con
  `PREC_ACC_NC` en el mismo instante (diferencia máxima 0,03 mm): también se reinicia en cada
  salida.
- **Onda corta.** La media horaria del acumulado coincide con la media de `SWDOWN` en los
  extremos de la misma hora (RMSE 32 W m-2). Con la hora anterior el RMSE es 108 W m-2, y con la
  siguiente, 97 W m-2.
- **Rotación del viento.** El ángulo de `COSALPHA`/`SINALPHA` es la dirección del eje x de la
  grilla medida con `XLAT`/`XLONG` de celdas vecinas, con 0,04° de diferencia (9,4° con el signo
  contrario). Por eso Ue = U cos α − V sin α y Ve = U sin α + V cos α.
- **Grilla.** Las coordenadas Lambert que calcula forkairos coinciden con `XLAT`/`XLONG` con 2,3 m
  de diferencia.

**Observación, no validación.** Ese día la ventana de WRF-SAAG en El Yeso suma 110 mm, contra
42 mm de CR2MET v2.5 en la celda de la cuenca. Son grillas, escalas y probablemente ventanas
diarias distintas; forkairos no las compara ni las corrige.

## 3. Lo implementado

- **`adapters/wrf_saag.py`**:
  - `availability()` y `access_status()`;
  - lectura con `HttpSource` (rangos de bytes) o `LocalSource` (archivos ya bajados, en la
    estructura de GDEX, enteros o recortados);
  - la ventana de celdas del dominio más una celda;
  - caché por hora con escritura atómica, y revisión de la grilla de cada archivo;
  - rechazo si `CU_PHYSICS ≠ 0` o `PREC_ACC_DT ≠ 60`;
  - estimación del tráfico y tope `max_mb`;
  - salida en el formato intermedio, en la grilla nativa: dimensiones `y`/`x` en metros
    Lambert, `lat`/`lon` en 2D y atributo `crs` (cf_encode agrega la variable `crs`);
  - procedencia con la ventana, la proyección, el DOI y las convenciones.
- **`adapters/cr2met.py`**: producto de referencia, **no** el formato intermedio.
  - Hace: `availability()` (listado del servidor), `plan`/`download` por mes, recorte al dominio
    más una celda, caché, y `write()` a un CF NetCDF con su procedencia.
  - Conserva: diario, unidades nativas (pr en mm/day, temperaturas en Celsius) y la grilla de
    0,05°.
  - Registra: el MD5 y la URL del original, y la versión efectiva de cada mes (`v2.5_best`
    la toma de `original_file`).
  - No hace: completar variables, pasar a horario, ni aplicar factores entre versiones.
- **`hres_archive.py`**: archivo simple de corridas HRES.
  - Contenido y estructura: un `run.nc` por corrida con los campos tal como se publican
    (acumulados desde el inicio, nombres y unidades GRIB) y las coordenadas `init_time`, `step`
    y `valid_time`.
  - Manifiesto: lleva las entradas originales del índice, el MD5 de cada mensaje y el SHA-256 de
    `run.nc`, y se escribe al final.
  - Reanudación: por pasos en `partial/`.
  - Sin duplicados: se salta lo que ya está completo.
  - Bloqueo: archivo `.lock`.
  - Estados por corrida: `status` (completa, parcial o faltante) y `verify`.
  - Uso: `estimate` y una línea de comandos para cron o el Programador de tareas.
  - **No programa nada por sí solo.**
- **Guardas**: `scaling` y `regrid` rechazan una fuente proyectada con un mensaje que la nombra.
  Ver §6.

Dependencias: `pip install "forkairos[saag]"` (h5py, fsspec, aiohttp, requests) y
`"forkairos[cr2met]"` (requests). El archivo HRES usa `"forkairos[hres]"` (eccodes). No hay
dependencias nuevas obligatorias.

## 4. Matriz de proveedores y variables (v0.3)

Leyenda: ● nativa · ◐ derivada por forkairos · — no disponible.

| | tas | hurs | huss | tdps | pr | prsn | rsds | rlds | uas/vas | ps | orog | Paso | Grilla |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ERA5 (ARCO, CDS) | ● | ◐ | — | ● | ● | ● | ● | ● | ● | ● | ● | 1 h | 0,25° |
| HRES Open Data | ● | ◐ | — | ● | ● | ●¹ | ● | ● | ● | ● | ●¹ | 3 h | 0,25° / 0,1° |
| Open-Meteo `era5` | ● | ● | — | ● | ● | ● | ● | ● | ●² | ● | ● | 1 h | 0,25° |
| **WRF-SAAG** | ● | ◐ | ◐ | ◐ | ● | ● | ● | ● | ●³ | ● | ● | 1 h | 4 km Lambert |
| **CR2MET v2.5** (referencia) | tmin/tmax/tmean⁴ | — | — | — | ● (mm/día) | ● `sf` (solo v2.5) | — | — | — | — | — | 1 día | 0,05° |

¹ desde las fechas de `FIELD_FROM`/`OROG_FROM`. ² como rapidez y dirección. ³ rotadas a
este/norte. ⁴ CR2MET entrega temperaturas diarias, no `tas` horaria; no se convierten.

## 5. ERA5 y ERA5-Land: estado real

| Vía | Estado |
|---|---|
| ERA5 por ARCO (`era5_arco`) | Implementado y verificado con datos reales (`results/arco_live.json`) |
| ERA5 por CDS (`era5`) | Implementado. Pruebas sin red, con cliente simulado. La prueba real de un día está en la cola del CDS desde las 15:23 del 29-dic (pendiente) |
| ERA5 por Open-Meteo | Implementado y verificado (`results/om_*.json`) |
| ERA5 en archivos locales | Por `local` con una especificación YAML (convenciones según lo que declare la especificación) |
| ERA5-Land por Open-Meteo | Implementado, pero el servicio solo entrega temperatura y humedad; el adaptador falla y nombra lo que falta [C] |
| ERA5-Land por CDS | **No implementado** |
| ERA5-Land en archivos locales | **No sirve tal cual**: acumula desde las 00 UTC y el adaptador local solo entiende acumulados por intervalo |

**Estimación para ERA5-Land por CDS.**
- Pasos:
  - reutilizar el plan y la descarga de `era5` (otro conjunto de datos y la grilla de 0,1°);
  - desacumular desde las 00 UTC (el valor de las 00 UTC es el total del día anterior);
  - resolver la elevación (geopotencial invariante de ERA5-Land; su vía en el CDS queda [T]);
  - declarar en `provider_corrections` la corrección de altura que trae ERA5-Land, para no
    escalar dos veces [H];
  - pruebas sin red y una prueba real.
- Costo: unos 2–3 días de trabajo, más las esperas de la cola del CDS (hubo esperas de 5,5 h).

**Recomendación:** no incluirlo ahora. La cadena WRF-SAAG → ERA5 → HRES no lo necesita, y
ERA5 cubre la continuidad. Conviene retomarlo solo si 0,25° resulta demasiado grueso, y
después de decidir lo de grillas proyectadas (§6).

## 6. Grillas proyectadas: propuesta (requiere aprobación antes de implementarla)

**Estado actual** [C: pruebas `test_adapter_wrf_saag.py`].

| Pieza | ¿Acepta una fuente proyectada (y, x)? |
|---|---|
| Formato intermedio | Sí. `(y, x)` con `lat`/`lon` en 2D y `crs` ya era válido: escribe, valida, relee y conserva la procedencia |
| Selección del dominio | Sí. La ventana se elige con `XLAT`/`XLONG` |
| Escritor de MuSA | Sí. Escribiría la grilla nativa de 4 km con su CRS; usar MuSA a esa resolución es decisión del usuario |
| Escritor de CHM | No: exige `lat`/`lon` como dimensiones. Si CHM 1.5 acepta coordenadas 2D queda [T] |
| `scaling` | No: interpola con `da.interp(lat, lon)` y el remapeo de precipitación supone celdas lat-lon. Hoy rechaza con un mensaje claro |
| `regrid` | No: el solapamiento conservativo supone celdas lat-lon. Hoy rechaza con un mensaje claro |

**La observación que simplifica todo.** La grilla de masa de WRF es un ráster **regular en su
propia proyección**: tiene una transformación afín (x0, dx, y0, dy) y un CRS. Por eso no hace
falta ningún algoritmo nuevo.

**Propuesta.**

**A. `regrid` desde una fuente proyectada**, con `rasterio.warp.reproject` (GDAL; rasterio
ya es dependencia).
- Destino: una grilla lat-lon regular (por ejemplo la de CR2MET, o una de 0,04° para CHM) o
  una grilla proyectada de destino.
- Remuestreo:
  - `average` para pr, prsn, rsds y rlds. Promedia ponderando por la fracción de cada celda
    fuente [H: verificar en la versión de GDAL instalada con una prueba de conservación de
    masa];
  - `bilinear` para las variables de estado;
  - `sfcWindDir` y `tdps` se recalculan, igual que hoy.
- Área de las celdas: la nominal es dx·dy; la real en la Tierra es dx·dy / m², con el factor
  de escala `MAPFAC_M` que traen las constantes [H].
- Prueba de conservación: el total de precipitación sobre un polígono es el mismo antes y
  después, ponderado por el área real.
- Esfuerzo: ~1 día con pruebas.

**B. `scaling` desde una fuente proyectada.** Una rama según el tipo de grilla:
- se proyectan los puntos de destino al CRS de la fuente con `pyproj`;
- la interpolación bilineal se hace con `da.interp(y, x)`, el mismo operador sobre los ejes
  en los que la grilla es regular;
- `coverage` se calcula en x/y;
- para la precipitación, `remap.overlap` se generaliza a polígonos con `shapely`: las celdas
  de destino se transforman, densificadas, a la proyección de la fuente;
- el lapse rate y la radiación no cambian.
- Esfuerzo: ~2–3 días con pruebas.

**Qué no cambia:** el formato intermedio, los métodos físicos y los escritores. Ambas partes
tocan el código de `scaling` y de `regrid` en una rama nueva; por eso **no las implementé**.
Si se aprueba, propongo hacer primero A, que basta para exportar WRF-SAAG a CHM o compararlo
con CR2MET en una grilla común, y B después.

## 7. Archivo HRES: almacenamiento y tráfico

Prueba controlada (`results/hres_archive_live.json`):
- corrida 2026-12-28 00z, El Yeso, 0,25°, pasos 0–12 h, 8 variables;
- 40 solicitudes y 17,9 MB de tráfico;
- `run.nc` de 43 kB;
- una segunda actualización hizo 0 solicitudes;
- `verify` no encontró problemas;
- el día siguiente aparece como faltante.

Estimación para un año de El Yeso (30 celdas a 0,1°, 8 variables, corridas 00 y 12):

| Plazos | Almacenamiento (cota) | Tráfico |
|---|---|---|
| 0–144 h | ~65 MB | ~420 GB |
| 0–360 h | ~89 MB | ~730 GB |
| 0–144 h a 0,25° | ~40 MB | ~126 GB |

El almacenamiento es mínimo. El costo está en el **tráfico**: cada campo es un rango del GRIB
global, y eso no baja con un recuadro chico. Con varias cuencas en un mismo recuadro, el
tráfico es el mismo.

**Cómo dejarlo periódico (no activado).** Requiere tu autorización. Por ejemplo, en Windows:

```
schtasks /Create /SC DAILY /ST 09:00 /TN forkairos-hres /TR "python -m forkairos.hres_archive update C:\ruta\config.yaml --start 2026-12-01"
```

En Linux, con cron: `0 9 * * * python -m forkairos.hres_archive update /ruta/config.yaml --start 2026-12-01`.

## 8. Pruebas y verificaciones

| Tipo | Qué | Dónde |
|---|---|---|
| Funcionales (sin red) | WRF-SAAG: grilla, conversiones, baldes, rotación, lector por bloques contra h5py, caché, procedencia, ida y vuelta del formato, rechazos, guarda de escalado/regrid. CR2MET: listado, plan, composición de best, decodificación int16, caché, días o meses faltantes, grilla ajena. HRES: corridas y pasos, reanudación, sin duplicados, faltantes, bloqueo, integridad, línea de comandos | `tests/test_adapter_wrf_saag.py`, `test_adapter_cr2met.py`, `test_hres_archive.py` |
| Con datos reales | WRF-SAAG un día en El Yeso (~210 MB), CR2MET 7 meses (~130 MB), HRES una corrida (~18 MB) | `verification/providers_wrf_saag.py`, `providers_cr2met.py`, `hres_archive_live.py`; resultados en `verification/results/` |
| Validación científica | **No realizada** (fuera de alcance) | — |

## 9. Limitaciones

- **WRF-SAAG:**
  - Por los rangos de bytes, el tráfico depende del número de bloques, no del tamaño de la
    cuenca: ~18 GB por mes con las variables por defecto. `max_mb` (2000 por omisión) frena
    antes de descargar.
  - Un año completo (~185 GB) requiere tu autorización.
  - El acceso depende de un solo servidor (GDEX por HTTPS): THREDDS, OPeNDAP y AWS no
    respondieron.
  - No hay niveles de presión (solo se leen archivos 2D).
- **CR2MET:**
  - La ventana del día es [T].
  - Sus temperaturas diarias no se convierten a `tas` horaria.
  - No entra al formato intermedio ni a los escritores de CHM o MuSA: es una referencia
    aparte.
- **HRES:** se archivan solo variables de superficie (no niveles de presión); la orografía
  sale por `ecmwf_open`.
- **Grillas proyectadas:** sin escalado ni regrillado hasta aprobar §6.
- **GUI:** no se integró todavía. El flujo (cuenca → producto → periodo → variables →
  descarga → validación → exportación) depende de la decisión de §6, porque WRF-SAAG hoy no
  se puede escalar ni exportar a CHM. Agregar a la app una fuente que no llega a ningún
  modelo sería confuso.
