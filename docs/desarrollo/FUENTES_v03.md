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
| **HRES** (ECMWF Open Data, CC BY 4.0) | Ver «Historia de los espejos» abajo; data.ecmwf.int guarda ~3 días | 0,25° y 0,1° (0,1° desde 2026-10-21) | Espejos Google y AWS con rangos de bytes [C] | Medido: 0,42–0,45 MB por campo a 0,25° y 1,95 MB a 0,1° (índices incluidos) |
| **ERA5** | 1940 → ~5 días atrás (ERA5T) | 0,25° | ARCO de Google (sin cuenta) [C]; CDS (con cuenta, en cola) | ver `era5_arco`, `era5` |

**Corrección a un antecedente.** Según `SPTC/docs/PROPUESTA_forzante_continuo.md`, el HRES
abierto "solo guarda los últimos días". Eso vale para data.ecmwf.int, no para los espejos,
que guardan historia [C]. Aun así conviene archivar por dos razones: los espejos no garantizan
cuánto tiempo guardan, y se quieren todos los plazos de pronóstico.

**Historia de los espejos HRES** [C: listados y archivos, 29-dic-2026; `results/hres_archive_estimates.json`].
Lo más antiguo que se encontró no es una garantía de que siga disponible: los espejos no
declaran cuánto tiempo guardan.

| Espejo | Lo más antiguo encontrado | Formato |
|---|---|---|
| AWS (`ecmwf-forecasts`) | 2023-01-18 | 0,4° (`0p4-beta`) hasta 2024-01-31 |
| Google (`ecmwf-open-data`) | 2023-07-12, corrida 12z | 0,4° (`0p4-beta`) hasta 2024-01-31 |
| Ambos | 2024-02-01 | 0,25° (forkairos usa archivos completos desde 2024-03-06) |
| Ambos | 2026-10-21 | 0,1° |

El archivador y el adaptador leen 0,25° y 0,1°. El formato `0p4-beta` (2023) no está soportado.

Plazos publicados [C]: corridas 00 y 12 UTC de 0 a 144 h cada 3 h y de 150 a 360 h cada 6 h;
corridas 06 y 18 UTC de 0 a 144 h cada 3 h.

**Diferencias con el readme de CR2MET** [C: servidor 29-dic-2026]:
- el readme da v2.5 hasta 2021-01-01, pero hay archivos hasta 2021-12;
- R1 y best empiezan en 1959-02, no en 1960-01;
- NRT empieza en 2022-11, no en 2023-01;
- los archivos de `et0` se llaman `et0hsm`;
- `sf` (nieve) solo existe en v2.5, desde 1979-01.

**Ventana del día de CR2MET: no documentada [T].** Se buscó en:
- el readme del servidor (`readme.pdf`): no la menciona. Solo dice que `tmean` combina las
  extremas de CR2MET con el ciclo diario horario de ERA5;
- el registro de Zenodo (doi:10.5281/zenodo.7529682): habla de "daily precipitation and
  maximum/minimum near surface temperatures", sin la ventana;
- los atributos de los archivos: `time` es solo "days since <último día del mes anterior>",
  sin atributos de ventana ni de huso horario. El archivo de estaciones se llama
  `MERGE5_QC_UCC_pr_day`;
- una búsqueda bibliográfica, que no encontró la definición.

Las estaciones chilenas suelen registrar el día pluviométrico a las 8 h locales (12 UTC), pero
**no se supone** que CR2MET lo herede. forkairos guarda las fechas tal como vienen y no aplica
ningún desfase. Para resolverlo, hay que preguntar al CR2 o revisar el informe DGA (2022)
citado en el readme.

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
- **`regrid` desde una fuente proyectada** (opción A, aprobada el 29-dic-2026; ver §6).
- **Aplicación**: WRF-SAAG y CR2MET (v2.5, R1, NRT, best) como productos; ver §8.
- **Guarda**: `scaling` sigue rechazando una fuente proyectada (la opción B no se implementa).

Dependencias: `pip install "forkairos[saag]"` (h5py, requests) y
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
y con la opción A ya disponible (§6).

## 6. Grillas proyectadas: remuestreo (opción A, implementada)

Aprobada el 29-dic-2026. La opción B (escalar al DEM desde una fuente proyectada) **no** se
implementó.

| Pieza | ¿Acepta una fuente proyectada (y, x)? |
|---|---|
| Formato intermedio | Sí: `(y, x)` con `lat`/`lon` en 2D y `crs`. Lo que entrega el adaptador queda siempre disponible en su grilla nativa |
| `regrid` | **Sí** (nuevo): a una grilla lat-lon regular, por ejemplo la de CR2MET |
| Escritor de CHM | Sí, después de `regrid` (exige `lat`/`lon`); la aplicación remuestrea al exportar |
| Escritor de MuSA | Técnicamente acepta la grilla nativa; la aplicación no lo ofrece, porque exportar a MuSA pasa por el escalado |
| `scaling` | No (opción B): rechaza con un mensaje claro |

**Método** (`forkairos.regrid.regrid_projected`; solo bibliotecas existentes: pyproj y shapely).
- **Geometría.** Cada celda de destino es un rectángulo lat-lon con los bordes densificados (16
  puntos por lado), transformado a la proyección de la fuente con pyproj. Solo se conservan
  las celdas de destino que caen enteras dentro de las celdas fuente, así que no se extrapola.
  Las áreas se miden en el plano Lambert.
- **Precipitación y nieve:** conservativo de primer orden. Cada celda de destino recibe la media
  de las celdas fuente ponderada por el área exacta de su intersección (polígonos de shapely).
  Es el mismo principio del `conservative` que ya existía para grillas lat-lon.
- **Temperatura, humedad, presión, radiación y altura:** bilineal en los ejes x/y de la fuente,
  donde la grilla es regular, con el vecino más cercano en la media celda exterior. Son las
  mismas reglas que para grillas lat-lon.
- **Viento:** se interpolan las componentes, que el adaptador ya rotó a este/norte; el giro del
  "este" entre la fuente y el destino es despreciable a estas distancias. La rapidez se
  interpola y la dirección se recalcula. `tdps` se recalcula a partir de `tas` y `hurs`.
- **Rechazos:** datos faltantes en la fuente (no se esparcen), una grilla fuente no regular, o
  un destino donde no cabe ninguna celda entera.
- **Tiempo y procedencia:** las marcas de tiempo y los atributos de cobertura no cambian. Cada
  variable registra en su historial cómo se remuestreó. Se quita `crs` y se guarda
  `regridded_from_crs`. La aplicación agrega a la procedencia una nota con las celdas de
  origen y de destino.

**Por qué no GDAL** (`verification/gdal_conservation.py`, `results/gdal_conservation.json`).
Se comparó con el solapamiento exacto (64 puntos por lado) un campo aleatorio en 30 × 30 celdas
Lambert, remuestreado a 460 celdas de CR2MET (GDAL 3.9.3):

| Método | Error máximo / media |
|---|---|
| `forkairos.regrid` (solapamiento exacto) | 1e-6 |
| GDAL `average` | 0,39 |
| GDAL `sum` / área | 0,15 |
| GDAL `bilinear` | 0,63 |

GDAL no es conservativo en este caso, así que no se usa.

**Con datos reales** (`verification/regrid_wrf_saag.py`, `results/wrf_saag_regrid.json`).
El Yeso, 2020-07-04: 391,8 MB descargados en 392 s, 7 × 7 celdas Lambert llevadas a 4 × 5
celdas de CR2MET.
- **Conservación.** La masa de precipitación de las celdas de destino es igual a la de las
  celdas fuente sobre la misma área (diferencia relativa 4e-16).
- **Pesos.** Recalculados con bordes de 64 puntos, difieren en 7e-8.
- **Áreas reales.** Los pesos usan áreas medidas en el plano Lambert, no áreas en la Tierra: es
  una aproximación. En este caso la razón entre área geodésica y área plana de las celdas de
  destino va de 1,0603 a 1,0614, y su dispersión (0,1 %) es lo que esa aproximación puede mover
  el reparto entre celdas.

**Alcance de esta comprobación.** La conservación se comprobó para el caso estudiado (El Yeso, un
día, la proyección de WRF-SAAG, destino de 0,05°). La precisión obtenida **no se generaliza** a
otros dominios, proyecciones o resoluciones sin comprobarla de nuevo: lejos del paralelo de
referencia o en dominios más extensos, la razón geodésica/plana varía más.
- **Formato.** Marcas de tiempo y cobertura idénticas; sin faltantes; la validación pasa.
- **CHM.** El archivo se escribe con t, rh, p, u, vw_dir, Qsi, Qli, press, z y t_lapse_rate, y
  su procedencia se verifica.
- **Grilla nativa.** Sigue válida y sin cambios.

## 7. Archivo HRES: tráfico y almacenamiento

**Medido** el 29-dic-2026 en la corrida 2026-12-28 00z, con 8 campos de superficie (tas, tdps,
pr, rsds, rlds, uas, vas, ps):
- a 0,25°: 0,42–0,45 MB por campo;
- a 0,1°: 1,95 MB por campo.

Esto incluye los archivos de índice. Cada campo es un rango del GRIB **global**, así que el
tráfico no depende del tamaño del recuadro. Un `run.nc` de El Yeso pesa ~43 kB, casi todo
estructura del archivo.

**Estimación anual** (365 días; `python -m forkairos.hres_archive estimate`;
`results/hres_archive_estimates.json`):

| Dominio | Resol. | Corridas/día | Plazos | Descarga por corrida | Transferido al año | Guardado antes del recorte¹ | Guardado después del recorte² |
|---|---|---|---|---|---|---|---|
| El Yeso (9 celdas) | 0,25° | 2 (00, 12) | 0–144 h (49) | 176 MB | 126 GB | 126 GB | 42 MB |
| El Yeso (30 celdas) | 0,1° | 2 (00, 12) | 0–144 h (49) | 764 MB | 545 GB | 545 GB | 65 MB |
| El Yeso (30 celdas) | 0,1° | 2 (00, 12) | 0–360 h (85) | 1326 MB | 945 GB | 945 GB | 89 MB |
| El Yeso (30 celdas) | 0,1° | 4 (00, 06, 12, 18) | 0–144 h | 764 MB | 1090 GB | 1090 GB | 130 MB |
| Chile central 30–38° S (3321 celdas) | 0,1° | 2 | 0–144 h | 764 MB | 545 GB | 545 GB | 3,7 GB |

¹ Los mensajes GRIB globales tal como se publican, que es lo que se descarga. Decodificados y
sin comprimir serían 1,1 TB al año a 0,25° y 6,9 TB a 0,1° hasta 144 h.

² Lo que guarda el archivo: valores float32 del recuadro antes de la compresión NetCDF, más
~45 kB de estructura por corrida. Es una cota superior.

Prueba controlada (`results/hres_archive_live.json`): corrida 2026-12-28 00z, El Yeso, 0,25°,
pasos 0–12 h.
- La primera actualización hizo 40 solicitudes (17,9 MB) y escribió `run.nc` de 43 kB.
- La segunda hizo 0 solicitudes.
- `verify` no encontró problemas.
- El día siguiente aparece como faltante.

No se programó ninguna descarga periódica ni histórica.

**Cómo dejarlo periódico (no activado).** Requiere tu autorización. Por ejemplo, en Windows:

```
schtasks /Create /SC DAILY /ST 09:00 /TN forkairos-hres /TR "python -m forkairos.hres_archive update C:\ruta\config.yaml --start 2026-12-01"
```

En Linux, con cron: `0 9 * * * python -m forkairos.hres_archive update /ruta/config.yaml --start 2026-12-01`.

## 8. Cómo usar cada fuente

**WRF-SAAG** (horario, 4 km, 2000–2021). Necesita `pip install "forkairos[saag]"`.
```python
from forkairos import Domain, io, regrid
from forkairos.adapters import wrf_saag
dom = Domain.from_bbox((410000, 6281000, 420000, 6291000), crs="EPSG:32719")
f = wrf_saag.fetch(dom, "2020-07-04", "2020-07-04", ["tas", "hurs", "pr", "uas", "vas", "rsds", "rlds", "ps"])
#  archivos ya bajados (estructura de GDEX): wrf_saag.fetch(..., root="D:/saag")
#  más de 2 GB: max_mb=None, después de ver wrf_saag.traffic_mb(wrf_saag.plan(...))
io.write_intermediate(f.ds, "wrf_nativo.nc", f.provenance)        # grilla nativa Lambert
comun = regrid.regrid(f.ds, "cr2met")                               # grilla de CR2MET, 0,05°
```
En la aplicación: producto «WRF-SAAG 4 km». El mapa muestra las celdas y el panel, el tráfico
estimado; sobre 2 GB hay que confirmar la descarga. El resultado queda en la grilla nativa. Al
exportar a CHM se elige la grilla lat-lon (CR2MET o un paso en grados): la opción «nativa» no
aparece para WRF-SAAG. MuSA no está disponible para esta fuente.

**CR2MET** (diario, 0,05°, referencia). Necesita `pip install "forkairos[cr2met]"`.
```python
from forkairos.adapters import cr2met
ds, prov = cr2met.fetch(dom, "2021-12-01", "2022-01-31", "v2.5_best", ["pr", "txn"])
cr2met.write(ds, "cr2met_yeso.nc", prov)       # CF NetCDF diario, mm/día y °C, con su procedencia
prov.config["composition_by_month"]            # versión efectiva de cada mes (v2.5_best)
```
En la aplicación: productos «CR2MET v2.5 / v2.5_R1 / v2.5_NRT / v2.5_best». El resultado se ve
en el mapa y en las series diarias, en sus unidades. Se descarga tal cual, en NetCDF con su
procedencia. No se ofrece como forzante de CHM ni de MuSA.

**HRES archivado** (pronósticos). Necesita `pip install "forkairos[hres]"`.
```
python -m forkairos.hres_archive estimate archivo.yaml --days 365
python -m forkairos.hres_archive update   archivo.yaml --start 2026-12-20 [--max-runs 4] [--dry-run]
python -m forkairos.hres_archive status   archivo.yaml --start 2026-12-01
python -m forkairos.hres_archive verify   archivo.yaml
```
`archivo.yaml` tiene `name`, `bbox` [W, S, E, N], `root`, `resolution` (0p25 o 0p1), `runs`,
`max_step`, `variables` y, opcionalmente, `first_day`. El archivo de pronósticos no es una
serie reconstruida: para una serie horaria continua está `adapters.ecmwf_open`.

## 9. Pruebas y verificaciones

| Tipo | Qué | Dónde |
|---|---|---|
| Funcionales (sin red) | WRF-SAAG: grilla, conversiones, baldes, rotación, lector por bloques contra h5py, caché, procedencia, ida y vuelta del formato, rechazos, guarda del escalado. Remuestreo proyectado: conservación de masa, pesos contra un cálculo independiente, campos constantes y lineales, marcas de tiempo, viento y punto de rocío recalculados, rechazos, CHM. CR2MET: listado, plan, composición de best, decodificación int16, caché, días o meses faltantes, grilla ajena. HRES: corridas y pasos, reanudación, sin duplicados, faltantes, bloqueo, integridad, estimación, línea de comandos. Aplicación: proveedores, celdas, estimaciones, trabajos, exportaciones, interfaz | `tests/test_adapter_wrf_saag.py`, `test_regrid_projected.py`, `test_adapter_cr2met.py`, `test_hres_archive.py`, `test_app_v03.py` |
| Con datos reales | WRF-SAAG un día en El Yeso (~210 MB), WRF-SAAG a la grilla de CR2MET y a CHM (~390 MB), CR2MET 7 meses (~130 MB), HRES una corrida (~18 MB) y la medición a 0,1° (~57 MB) | `verification/providers_wrf_saag.py`, `regrid_wrf_saag.py`, `providers_cr2met.py`, `hres_archive_live.py`; resultados en `verification/results/` |
| Sin red, sobre un método | Conservación de GDAL frente al solapamiento exacto | `verification/gdal_conservation.py` |
| Con un modelo | CHM 1.5.4 en NLHPC con un forzante de WRF-SAAG preparado solo por la vía de la aplicación (17–19 jun 2020, malla de El Yeso). Con la política `error` la descarga se detiene por la humedad; con `clip`, CHM lee las nueve variables y corre sin errores ni NaN. El balance de masa cierra (cambio de SWE 134,80 mm = nieve 126,59 + transporte 8,13). Los saltos de SWE de hasta 3,6 m/h son depósitos de avalancha de `snow_slide` (87 % del aumento en las horas extremas), con 3,5 veces la nieve de HRES: comportamiento del modelo, no error del forzante. Su realismo no está validado [H] | `verification/chm_acceptance_wrf.py`; `results/chm_acceptance_wrf*.json` |
| Validación científica | **No realizada** (fuera de alcance) | — |

## 10. Limitaciones

- **WRF-SAAG:**
  - Por los rangos de bytes, el tráfico depende del número de bloques, no del tamaño de la
    cuenca: ~18 GB por mes con las variables por defecto. `max_mb` (2000 por omisión) frena
    antes de descargar.
  - Un año completo (~185 GB) requiere tu autorización.
  - El acceso depende de un solo servidor (GDEX por HTTPS): THREDDS, OPeNDAP y AWS no
    respondieron.
  - No hay niveles de presión (solo se leen archivos 2D).
  - **`Q2` negativo (hallazgo de uso, 30-dic-2026).** En junio de 2020, en la ventana de las 8
    cuencas y El Yeso: 55 valores en 27 horas y 32 celdas, hasta −0,00137 kg/kg
    (`verification/results/wrf_archive_2020-06.json`). Verificado con dos archivos originales
    completos leídos con netCDF4: el valor está en el producto [C]. Políticas, independientes de la
    sobresaturación: `error` (omisión), `clip_zero` e `interpolate` (lineal en el tiempo, rachas de
    hasta `max_gap_h`). Contra los vecinos, `interpolate` queda más cerca (mediana 0,45 g/kg
    contra 1,63 g/kg con `clip_zero`; caso `q2_negative`).
    **Decisión del usuario (30-dic-2026):**
    - `error` sigue siendo la omisión;
    - para sus forzantes de WRF-SAAG, `interpolate` con un máximo de 3 h y solo entre valores
      válidos;
    - una racha más larga o en el borde del período se rechaza: no se extrapola;
    - la caché conserva los valores del producto y la procedencia registra cada cambio.
  - **`Q2` nulo o casi nulo (30-dic-2026).** El producto trae 188 valores ≤ 1e-7 kg/kg (4
    exactamente 0); en 12, el punto de rocío queda bajo 173 K, y donde `Q2` = 0 no está definido.
    **Decisión del usuario (opción C):**
    - los resultados de WRF-SAAG no traen `tdps`, que CHM no usa;
    - un `Q2` positivo nunca se cambia por pequeño que sea, y el 0 se conserva;
    - `units.dewpoint_from_relative_humidity` sigue disponible y da NaN donde `hurs` ≤ 0;
    - sin umbrales artificiales.
    Con eso, los nueve dominios de junio de 2020 quedaron preparados (caso `wrf_domains`,
    `verification/results/wrf_domains_2020-06.json`).
  - **Humedad sobresaturada (hallazgo de uso, 29-dic-2026).** En la extensión de la malla de CHM
    de El Yeso, del 17 al 19 de junio de 2020, `hurs` sobre agua líquida llega a 144 % en la
    grilla nativa: 689 de 51 840 valores sobre 105 % y 4089 sobre 100 %, entre 1294 y 5129 m.
    El cálculo a mano desde `Q2`, `T2` y `PSFC` da lo mismo, así que viene del producto (`Q2`
    sobresaturado respecto de `T2` en horas frías) y no de forkairos. La validación rechaza el
    archivo, como debe (`verification/results/chm_acceptance_wrf_refused.json`).
    **Política de humedad (decisión del usuario, 29-dic-2026):** `error` por omisión; `clip`
    limita `hurs` a 100 % al preparar el forzante, recalcula `tdps` (= `tas`) y `huss`
    (saturación a `tas` y `ps`) en esos valores, no toca `tas` ni `ps`, conserva los valores del
    producto en el resultado intermedio y lo registra (historia `humidity_clip` y
    `config.humidity_policy` en la procedencia). Disponible en `chm.write`, `write_intermediate`,
    `forkairos.humidity.apply_policy` y la aplicación (descarga y exportación a CHM). Solo se aplica
    a los forzantes de CHM; MuSA no recibe WRF-SAAG (no hay escalamiento desde grillas proyectadas).
    **`preserve` (pedido del usuario, 30-dic-2026):** conserva `hurs` sobre 100 % en el resultado y
    en el forzante, no recalcula `tdps` ni `huss`, comprueba su consistencia con `hurs` y registra
    la sobresaturación (procedencia, validación, `SupersaturationWarning`). CHM 1.5.4 limita `rh`
    a 10–100 % en cada cara después de interpolar la presión de vapor (`rh_from_obs`), y su
    saturación de MeteoIO es sobre hielo bajo 0 °C, mientras forkairos escribe `rh` sobre agua
    líquida [C: código de CHM 1.5.4, eec931d, y la función compilada de MeteoIO 2.8.0]. FSM y
    PBSM3D usan la saturación sobre agua: ninguna base sirve para todos los módulos.
    **Decisión del usuario (30-dic-2026):** agua líquida por omisión; `rh_basis="meteoio"`
    experimental, elegida explícitamente; `error`, `clip` y `preserve` se mantienen. La
    inconsistencia de CHM está descrita aparte, para el equipo de CHM
    (`CHM_humedad_convenciones.md`). En el caso W, `preserve` contra `clip` cambia el balance del
    dominio en menos de 0,02 %, porque CHM limita `rh` a 100 % en las caras (caso
    `chm_humidity_preserve`).
- **CR2MET:**
  - La ventana del día no está documentada [T] (ver §1); no se aplica ningún desfase.
  - Sus temperaturas diarias no se convierten a `tas` horaria.
  - No entra al formato intermedio ni a los escritores de CHM o MuSA: es una referencia
    aparte.
- **HRES:**
  - Se archivan solo variables de superficie (no niveles de presión).
  - La orografía sale por `ecmwf_open`.
  - El formato de 0,4° de 2023 no está soportado.
  - El tráfico anual es grande (§7).
- **Grillas proyectadas:**
  - El remuestreo va solo a grillas lat-lon regulares; un destino proyectado (por ejemplo un
    UTM) no está implementado.
  - No hay escalado al DEM (opción B).
  - Las áreas se ponderan en el plano Lambert (aproximación). La conservación se comprobó solo
    en el caso de El Yeso (dispersión de la razón geodésica/plana: 0,1 %), y no se generaliza a
    otros dominios o proyecciones sin comprobarla.
- **Aplicación:** CR2MET se ve y se descarga como referencia diaria, pero no se exporta a CHM ni
  a MuSA. WRF-SAAG se exporta a CHM previo remuestreo, y no a MuSA.

## 11. Descargas grandes (30-dic-2026)

Pedido del usuario: descargas no interactivas, caché compartida, sin duplicados, reanudables,
reutilización para cuencas cercanas, límites de tráfico configurables y un benchmark acotado en
NLHPC. Sin dependencias de MPI, Slurm ni Dask: no hicieron falta (la biblioteca estándar basta).

- **Límite del proveedor [C].** NCAR GDEX: 10 descargas simultáneas por usuario; puede bloquear
  la IP (FAQ de GDEX, consultada el 30-dic-2026). La versión anterior podía tener 24 en curso.
  Ahora `workers` (4 por omisión, máx. 10) acota todas las solicitudes de un proceso.
- **Por qué los hilos no bastaban [C].** h5py ejecuta una llamada a la vez aun desde hilos
  (2 archivos: 20,3 s con 2 hilos, 21,1 s en serie), y leer la estructura de un archivo es una
  cadena de ~21 solicitudes (~8 s). Se lee en procesos aparte (`workers // 2`), con bloques de
  64 KB en vez de 1 MB (1,3 MB de estructura por archivo en vez de 14).
- **Cuencas cercanas [C].** Los bloques HDF5 son de 1014 × 736 celdas; las 8 cuencas y El Yeso
  caen en el mismo. `prefetch-wrf` baja una vez la ventana que las contiene (junio 2020: ~14 GB
  en vez de ~115 GB por separado) y cada cuenca se recorta de ella sin tráfico, con los mismos
  valores. Un recorte solo se hace si la ventana guardada contiene la pedida y tiene todas las
  variables; si no, se descarga.
- **Benchmark [C]** (`verification/README.md`, caso `bench_wrf_download`): un día, 26 archivos,
  2/4/8 solicitudes: 289/150/77 s, ~420 MB, sin fallas finales; archivos idénticos entre
  corridas y con la versión anterior; sin bloqueos huérfanos tras SIGTERM.
- **Pendiente [T].** Varios trabajos simultáneos (no recomendado: el límite es por dirección),
  descargas multianuales (no autorizadas todavía), y días alejados del período medido.

## 12. Consolidación de la humedad y archivo de WRF-SAAG (30-dic-2026)

Las decisiones de la etapa, según de dónde viene cada problema:

| Origen | Hallazgo | Tratamiento en forkairos |
|---|---|---|
| **Producto original** (WRF-SAAG) | `Q2` negativo (55 valores en junio de 2020) | política `error` / `clip_zero` / `interpolate` (≤ 3 h); la caché no se toca |
| | `Q2` nulo o casi nulo | se conserva; sin `tdps` en los resultados de WRF-SAAG |
| | `hurs` sobresaturada (hasta 164 %) | política `error` / `clip` / `preserve` |
| **Calidad de datos** (decisión de uso) | qué tratamiento aplicar | elegido por el usuario y registrado en la procedencia (`config`, historia de cada variable, notas) |
| **Modelo consumidor** (CHM 1.5.4) | saturación de MeteoIO sobre hielo en la interpolación y `Sicart_ilwr`, sobre agua en FSM y PBSM3D; `rh` limitada a 10–100 % en las caras | `rh_basis` en el exportador (`water` por omisión, `meteoio` experimental); CHM no se modifica (`CHM_humedad_convenciones.md`) |
| | sin bottleneck en NLHPC: el `ffill` de xarray fallaba al exportar | relleno propio en numpy, con el mismo resultado (falla de forkairos, corregida) |

**Junio de 2020, los nueve dominios** (caso `wrf_domains`) [C]. Tres capas, separadas:
1. **Caché** (`~/forkairos_cache/.cache_wrf_saag`, 616 MB): los valores del producto. Son 722
   archivos de la ventana común (184 MB, manifiesto MD5), más los recortes de cada dominio
   hechos desde ellos. Ningún tratamiento la cambia.
2. **Formato intermedio** (`~/forkairos_cuencas/<dominio>/trabajo/jobs/<...>/result.nc` + `.json`):
   grilla Lambert nativa, 12 variables, 720 horas (2020-06-01 01:00 a 07-01 00:00), con el
   tratamiento y su procedencia. Ocupa entre 3,7 y 20,3 MB por dominio.
3. **Forzante de CHM** (`~/forkairos_cuencas/<dominio>/chm/2020-06/forcing_chm.nc`): 0,04°,
   10 variables de CHM, sin NaN. Ocupa entre 3,8 y 28,2 MB.

**Año hidrológico 2020–2021 (preparado, no lanzado).** `~/forkairos_cuencas/descarga_periodo.sh`:
- un solo trabajo y 8 solicitudes; se niega a partir si hay otra descarga;
- descarga solo lo que falta en la caché (junio ya está);
- se reencola 15 min antes del límite (hasta 3 veces) y continúa donde iba;
- verifica integridad y cobertura y escribe un manifiesto MD5;
- prepara y exporta los nueve dominios, y un dominio que falla no detiene a los demás;
- los avisos por correo los da Slurm (`--mail-type`), en la línea de envío.

Estimación desde junio: unas 8040 horas nuevas y unos 137 GB de tráfico efectivo (la estimación
conservadora del adaptador da ~160 GB; tope 170 GB), unas 7,6 h a 5 MB/s. En disco quedarían
~7,5 GB de caché y ~2 GB de resultados y forzantes, frente a una cuota de 2 TB.
