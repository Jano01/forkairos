# forkairos v2: evaluación del código actual y propuesta

Fecha: 22-dic-2026. Base revisada: `github.com/Jano01/forkairos`, commit `b7f63ee` (v0.1.3, 19 commits, ~1 300 líneas de Python).
Contexto usado: `../SPTC/docs/M2a_forzantes_plan.md` y D-010, `../SnowDA7/docs/FORZANTE.md`, `DOMINIO_REGIONAL.md` y `HALLAZGOS.md` (H-17, H-18, H-25, H-29, H-32).

Marcas: [C] comprobado (código o documentación, con la ubicación); [H] hipótesis; [P] propuesta; [T] pendiente.

---

## 1. Diagnóstico en una frase

forkairos v0.1 descarga bien desde Open-Meteo y ERA5 y unifica los nombres, pero tiene **un error físico grave (la "onda larga" es radiación en el tope de la atmósfera)**, varios errores de recorte y caché que entregan datos equivocados sin avisar, tres proveedores que son casi el mismo código, y un módulo de "post-proceso" que no hace lo que necesitan SnowDA7 y SPTC. Le falta lo que más importa: **saber la elevación de la grilla del producto**, que es el requisito para cualquier reducción de escala.

## 2. Errores que hay que corregir

### 2.1 Graves: entregan datos equivocados sin avisar

| # | Problema | Dónde | Efecto |
|---|---|---|---|
| E1 | `longwave_radiation` se mapea a `terrestrial_radiation` de Open-Meteo, que es la **radiación solar en el tope de la atmósfera** («solar position factor multiplied by the solar constant of 1367.7 W/m²»). Open-Meteo **no ofrece** onda larga incidente en ninguna API [C, documentación de Open-Meteo, leída el 22-dic-2026] | `providers/open_meteo.py`, `gfs.py`, `ecmwf_open.py` (`NATIVE_NAMES`) | Un forzante con "LW" de 0 W/m² de noche y ~1400 W/m² a mediodía. FSM2 o CHM lo aceptarían sin error |
| E2 | Open-Meteo **ya reduce de escala**: por defecto ajusta las variables a la elevación del punto pedido con un DEM de 90 m, y `cell_selection=land` elige una celda de elevación parecida [C, misma fuente]. El código no fija `elevation` ni `cell_selection` | los tres proveedores Open-Meteo | Cualquier corrección por elevación posterior **la aplicaría dos veces**. Además, el forzante depende de un DEM y de un método no documentados |
| E3 | La grilla de puntos se arma con `np.arange(south, north+0.25, 0.25)` desde el borde del recuadro, sin alinearla con la grilla del modelo | los tres proveedores Open-Meteo | Puntos que caen en la misma celda (duplicados) o entre celdas; con `cell_selection=land` cada punto puede venir de una celda distinta de la que su coordenada sugiere |
| E4 | La API histórica usa por defecto *best match*, que mezcla **IFS HRES, ERA5 y ERA5-Land** [C, documentación] | `open_meteo.py` | Un mismo archivo puede mezclar productos según la fecha y el lugar; la procedencia no se puede declarar |
| E5 | El nombre del archivo de caché de ERA5 depende de las variables y las fechas, **no del recuadro** | `era5.py` (`output_file`) | Una segunda cuenca con las mismas fechas recibe los datos de la primera |
| E6 | ERA5 pide el producto cartesiano de años × meses × días y no recorta después | `era5.py` | Del 15-ene al 10-feb se descargan y entregan los días 1-31 de enero y de febrero |
| E7 | El cambio entre la API histórica y la de pronóstico depende solo de `end` (7 días antes de hoy) | `open_meteo.py` | Un período que cruza ese límite falla o sale de un solo endpoint |
| E8 | `freq` se valida pero nunca se aplica | todos | Pedir `"1d"` entrega datos horarios |

### 2.2 Metadatos y unidades

- `snow_depth` de ERA5 (`sd`) es **equivalente en agua** (m w.e.), no altura de nieve; se etiqueta como `surface_snow_thickness`.
- `precipitation` y `snowfall` en `mm` con `standard_name = precipitation_flux`: un flujo va en kg m⁻² s⁻¹. Para cantidades por paso corresponde `lwe_thickness_of_precipitation_amount` (y `cell_methods: time: sum`).
- Las acumulaciones horarias de ERA5 (`tp`, `ssrd`, `strd`) representan el intervalo (t−1 h, t]; no se declara. Es la misma clase de problema que H-17 (etiquetas que no dicen lo que hay).
- `geopotential_height_*` de tres niveles es un resto: ningún modelo de nieve los usa como forzante.

### 2.3 Organización

- `open_meteo.py`, `gfs.py` y `ecmwf_open.py` son ~90 % el mismo código. Son **un** proveedor con un parámetro `model`.
- Una petición por punto; Open-Meteo acepta varias coordenadas separadas por coma en una sola petición [C].
- `processing.bias_correct` solo lanza `NotImplementedError`; `datasets.load_cr2met` carga CR2MET mensual para ella. `resolution_guide` recomienda interpolar bilinealmente a 0,0001° (~11 m), lo que no tiene sentido físico para un forzante.
- `export.py` vacío; `_print_summary` definida dentro de `run`; versión 0.1.0 en `__init__.py` y 0.1.3 en `pyproject.toml`; `ecmwf-opendata`, `pydantic` y `tqdm` declarados y sin uso; el README dice `pip install forkairos` [T: confirmar si está en PyPI].
- En git hay 24 archivos que no deberían estar: cachés `.sqlite`, `.cache_era5/*.nc` y `outputs/*.nc|png`. También scripts sueltos en la raíz (`tmp.py`, `test_*.py`, `check_grid.py`).
- Los tests cubren `Domain` y la interpolación; ninguno cubre un proveedor (ni con respuestas grabadas), que es donde están E1-E8.

### 2.4 Lo que sí sirve y se conserva

- El vocabulario canónico (`vocabulary.py`) y la idea de "misma salida sea cual sea el producto".
- `Domain` (shapefile → recuadro con margen en km, calculado en UTM).
- La derivación de velocidad y dirección del viento desde u y v (la fórmula de dirección "desde" es correcta).
- La lógica de descarga de ERA5 por variable con caché (una vez corregidos E5 y E6).
- La decisión documentada de **no corregir sesgo por defecto** cuando el forzante alimenta una asimilación.

## 3. Qué debería ser forkairos v2

### 3.1 El lugar que ocupa

D-010 de SPTC pide una capa de forzantes con *adaptadores por producto, una reducción de escala común y un registro de procedencia*; D-026 de SnowDA7 pide que *el forzante de entrada pueda ser cualquiera*, separando lo independiente del modelo de lo específico (Knoben et al. 2022, CWARHM). Es el mismo componente. **[P] forkairos v2 es esa capa, como paquete propio que SPTC y SnowDA7 usan**, en vez de escribirla dentro de SPTC (`src/sptc/forcing/`) y después otra vez en SnowDA7.

```
producto ──adaptador──▶ formato intermedio ──escalamiento (si procede)──▶ escritor ──▶ forzante del modelo
(ERA5, ERA5-Land,       CF, SI, horario,      decide por variable           CF genérico,     + procedencia .json
 Open-Meteo, NetCDF      grilla nativa,       y lo registra                 CHM 1.5, MuSA
 local: HRES-MBCn)       CON elevación                                      (delgados)
                         de la celda (z)
```

### 3.2 Simplificaciones

| v0.1 | v2 [P] |
|---|---|
| 4 clases de proveedor, 3 casi iguales | 3 adaptadores: `era5` (single levels + `z` invariante + niveles de presión opcionales; sirve también para ERA5-Land), `open_meteo` (un parámetro `model`, siempre con `elevation=nan` y el modelo fijado) y **`local`** (cualquier NetCDF con un mapa de nombres y unidades en YAML: el HRES-MBCn de Courard entra por aquí) |
| Variables "las que ofrece el proveedor" | Solo las que usan los modelos de nieve: T, HR (o Td), P, SW, LW, viento (u, v o velocidad y dirección), presión, más `z` de la celda. Nada de geopotencial en altura como salida |
| `run(...)` con 8 argumentos | Un `config.yaml` por corrida y `forkairos run config.yaml`. La configuración se guarda dentro de la procedencia |
| Sin procedencia | `.json` junto a cada salida: producto y versión, md5 de lo descargado, commit de forkairos, configuración y **las decisiones de escalamiento por variable** (igual que `forz_ECMWF_ElYeso_cf.nc.json` de SnowDA7) |
| `bias_correct` (stub), CR2MET mensual, `resolution_guide` | Fuera del núcleo. La corrección de sesgo puede volver como módulo opcional; hoy ya viene hecha en HRES-MBCn (H-25) y, para la asimilación, no se recomienda |
| Comprobaciones: ninguna | Sin NaN, rangos físicos por variable, acumulaciones no negativas, SW = 0 de noche, LW entre 100 y 500 W/m². Habrían detectado E1 en el primer uso |

## 4. El módulo que falta: escalamiento "cuando se pueda y sea necesario"

### 4.1 Las dos preguntas, convertidas en reglas

Cada variable pasa por dos pruebas, en este orden. El resultado (método o "no se escala", y el motivo) se escribe en la procedencia.

**¿Es necesario?** No lo es si se cumple cualquiera de estas:

1. **El modelo de destino ya lo hace.** CHM interpola el forzante y aplica sus propios gradientes (`t_lapse_rate`, `p_lapse` de Marmot Creek, H-29), su radiación sobre terreno y WindNinja para el viento. Para CHM, forkairos debe entregar la grilla nativa con `z` y **no escalar**; si lo hiciera, la corrección se aplicaría dos veces (el mismo riesgo que E2). Para MuSA/FSM2 en la grilla de 200 m (D-011) sí es necesario: FSM2 no corrige nada por terreno.
2. **El producto ya viene a la escala del destino** (resolución de la fuente ≤ resolución de destino, o cociente pequeño, p. ej. < 2).
3. **El relieve dentro de la celda de la fuente es pequeño:** desviación estándar del DEM dentro de la celda bajo un umbral configurable (p. ej. 50 m de elevación para T; para SW, el umbral se mide en pendiente). En El Yeso no se cumple casi nunca; en una cuenca de llanura sí.
4. **La variable no depende del terreno de forma conocida.** La precipitación es el caso central: no hay gradiente fiable en los Andes (H-29), así que por defecto **no se escala** y el gradiente es una opción explícita.

Si no es necesario, la variable pasa con interpolación al destino (vecino más cercano o bilineal, configurable) y se marca como tal.

**¿Se puede?** Depende de los insumos disponibles. Si falta un insumo, se baja al método siguiente y queda registrado:

| Variable | Método preferido (si hay insumos) | Respaldo | Sin insumos |
|---|---|---|---|
| T | Interpolar entre niveles de presión hasta la elevación del destino (TopoSCALE, Fiddes y Gruber 2014) — requiere niveles de presión (ERA5) | Gradiente: fijo (configurable), mensual, o estimado del propio producto entre sus celdas | Interpolación horizontal (se avisa) |
| HR | Desde el punto de rocío escalado y la T escalada (conserva la humedad absoluta) | Ídem con gradiente de punto de rocío | Interpolación horizontal |
| Presión | Hipsométrica con T escalada | Atmósfera estándar desde el DEM (lo que hace MuSA con `"from_DEM"`) | — (siempre se puede si hay DEM) |
| SW | Separar directa y difusa (con el índice de claridad) y corregir la directa por pendiente, orientación y sombra de horizonte; la difusa por factor de cielo visible | Solo pendiente y orientación, sin sombra | Interpolación horizontal |
| LW | Producto ajustado por elevación con la emisividad de cielo despejado (Fiddes y Gruber 2014) y el factor de cielo visible | **Parametrizada** con T, HR y nubosidad cuando el producto no la trae (HRES-MBCn, M2a-2) [T: elegir esquema con DOI] | Error: es obligatoria para FSM2 |
| P | Sin gradiente (por defecto) | Gradiente configurable o factor por tipo de terreno | — |
| Viento | No se escala por defecto: sin un modelo de viento (WindNinja o WindMapper) no hay método fiable | Opcional: corrección por curvatura y pendiente (MicroMet, Liston y Elder 2006) | Interpolación horizontal |

**Requisito para todo lo anterior:** la elevación de la celda de la fuente. ERA5 la trae como geopotencial invariante (`z`); HRES-MBCn la trae (`HGT_P0_L1_GST`, FORZANTE.md); en Open-Meteo hay que pedir con `elevation=nan` para obtener el valor sin escalar en la altura media de la celda [C, documentación]. **Si un producto no trae su elevación, forkairos no puede escalar por elevación y lo dice**, en vez de suponerla.

### 4.2 Destinos

- **Grilla regular** (p. ej. 200 m en EPSG:32719 para MuSA): el caso de SPTC.
- **Puntos** (estaciones, para validar contra Termas del Plomo, Laguna Negra, etc.): el mismo código con una lista de coordenadas.
- **Malla de CHM o unidades (tipos de ladera, clústeres):** posible después, por centroides o por promedio de área; no es prioritario, porque CHM escala por su cuenta.

### 4.3 Propio o TopoPyScale (M2a-3)

TopoPyScale (Filhol et al. 2023, JOSS) implementa TopoSCALE, incluida la LW. Según su página de PyPI [C, 22-dic-2026], espera NetCDF **con las convenciones de ERA5** (archivos `PLEV*.nc` de niveles de presión y `SURF*.nc` de superficie), y su salida puede ser los puntos de los clústeres (TopoSUB), una lista de puntos dada o **una grilla, por interpolación** de esos puntos. Sirve como referencia y como prueba cruzada, pero dos puntos inclinan a escribir un módulo propio y chico: (a) exige niveles de presión, y el producto base, HRES-MBCn, no los tiene; (b) la regla "cuando sea necesario" exige decidir por variable y destino, que no es su diseño. **[P]** Escribir el módulo propio con la tabla de 4.1 y validar T, SW y LW contra TopoPyScale en la cabecera con ERA5 (paso 6).

### 4.4 Lo que el escalamiento no resuelve

H-32: en las nevadas de verano el forzante pone la cota de nieve ~1000 m más alta que S2, y faltan eventos completos. Un escalamiento por elevación **reparte** la temperatura de la celda con un gradiente; no corrige una celda demasiado cálida durante la tormenta ni crea precipitación que el producto no tiene. Eso es sesgo del producto (corrección contra estaciones o perturbación en la asimilación), y hay que decirlo así en el artículo para no atribuirle al escalamiento más de lo que hace.

## 5. Plan propuesto

| Paso | Contenido | Criterio de cierre |
|---|---|---|
| 0 | Limpieza: repositorio nuevo o rama `v2`; sacar cachés y salidas de git; `.gitignore`; estructura `src/forkairos/` | `git ls-files` sin binarios |
| 1 | Formato intermedio y comprobaciones (vocabulario corregido, unidades SI, `z` obligatoria, metadatos CF de acumulación) | Tests con datos sintéticos |
| 2 | Adaptadores `local` (HRES-MBCn) y `era5` corregido (E5, E6, `sd`) | HRES-MBCn y ERA5 en el formato intermedio para la cabecera, 2020-21 (criterio (b) de M2a) |
| 3 | `open_meteo` único con `elevation=nan`, modelo fijado, varias coordenadas por petición y sin LW (E1-E4, E7) | Tests con respuestas grabadas |
| 4 | Escalamiento: decisión por variable (4.1), T/HR/presión por gradiente, SW con terreno, LW ajustada o parametrizada, P sin gradiente | Grilla de 200 m sin NaN, con la tabla de decisiones en la procedencia; comparación con estaciones informada (criterio (c) de M2a) |
| 5 | Escritores: CF genérico, CHM 1.5 (lo de `preparar_forzante_cf.py`, con la lección de H-17) y MuSA | Prueba de humo de FSM2 en pocas celdas (criterio (d) de M2a) |
| 6 | TopoSCALE con niveles de presión de ERA5 y validación cruzada con TopoPyScale | Opcional (hecho salvo la validación cruzada) |

Los pasos 1, 2 y 4 son los que necesita SPTC para M2a; 3 y 6 pueden esperar.

### Avance (rama `v2`)

- **Paso 0 hecho (22-dic-2026).** Fuera de git: cachés, salidas y scripts sueltos con rutas de otro equipo (quedan en la historia de `main`). Fuera del núcleo: `processing.py`, `datasets.py`, `export.py`, `pipeline.py` y los cuatro proveedores (E1-E8); la lógica de descarga de ERA5 se retoma desde `main` en el paso 2. Estructura `src/forkairos/`, versión `0.2.0.dev0`, dependencias mínimas y extras por proveedor (`era5`, `openmeteo`, `forecast`).
- **Paso 1 hecho (22-dic-2026).** `vocabulary.py`, `units.py`, `schema.py` (`finalize`, `validate` → `Report`), `provenance.py` y `Domain.from_bbox` (D-011 de SPTC). 30 tests, incluida la regresión de E1. Dos decisiones de diseño, revisables:
  - **Nombres cortos de CMIP** (`tas`, `pr`, `rsds`, `rlds`…) en vez de los de v0.1 (`temperature_2m`…), que quedan como alias.
  - **Acumulaciones como flujo medio del intervalo** (kg m⁻² s⁻¹, W m⁻²), no como cantidad por paso: no dependen del paso de tiempo. Los escritores convierten a lo que pida cada modelo (p. ej. mm/h para CHM).
- **Paso 2 hecho en lo que no requiere credenciales (22-dic-2026).**
  - `adapters/local.py`: cualquier NetCDF descrito por un YAML que declara las **unidades reales** (las etiquetas del archivo se ignoran, por H-17). Especificación incluida: `products/hres_mbcn_courard.yaml`. Convierte la grilla 2D regular a `lat`/`lon` 1D y comprueba que `HGT_P0_L1_GST`, repetida en cada paso, no cambie antes de usarla como `orog`. Lleva `t_lapse_rate` como `tas_lapse_rate`: en el archivo es **constante, 0,0063 K/m** [C], no un gradiente estimado.
  - `adapters/era5.py`: una petición por variable y mes con los días exactos (corrige E6); caché con el área en el nombre (corrige E5); área ajustada hacia afuera a la grilla de 0,25°; `orog` desde el geopotencial invariante; descarga separada de la conversión. Probado con un cliente CDS simulado; **falta la prueba real** (no hay `~/.cdsapirc` en este equipo: M2a-4). ERA5-Land no está cubierto (acumula desde 00 UTC).
  - `adapters/base.py`: recorte por **solapamiento** de celdas (un dominio más chico que una celda no queda vacío), variables derivadas exactas (HR ↔ punto de rocío, viento por componentes ↔ velocidad y dirección) y una regla común para el ruido negativo de los flujos (cero bajo una tolerancia, contado en la procedencia; más allá, error).
  - `io.write_intermediate`: valida, escribe NetCDF comprimido y la procedencia `.json`; se niega a escribir un archivo inválido.
  - **Hallazgo:** `Qsi` de HRES-MBCn tiene 19 valores negativos en 2020-21 en la cabecera (mínimo −0,098 W/m²) [C]. Es ruido; ahora queda registrado.
  - Resultado: HRES-MBCn en la cabecera (D-011, 5 × 5 celdas con margen), año hidrológico 2020-21, en `outputs/` (fuera de git). Celdas entre 3246 y 4991 m dentro de un recuadro de 10 km: el escalamiento es necesario para FSM2.
  - 46 tests (incluido uno con el archivo real, que se salta si no está).
- **Paso 4 hecho, primera versión (22-dic-2026).** Módulo `scaling/`:
  - `target.py`: destino como grilla desde un DEM (promedio a la resolución pedida; pendiente, orientación, horizonte en 16 azimuts trazado con un margen de 5 km, factor de cielo visible) o como puntos (estaciones, sin terreno).
  - `__init__.py`: `plan` decide por variable si hace falta y si se puede, con los diagnósticos que usa (cociente de resolución, p90 de |dz|, pendiente mediana, horizonte máximo); `downscale` aplica el plan por bloques de 31 días y deja cada decisión, con su motivo, en la procedencia. Con `model="chm"` no se escala nada.
  - `methods.py`: T por gradiente (del producto, fijo o regresión local entre celdas); presión hipsométrica (o atmósfera estándar si el producto no la trae); HR conservando la humedad específica; SW con separación directa/difusa de Erbs, ángulo de incidencia, sombra de horizonte y factor de cielo visible; LW del producto ajustada por emisividad de cielo despejado (Konzelmann) al estilo TopoSCALE, o parametrizada (Crawford y Duchon) **solo si el usuario la elige**; P sin gradiente por defecto; viento solo interpolado.
  - **Resultado con datos reales** (HRES-MBCn, julio de 2020, cabecera a 200 m, 50 × 50 celdas, `outputs/`): T baja 1,6 K en promedio (la grilla queda ~250 m sobre las celdas del producto); SW media de julio 149 W/m² en laderas norte, 96 en terreno plano y 56 en laderas sur; LW parametrizada media 225 W/m² (p5-p95: 177-271). Tarda 3,3 s por mes.
  - 69 tests (identidades: sin cambio de altura no cambia nada; terreno plano y abierto no cambia la SW; un plano conocido da su pendiente, orientación y horizonte).
  - **Limitaciones declaradas** (en la procedencia y aquí):
    1. **La interpolación bilineal no conserva la masa exactamente.** *Corregido el 22-dic-2026:* el −2,6 % (163,1 → 158,9 mm) que se anotó aquí comparaba contra la media de las 5 × 5 celdas del producto, margen incluido, no contra la precipitación que cae sobre el destino. Medida con las áreas de solapamiento, la pérdida es **−0,2 %** (159,21 → 158,89 mm). Ver el remapeo, más abajo.
    2. El horizonte se traza sobre el DEM ya promediado a 200 m: subestima el relieve fino.
    3. El factor de cielo visible es el de una superficie horizontal (media de cos² del horizonte); no hay radiación reflejada por el terreno.
    4. Con HRES-MBCn el gradiente de T es la constante del archivo (6,3 K/km): reparte la temperatura con la altura, pero no corrige el sesgo cálido de las tormentas (H-32).
    5. La nubosidad de Crawford y Duchon es diaria; de noche hereda la del día.
    6. **Constantes de la emisividad de cielo despejado: verificado, la decisión queda abierta (22-dic-2026).** Las dos fórmulas tienen la forma ε = a + b (e/T)^(1/m), con e en Pa y T en K:
       - **Konzelmann** et al. (1994, doi:10.1016/0921-8181(94)90013-2, verificado en Crossref): 0,23 + 0,484 (e/T)^(1/8). Ajustada en la capa de hielo de Groenlandia. Es la que forkairos usa por defecto.
       - **Gubler** et al. (2012, doi:10.5194/acp-12-5077-2012, verificado en Crossref): 0,23 + 0,43 (e/T)^(1/5,7). Recalibrada en estaciones de los Alpes suizos. Es la que usa TopoSCALE (Fiddes y Gruber 2014, ec. 1) y la que usa TopoPyScale en su código (`toposcale_core.py`: `LW_X1, LW_X2 = 0.43, 5.7`, con e en Pa).
       - El apéndice C3 del artículo de TopoSCALE calcula la presión de vapor en hPa (es₀ = 6,11), lo que no calza con esas constantes: en hPa la emisividad de cielo despejado daría ~0,43, físicamente baja. Se sigue a TopoPyScale (Pa).
       - **Efecto medido** (HRES-MBCn, julio de 2020, cabecera a 200 m, LW de Crawford y Duchon) [C]: con Gubler la emisividad de cielo despejado baja de 0,694 a 0,636 en promedio, y la LW media baja de 224,8 a 214,9 W/m² (−9,9 W/m², −4,4 %; p5-p95 de la diferencia: 4 a 18 W/m²). En la corrección por altura de la LW de un producto (ERA5), Gubler da un gradiente de emisividad ~25 % más fuerte.
       - **Opción:** `ScalingOptions(clear_sky_emissivity="konzelmann" | "gubler")`. La elegida y sus constantes quedan en la procedencia.
       - **Decidido (el usuario, 22-dic-2026): queda configurable.** Konzelmann sigue por defecto, para no cambiar las corridas hechas; Gubler se elige con la opción (p. ej. para comparar con TopoSCALE o TopoPyScale). Sin estaciones de LW en los Andes no hay base empírica local para preferir una.
       - **Otra diferencia con TopoPyScale:** el aporte del terreno. forkairos suma (1 − svf) σ T⁴ con la temperatura del aire y emisividad 1. TopoPyScale suma 0,5 (1 + cos pendiente)(1 − svf) · 0,99 σ T_terreno⁴, con T_terreno = 273,15 K por defecto. El artículo de 2014 solo multiplica por el factor de cielo visible.
  - **Decisión pendiente (M2a-2):** cómo tratar la LW de HRES-MBCn. El código no elige: si el producto no la trae, `downscale` se detiene y pide `rlds_parameterization`.
- **Paso 5 hecho (22-dic-2026).** Escritores verificados contra el código de los modelos, no supuestos:
  - `writers/musa.py`, según MuSA v2.5.1 (`config.py`, `fsm_tools.forcing_table`, `internal_fns.nc_array_forcing`) [C]: `SW`, `LW`, `PRECC`, `TEMP`, `RH`, `UA`, `PRESS` en `(time, northing, easting)`, `northing` descendente como en el ejemplo de MuSA, variable `crs` y `grid_mapping`. Las unidades de MuSA son las canónicas de forkairos (K, %, kg m⁻² s⁻¹, Pa), así que no se convierte nada. Como MuSA lee **todos** los `*.nc` de la carpeta en orden alfabético y exige que calcen exacto con `date_ini`..`date_end`, el escritor: parte por día o por mes con la fecha ISO en el nombre; se niega a escribir en una carpeta con otros `.nc`; escribe el `DEM.nc` aparte; y deja en `<carpeta>.json` el `date_ini`/`date_end` que hay que poner en la configuración.
  - `writers/chm.py`, según `SnowDA7/tools/forzante/preparar_forzante_cf.py` [C]: `t` (°C), `t_lapse_rate`, `rh`, `p` (mm/h), `u`, `vw_dir`, `press` (Pa), `Qsi` y `z`, con los mismos `standard_name`; `time` ilimitada en calendario proleptic gregorian; unidades solo ASCII. Escribe la grilla nativa del producto (CHM escala por su cuenta) y avisa si recibe una grilla ya escalada. `Qli` para la LW: **verificado en el código de CHM** (rama `develop`, 22-dic-2026) [C]:
    - Lo leen solo `Longwave_from_obs` y `lw_no_lapse`. `Longwave_from_obs` le aplica su propia corrección por altura: 2,8 W m⁻² cada 100 m (Marty et al. 2002, doi:10.1007/s007040200019, verificado en Crossref).
    - `Sicart_ilwr`, el que usa SnowDA7, no lee `Qli`: calcula la LW con T, HR, la SW y la nubosidad. Con esa configuración, escribir `Qli` no cambia nada; para usarlo hay que cambiar de módulo en la configuración de CHM. El escritor lo deja dicho en la procedencia.
    - CHM busca por `standard_name` solo las coordenadas (tiempo, latitud y longitud). Las variables las busca por nombre, así que sus `standard_name` son informativos.
  - **Ida y vuelta con el archivo real:** HRES-MBCn → forkairos → escritor de CHM reproduce los valores del archivo original con un error menor a 1e−9, salvo los negativos de `Qsi` llevados a 0 (registrados). Es la misma conversión que hace SnowDA7, ahora con pruebas.
  - **Prueba de humo de MuSA (criterio (d) de M2a, versión local) [C]:** sobre una copia de MuSA v2.5.1 en una carpeta temporal (sin tocar `SPTC/external/MuSA`), *open loop* determinista de FSM2 (`deterministic_OL`, `point_scale`) en la celda central de la cabecera (4159 m), julio de 2020, con el forzante de 200 m escrito por forkairos (LW parametrizada). Corre en 9 s. Partiendo sin nieve el 1 de julio, el SWE llega a 154 mm y la altura a 0,65 m (densidad ~235 kg/m³); superficie entre 251 y 265 K; albedo ~0,82. Falta la versión en el clúster con Slurm (P-18: los resultados se producen en el clúster). MuSA exige observaciones aunque el *open loop* no las use: para la prueba se usó un archivo de `HS` vacío.
  - `examples/yeso_cabecera.py`: la cadena completa (intermedio nativo, CHM 1.5 y MuSA a 200 m) en un script.
  - 79 tests.
  - **Convención de tiempo de FSM2 en MuSA: verificada, no hay desfase (22-dic-2026) [C].** Leído en MuSA v2.5.1 (`internal_fns.nc_array_forcing`, `generate_dates`) y en su FSM2 (`FSM2.F90`, `FSM2_DRIVE.F90`, `SOLARPOS.F90`, `compil_base.sh`):
    1. MuSA **no lee la variable `time` del NetCDF**. Concatena los archivos en orden alfabético y etiqueta la fila *i* como `date_ini + i·dt`.
    2. FSM2 lee una fila, avanza un paso con ese forzante y escribe el estado con la etiqueta de esa fila. La salida en *t* es, entonces, el estado al final del paso que usó el forzante rotulado *t*.
    3. Con la convención de forkairos (flujo medio de (t − 1 h, t] rotulado *t*), la salida en *t* es el estado al final del intervalo, que es lo correcto. Las observaciones en *t* se comparan con el estado en *t*.
    4. MuSA compila FSM2 con `SWPART = 0`: toda la SW se toma como difusa y la elevación solar es 0. FSM2 no usa la hora para nada físico, así que una etiqueta corrida no cambiaría la física, solo el rótulo de la salida.
    - **Condición:** `date_ini` debe ser la primera etiqueta de forkairos (p. ej. 01:00 para un período que empieza a las 00:00), que el escritor deja en `<carpeta>.json`. Si alguien compila FSM2 con `SWPART = 1`, la posición solar se calcularía al final del intervalo y no a su mitad: un error de media hora en la partición directa/difusa.
- **Paso 3 hecho (22-dic-2026).** `adapters/open_meteo.py`: un solo adaptador con `model` (reemplaza las tres clases de v0.1). Comprobado contra la API con peticiones mínimas el 22-dic-2026 [C]:
  - **E2 confirmado y corregido.** Sin `elevation=nan`, dos puntos en la misma celda de ERA5 recibían −15,1 y −8,5 °C (ajustados a 4317 y 3295 m). Con `elevation=nan` reciben el valor de la celda, y `elevation` devuelve la altura de la celda (3462 m), que se usa como `orog`.
  - **E4 confirmado.** En 2020, `best_match` de la API histórica es idéntico a `ecmwf_ifs`, no a ERA5. El modelo queda siempre fijado.
  - **E3 y E7 corregidos.** Se piden los nodos exactos de la grilla (múltiplos de 0,25° o 0,1°) con `cell_selection=nearest` y se comprueba que la API devuelva esos nodos. El endpoint (histórico o pronóstico) depende del modelo, no de las fechas.
  - Modelos ofrecidos, solo de grilla regular: `era5`, `era5_land`, `ecmwf_ifs025`, `ecmwf_aifs025_single`, `gfs025`. Las grillas irregulares (IFS de 9 km, `gfs_seamless`) quedan fuera.
  - Sin LW (E1) ni nieve (la unidad de nieve de Open-Meteo, cm, tiene una densidad no documentada). Varias coordenadas por petición, caché en disco (reanálisis permanente; pronóstico, 1 h), reintentos ante el límite de llamadas. Condiciones: uso no comercial gratuito, datos CC BY 4.0 con atribución; queda en la procedencia.
  - **Hallazgo:** `era5_land` vía Open-Meteo solo entrega temperatura y humedad; precipitación, radiación, viento y presión vienen vacíos [C]. El adaptador ahora falla nombrando lo que falta. Para ERA5-Land completo hay que ir al CDS (adaptador pendiente, por la acumulación desde 00 UTC).
  - **Primera comparación de productos con el mismo destino** (cabecera a 200 m, julio de 2020, mismas reglas de escalamiento, LW parametrizada en ambos): ERA5 vía Open-Meteo da T media −15,0 °C, HR 78 %, P 221 mm, SW 101 y LW 198 W/m²; HRES-MBCn da −9,0 °C, 68 %, 159 mm, 93 y 225 W/m². **ERA5 es 6 °C más frío y trae 39 % más precipitación.** [H] No se interpreta todavía: es un mes, sin estaciones, y los gradientes difieren (6,5 K/km fijo en ERA5; 6,3 K/km del producto en HRES). Es la comparación que pide el criterio (c) de M2a y toca H-32 (¿HRES demasiado cálido?).
  - **Herbie, postergado:** Open-Meteo ya cubre los pronósticos a 0,25° sin reducir de escala, y Herbie exige `eccodes`/`cfgrib`, delicados en Windows. Se retoma si hace falta otro modelo o producto de pronóstico.
  - 91 tests (uno real contra la API, marcado `network`).
- **Paso 6 hecho, sin la validación cruzada (22-dic-2026).** TopoSCALE (Fiddes y Gruber 2014) para T y HR:
  - **Vocabulario:** `ta`, `hur` y `zg` (altura geopotencial, m) en niveles de presión, con la dimensión `plev` en Pa.
  - **Adaptadores.** `open_meteo.fetch(..., pressure_levels=[700, 600, 500])` pide `temperature_XhPa`, `relative_humidity_XhPa` y `geopotential_height_XhPa`, solo en modelos de pronóstico: la API histórica devuelve vacíos los niveles de `era5` y `ecmwf_ifs` [C], y el adaptador lo dice en vez de entregar NaN. `era5.fetch(..., pressure_levels=...)` agrega peticiones mensuales a `reanalysis-era5-pressure-levels` (temperatura, humedad relativa, geopotencial ÷ g), con los niveles en el nombre de la caché. Este último está probado con un CDS simulado; falta la prueba real (M2a-4).
  - **Escalamiento** (`methods.interpolate_in_height`): después de la interpolación horizontal, T y HR se interpolan linealmente en altura entre los dos niveles que rodean la altura del destino. Fuera del rango se extrapolan con los dos niveles más cercanos, y la fracción extrapolada queda en la procedencia (`extrapolated_fraction`). Con `lapse_rate="auto"` el orden es niveles de presión > gradiente del producto > gradiente fijo. Un gradiente pedido explícitamente sigue mandando. La presión sigue siendo hipsométrica (ahora con la T de los niveles) y el viento solo se interpola.
  - **Limitación declarada:** es temperatura de **atmósfera libre**. No representa inversiones de superficie ni la capa límite (enfriamiento nocturno, calentamiento de laderas). Además, en los Andes el nivel de 850 hPa queda bajo el terreno (~1500 m): se puede pedir, pero no aporta.
  - **Resultado con datos reales** (IFS 0,25° vía Open-Meteo, pronóstico del 22 al 24-dic-2026, 72 h, niveles 850/700/600/500 hPa, cabecera a 200 m) [C]:
    - Alturas medias de los niveles: 1521, 3108, 4335 y 5742 m. El destino (3085-5484 m) queda dentro, sin extrapolar.
    - Frente al gradiente fijo de 6,5 K/km, TopoSCALE da T **1,5 K más cálida** en promedio (p5-p95: −0,9 a +5,1 K). La diferencia crece con la altura: +1,3 K bajo 3500 m y +1,6 K sobre 4500 m. El gradiente efectivo es 6,7 K/km.
    - HR **17 puntos más baja** en promedio (p5-p95: −53 a +9), presión +5 Pa. Tarda 0,7 s.
    - [H] La cola de +5 K y la HR más baja son lo esperable de la atmósfera libre frente a una superficie que se enfría de noche y es más húmeda. No se puede decir cuál acierta sin estaciones (criterio (c) de M2a).
  - **No aplica a HRES-MBCn,** que no trae niveles de presión: para el producto base de SPTC sigue el gradiente del archivo.
  - **Pendiente:** la validación cruzada con TopoPyScale. Necesita archivos ERA5 `PLEV*`/`SURF*` del CDS, o sea credenciales (M2a-4).
  - 101 tests (perfil lineal sintético reproducido exacto, extrapolación, niveles desordenados, plan y adaptadores simulados; uno real contra la API, marcado `network`).
- **Remapeo de la precipitación (22-dic-2026).** `scaling/remap.py`: matriz de áreas de solapamiento exactas entre las celdas del producto (bordes densificados y proyectados al CRS del destino) y las del destino. Sobre esa matriz hay dos métodos que conservan la masa:
  - `conservative`: promedio ponderado por área, constante por tramos.
  - `bilinear_conserving`: la bilineal reescalada por celda del producto, para que cada celda conserve su media. Conserva la masa exacta sobre el destino.
  - **Resultado con datos reales** (HRES-MBCn, julio de 2020, cabecera a 200 m) [C]:

    | Método | P sobre el destino | Razón de masa | Rango por celda | Salto máximo entre celdas vecinas |
    |---|---|---|---|---|
    | Producto (referencia) | 159,21 mm | 1 | | |
    | Bilineal | 158,89 mm | 0,9980 | 141-180 mm | 1,2 mm |
    | `conservative` | 159,21 mm | 1,0000 | 146-180 mm | 34,1 mm |
    | `bilinear_conserving` | 159,21 mm | 1,0000 | 137-197 mm | 16,6 mm |

  - **Decisión de diseño [P]:** la bilineal queda por defecto. Pierde 0,2 % y es suave; los métodos conservativos introducen saltos artificiales de 10-20 % en los bordes de las celdas del producto, que pasarían al SWE. Para que la pérdida quede medida y no supuesta, toda grilla de destino registra en la procedencia `mass_ratio` (destino / producto, antes de cualquier gradiente) y las celdas que quedan fuera del producto. Los otros dos métodos se eligen con `ScalingOptions(precipitation_remap=...)`. Si en otro producto o dominio la razón se aleja de 1, el registro lo muestra.
  - 108 tests (masa exacta de los dos métodos conservativos, campo uniforme sin cambio, razón registrada de la bilineal, los puntos siguen con la bilineal).
- **Estaciones: fuera del alcance de forkairos (22-dic-2026, conversado con el usuario).** Comparar con estaciones valida un producto en un lugar, no la herramienta: es tarea de SPTC (criterio (c) de M2a, decisión M2a-5) o de la tesis. forkairos ya ofrece el puente: `Target.from_points` escala cualquier producto a las coordenadas de las estaciones. Vías para conseguir los datos, de la más rápida a la más lenta: M. Courard, el Explorador Climático del CR2 o la DGA.
- **ERA5 del CDS: una petición por mes y conjunto de datos (23-dic-2026) [C].** La primera prueba real mostró que el diseño de una petición por variable no sirve con el CDS de hoy:
  - Desde octubre de 2026 el CDS tiene "medidas de protección": rechaza una petición si el usuario ya tiene demasiadas en cola para el mismo conjunto de datos (*"Maximum number queued requests for this dataset has been reached. Please configure your scripts to request data sequentially"*). De 12 peticiones mandadas en paralelo (4 a la vez), 9 fueron rechazadas en segundos.
  - Una petición aceptada esperó **5,5 horas en cola** y corrió en 1 minuto. Con 11 peticiones por mes, un mes habría tomado días.
  - **Cambio:** `era5.plan` arma **una petición por mes con todas las variables** (más una con los niveles de presión, si se piden, y la de `orog`). La caché lleva en el nombre el área y un código del conjunto de variables. `era5.download` manda las de cada conjunto de datos **una tras otra** y los dos conjuntos (superficie y niveles de presión) en paralelo. Si el CDS rechaza por cola llena, espera y reintenta (`retry_wait`, 120 s; hasta `max_wait`, 24 h). Los demás errores se juntan y lo ya descargado queda en caché. Se descartó el parámetro `workers` del intento anterior.
  - Al mezclar variables instantáneas y acumuladas, el CDS responde con un zip de dos NetCDF (uno por tipo de paso): se juntan en un archivo.
  - 115 tests (una petición por mes, nunca dos abiertas del mismo conjunto, reintento con cola llena, abandono tras `max_wait`, un fallo no bota el resto).
  - La prueba real (julio de 2020, cabecera, niveles 700/600/500 hPa) quedó en la cola del CDS el 23-dic-2026: dos peticiones aceptadas, sin rechazos.
- **Aplicación, primera versión (23-dic-2026; FK-6 adelantada a pedido del usuario).** `forkairos.app`, en Streamlit con Plotly, que corre en el computador del usuario (donde están las credenciales del CDS):
  - **Cuenca:** archivo (GeoPackage, GeoJSON, KML o shapefile en .zip), ruta en disco o caja; margen en km.
  - **Proveedor:** ERA5 del CDS (con niveles de presión opcionales), los modelos de Open-Meteo y los productos locales con especificación (`hres_mbcn_courard`). Antes de descargar, el mapa dibuja la cuenca, la caja de descarga y **las celdas que traerá la descarga** (comprobado: son las mismas que devuelve el CDS).
  - **Descargas en segundo plano:** cada una corre en su propio proceso (`python -m forkairos.app.runner`) y deja en una carpeta su configuración, la cuenca, un registro, el estado y el resultado con su procedencia. Una petición del CDS que espera horas no bloquea la app y sigue aunque se cierre. Si el proceso muere, la descarga aparece como "interrumpida".
  - **Mapa:** fondo topográfico (OpenTopoMap), satelital, calles o claro; celdas del resultado coloreadas por la altura del modelo o por la media del período de cualquier variable.
  - **Series:** paso horario, diario o mensual; media ponderada por el área de la cuenca en cada celda, media de todas las celdas o una celda. Los flujos se asignan al inicio de su intervalo antes de agregar: el valor rotulado 00:00 cuenta para el día anterior. La precipitación se muestra como lámina (mm por hora, día o mes). Exportable a CSV.
  - **Análisis:** resumen del período ponderado por la cuenca (precipitación en mm/día y total; dirección del viento con media circular), tabla mensual, peso de cada celda con su altura, validación del formato y procedencia; descarga del NetCDF y del `.json`.
  - **Prueba real** con la cuenca de El Yeso (`SnowDA7/data/insumos/cuenca_yeso.gpkg`, 625 km², solo leída) y ERA5 vía Open-Meteo, julio de 2020, margen de 5 km [C]: 4 × 4 celdas, 5 con peso en la cuenca (23, 39, 34, 4 y 1 %); P 232 mm en el mes, T media −8,7 °C. Tardó 4 s.
  - **Hallazgo:** la librería netCDF4 en Windows no escribe en rutas con tildes. Las carpetas de las descargas usan solo ASCII ("Río Yeso" → `rio_yeso`).
  - Escucha solo en `localhost`: lanza descargas y lee rutas del computador, así que no se expone a la red.
  - 129 tests (lectura de los formatos de cuenca, celdas planificadas = celdas descargadas, pesos por área, unidades y agregación diaria de la precipitación, ciclo completo de una descarga, fallo y proceso perdido, y la página completa sin navegador).
  - **Pendiente [P]:** ~~escalamiento y escritores (MuSA, CHM) desde la app~~ (hecho: la exportación a MuSA, el 29-dic-2026; la de CHM, antes), comparación de dos productos en la misma cuenca, DEM propio para comparar la altura de las celdas con la de la cuenca.
- **Prueba real de ERA5 en el CDS, terminada (23-dic-2026) [C].** Julio de 2020, cabecera (2 × 2 celdas), niveles 700/600/500 hPa: **11,6 h** en total, casi todo de cola (niveles: 5,6 h de cola y 8 min de cálculo; superficie: unas 11,5 h de cola). Sin rechazos. Resultado en `outputs/era5_D011_2020-07.nc`.
  - **Hallazgo:** la humedad relativa del CDS en niveles de presión llega a **123 %** (sobresaturación respecto del hielo, entre −30 y 0 °C; 8,5 % de los valores sobre 105 %). El validador rechazaba el archivo. El rango de `hur` pasó a 0–160 %; el escalamiento ya recorta la `hurs` derivada a 100 %.
- **ERA5 desde la copia ARCO de Google, `era5_arco` (23-dic-2026; idea del usuario a partir de un "ERA5 data downloader" visto en LinkedIn).** Google publica ERA5 completo en `gs://gcp-public-data-arco-era5` (Carver et al., https://github.com/google-research/arco-era5), sin cuenta, cola ni límite de costo. Leído por HTTPS, sin `gcsfs` ni `zarr`; solo `numcodecs` para descomprimir.
  - **Lo que tiene** (leído del índice del archivo, 23-dic-2026) [C]: horario, 0,25°, desde 1940-01-01; ERA5 definitivo hasta 2026-09-30 y ERA5T (preliminar) hasta 2026-12-17. Las mismas variables de superficie que el CDS (con `strd` y `geopotential_at_surface`) y 37 niveles de presión con `temperature`, `geopotential` y `specific_humidity`. No trae `relative_humidity` en niveles ni ERA5-Land.
  - **La limitación:** cada bloque es una hora del globo entero (~2,5 MB por campo de superficie; ~85 MB por campo de niveles, con sus 37 niveles). Para una cuenca chica igual se baja el globo y se recorta al vuelo. Medido con la conexión del usuario: un día de superficie (8 variables), 0,47 GB en ~20 s (**un mes, ~10 min**); un día de niveles (t, z, q), 6 GB en ~140 s (un mes, ~1 h 15 min).
  - **Diseño:** un NetCDF por día con el formato de los archivos del CDS, convertido con el mismo `era5.from_files`, que ahora acepta otro rótulo de procedencia. Si se corta, lo ya escrito queda en caché. Avisa en la procedencia los días ERA5T y rechaza fechas fuera del archivo.
  - **Comparación con el CDS** (cabecera de El Yeso, 1 y 2 de julio de 2020) [C]: los 10 campos de superficie y la altura son iguales a la precisión de empaquetado del CDS (diferencia relativa ≤ 5e-4), incluida la hora de los acumulados (el sol aparece de 12 a 22 UTC con la hora que termina en el rótulo). En niveles, `ta` y `zg` son iguales.
  - **`hur` no es idéntica:** se deriva de la humedad específica con la saturación del IFS (agua, hielo o mezcla). Sobre el terreno (600 y 500 hPa), mediana 0,6–3 puntos y percentil 99 10–14 puntos; bajo el terreno (700 hPa, todas las celdas están sobre 3.200 m) ambas fuentes extrapolan y difieren ~30 puntos. [H] el CDS interpola la humedad relativa misma y aquí sale de la específica interpolada. [T] ver cuánto cambia la `hurs` escalada con TopoSCALE.
  - En la app es el primer proveedor ("ERA5 horario (copia ARCO de Google, sin cola)"), con el tráfico estimado en GB antes de lanzar.
  - 139 tests (con un archivo falso en memoria: índices de la caja, también cruzando 0°; valores y unidades; caché sin red; ERA5T; variable faltante; humedad del IFS sobre agua y hielo; niveles; estimación; descarga desde la app).
- **Efecto de la `hur` de ARCO en TopoSCALE (23-dic-2026) [C].** Cabecera de El Yeso, 1–7 jul 2020, grilla de 200 m (DEM de 3.085–5.484 m), `hurs` escalada con los niveles 700/600/500. Se comparó el CDS completo contra el CDS con la `hur` de ARCO; el resultado es igual a usar todo ARCO, porque lo demás es idéntico.
  - Diferencia media −9,4 puntos (ARCO más seco), mediana 6,5, percentil 99 38. El 40 % de las horas-píxel difiere más de 10 puntos. **No es despreciable.**
  - Está concentrada abajo: 23 puntos de error medio entre 3.085 y 3.500 m, 12 entre 3.500 y 4.200 m, y 1,6 sobre 4.200 m.
  - **Causa:** la altura media del nivel de 700 hPa es 3.060 m, bajo el terreno de las 4 celdas (3.240–3.966 m). El 62 % de los píxeles está bajo la altura media del nivel de 600 hPa (4.248 m), así que TopoSCALE interpola entre 600 y un 700 que **ambas fuentes extrapolan**: la `hur` media ahí es 89 % en el CDS y 58 % en ARCO.
  - **Contraste con la superficie:** la humedad a 2 m de las celdas, real y no extrapolada, promedia 79–86 % en la semana. Bajo 3.500 m, la `hurs` escalada da 87 % con el CDS, 64 % con ARCO y 77 % con humedad específica constante.
  - **Revisión (el usuario preguntó si un ancla de superficie tenía asidero):** ECMWF ya define qué hay bajo el terreno. *"Wind and relative humidity are both constant below model surface and equal to the lowest model level values"*, y la temperatura se extrapola desde la superficie (ECMWF 2011, citado por Fiddes y Gruber 2014, secc. 2.2, doi:10.5194/gmd-7-387-2014). En el CDS, la `hur` enterrada de 700 hPa sigue a la `hurs` de 2 m con correlación 0,95–0,97 en las cuatro celdas [C]. Fiddes y Gruber usan los niveles tal cual, incluidos los enterrados, y TopoPyScale usa el nivel más bajo sin descartarlos (`toposcale_core.interpolate_vertical`, rama main, 23-dic-2026). **El error era del adaptador de ARCO:** derivaba la humedad desde la específica con la temperatura extrapolada, más cálida, mientras ECMWF mantiene constante la relativa. TopoSCALE queda como está.
  - **Corrección:** `era5_arco.underground_humidity`. En los niveles bajo la `orog` de la celda, `hur` es la humedad relativa a 2 m (de `tas` y `tdps`, con la saturación mixta del IFS), que reemplaza al nivel más bajo del modelo que ARCO no trae. Con niveles de presión, `tas` y `tdps` siempre se descargan. La procedencia anota la fracción reemplazada.
  - **Medición repetida** (misma semana y grilla) [C]: `hur` de 700 hPa, 91 % en ARCO contra 89 % en el CDS (antes 58 %). `hurs` escalada: diferencia media −1,3 puntos (antes −9,4), error medio 2,0 (antes 9,4), percentil 99 11 (antes 38); horas-píxel con más de 10 puntos, 1,4 % (antes 40 %). Por altura: 3,3 puntos bajo 3.500 m (antes 23), 2,0 entre 3.500 y 4.200 m y 1,5 sobre 4.200 m. Lo que queda es la diferencia de la `hur` sobre el terreno ya descrita.
  - Queda la limitación general de TopoSCALE: sobre el terreno del modelo entrega atmósfera libre, sin inversiones ni capa límite, con cualquier fuente.
- **Exportar a CHM desde la app (23-dic-2026, a pedido del usuario).** Sección "Exportar a CHM 1.5" en la pestaña Análisis: escribe el resultado cargado en la grilla nativa (CHM escala por sí mismo) con el escritor `chm` ya existente, más su procedencia, que encadena la del resultado. Archivo en `<descarga>/chm/forcing_chm.nc`, descargable desde la app.
  - **Gradiente térmico** (`t_lapse_rate`, que pide `Dist_tlapse`, el módulo de temperatura de la configuración de SnowDA7): constante (por defecto 0,0065 K/m; el forzante HRES-MBCn de Courard trae 0,0063–0,0065 °C/m, positivo = enfría con la altura, la misma convención) [C]; el del producto, si lo trae; ninguno (para `t_no_lapse`); o **desde los niveles de presión** [P]: por hora y celda, entre los dos niveles más bajos **sobre** la superficie de la celda (los enterrados se saltan, por lo visto con la humedad), recortado a −0,005…0,0098 K/m como `local_lapse_rate`; si no hay dos niveles sobre la superficie, 0,0065. Es gradiente de atmósfera libre: no ve inversiones.
  - **Cobertura:** avisa si parte de la cuenca queda fuera del rectángulo de los centros de celda (CHM extrapola ahí) y sugiere subir el margen.
  - **Prueba real** [C]: cuenca de El Yeso, margen de 5 km, ERA5 de ARCO con niveles 700/600/500, 1–2 jul 2020 (5 min de descarga). 4 × 4 celdas, cuenca 100 % cubierta, archivo de 89 kB con `t`, `rh`, `p`, `u`, `vw_dir`, `press`, `Qsi`, `Qli`, `t_lapse_rate` y `z`, con los nombres y unidades del formato de SnowDA7. Gradiente desde niveles: media 0,0057 K/m (0,0020–0,0086), sin recortes ni valores de respaldo.
  - 146 tests (gradiente desde niveles: salta el nivel enterrado, respaldo y recorte; exportación con las tres opciones; rechazo si faltan variables; cobertura).
  - [T] Correr CHM con este forzante (en el clúster, con la configuración de SnowDA7) antes de usarlo en serio: hasta ahora solo se comprobó el formato.
- **Remuestreo a otra grilla, `forkairos.regrid` (23-dic-2026, a pedido del usuario).** Lleva un resultado a una grilla regular lat-lon: la de CR2MET (0,05°, centros en x,x25/x,x75) o la que se indique. La precipitación va conservativa, con la superposición exacta en la esfera (separable en grillas regulares); el resto, bilineal, incluida la altura `orog`, así temperatura y terreno quedan coherentes para CHM. Viento y punto de rocío se recalculan. **No agrega información**: sirve para comparar productos en la misma grilla, para preparar una corrección de sesgo contra CR2MET (fuera de forkairos) o para dar a CHM más puntos. En la app es una opción de la exportación a CHM (nativa, CR2MET u otra).
  - **Prueba real** [C]: el resultado ERA5 de El Yeso (4 × 4 celdas) pasó a 19 × 19 celdas de CR2MET. Los 16 × 14 centros del forzante HRES-MBCn de Courard están todos entre ellos: la grilla calza con la de CR2MET que usó Courard.
  - Solo cubre las celdas de destino que caen completas dentro del dominio de origen; nada se extrapola.
  - 149 tests (ejes de CR2MET, conservación de la precipitación sobre la misma área, valor bilineal, viento recalculado, paso a elección).
- **Descarga de DEM, `forkairos.dem` (24-dic-2026, a pedido del usuario, para armar otra cuenca como Mataquito).** Baja el DEM del dominio y lo deja listo para `Target.from_dem`: GeoTIFF en el UTM de la cuenca (u otro CRS métrico), a la resolución nominal del producto o a otra, con un margen (5 km por defecto) para el horizonte de las celdas del borde, y su procedencia al lado. `DemResult.target(resolución)` arma el destino directamente.
  - **Cuatro productos, públicos y sin cuenta** [C, 24-dic-2026]: Copernicus GLO-30 y GLO-90 (AWS Open Data; DSM, alturas sobre EGM2008; doi:10.5270/ESA-c5d3d65); NASADEM HGT v001 (Planetary Computer; DEM de SRTM, febrero de 2000, solo entre 60° N y 56° S; EGM96; doi:10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001); ALOS AW3D30 (Planetary Computer; DSM de PRISM, 2006–2011; EGM96; Tadono et al. 2014, doi:10.5194/isprsannals-II-4-71-2014). Planetary Computer pide un token SAS anónimo, que se pide en cada corrida y no se guarda en la procedencia.
  - Todos son COG en teselas de 1° nombradas por la esquina suroeste: se leen solo los bloques del dominio. Una tesela que no existe (HTTP 404) es mar: Copernicus no publica teselas de océano y dice suponer 0 m; se hace igual con los demás y se anota. Los vacíos que queden se cuentan y quedan como NaN.
  - **Prueba real, El Yeso** (cuenca + 2 km, margen 5 km, 30 m): 6–23 s por producto, 1.585 × 1.621 celdas, sin vacíos. Entre productos: NASADEM − GLO-30 +0,2 m de media y 6,4 m de error medio absoluto; AW3D30 − GLO-30 +4,9 y 6,4.
  - **El DEM de 200 m del ejemplo (`outputs/example/musa/DEM/DEM.nc`) queda 33–38 m más alto que los cuatro, de forma pareja** (error medio absoluto igual al sesgo). La ondulación del geoide ahí es de 30–31 m (EGM96 y EGM2008, con PROJ). [H] Ese DEM está en alturas elipsoidales (por ejemplo, un DEM de ALOS PALSAR RTC) y no sobre el geoide. Importa: ~35 m equivalen a ~0,2 K con 0,0065 K/m en la temperatura escalada. Falta saber de dónde venía [T].
  - **Prueba real, Mataquito** (cuencas de CAMELS-CL): Colorado en junta con Palos (7112001) con GLO-30, 20 s, sin vacíos; Mataquito en Licantén (7123001), que llega a la costa, con GLO-90, 29 s. Ambas dan un `Target` de 500 m sin problemas.
  - Los DSM incluyen la vegetación: en cuencas con bosque (Mataquito bajo) suben el terreno en la altura del dosel. Para la nieve sobre la línea de árboles da lo mismo; abajo conviene NASADEM o anotarlo.
  - 155 tests (nombres de teselas; teselas que cubren una caja; un plano sintético sobrevive la reproyección; tesela ausente = mar; vacíos; `Target` desde el resultado; errores; token en caché; uno con red, opcional).
- **DEM en la app (24-dic-2026, a pedido del usuario).** Sección "4 · DEM (opcional)" en la barra lateral: producto, resolución (la nominal o más gruesa) y "solo el DEM". La descarga baja el DEM primero (segundos) a `<descarga>/dem/`, así está aunque el forzante espere en la cola del CDS; si el DEM falla, el forzante sigue y el error queda anotado. Cada descarga muestra tamaño, resolución y rango de alturas del DEM, con un botón para bajarlo. Prueba real [C]: solo DEM, Colorado en junta con Palos, GLO-30, 26 s. 158 tests.
- **HRES desde ECMWF Open Data, `adapters.ecmwf_open` (27-dic-2026, idea del usuario: incorporar HRES como fuente, con su límite hacia atrás).** Pronóstico HRES oficial de ECMWF, CC BY 4.0, sin cuenta. Se lee del espejo de Google (`storage.googleapis.com/ecmwf-open-data`), rápido; el de AWS responde "SlowDown" con pocas peticiones seguidas y queda de respaldo. Cada archivo GRIB2 es global, pero su índice da los bytes de cada campo: solo se bajan los pedidos.
  - **Serie continua:** une las corridas de 00 y 12 UTC con plazos de 3 a 12 h. El día D tiene los ocho intervalos de 3 h de D (D 03:00 … D+1 00:00). Los acumulados se restan dentro de cada corrida, así un total de 3 h nunca mezcla dos corridas. **Paso de 3 h**: en MuSA, `dt = 10800` (el escritor ahora anota el paso real, no 3600). **No es reanálisis.**
  - **Lo que hay y desde cuándo** [C, leyendo los índices del archivo, 27-dic-2026]: 0,25° desde feb-2024, pero el punto de rocío y la radiación descendente (`2d`, `ssrd`, `strd`) recién desde el **6-mar-2024**; la altura del modelo (`z` en el paso 0) desde el 3-dic-2024 (antes se toma la de ese día y se anota); nieve y nubosidad (`sf`, `tcc`) desde el 21-nov-2025. 0,1° desde la corrida de 12 UTC del 20-oct-2026 (primer día completo, el 21). Niveles 1000–50 hPa: **no hay 550, 650 ni 750 hPa**. El plan rechaza fechas, variables o niveles que el archivo no tiene.
  - **Prueba real, El Yeso** [C]: un día con niveles 700/600/500, 25 s y 0,45 GB a 0,1° (5 × 6 celdas); 17 s y 0,08 GB a 0,25°. Unidades revisadas campo por campo contra la clave `units` del GRIB. Contra ERA5 (ARCO), 1-jul-2025, misma grilla de 0,25°: la radiación sube en el mismo intervalo (desacumulación bien alineada); las diferencias de valor siguen a la topografía de cada modelo (hasta ±600 m entre celdas). Cadena completa por el runner de la app: DEM GLO-90, HRES 0,1°, TopoSCALE con niveles, radiación con terreno y escritura MuSA.
  - En la app: "ECMWF HRES 0,1°" y "0,25°", con fechas disponibles (la última corrida de 12 UTC publicada), tráfico estimado, aviso si el período o los niveles no sirven, y progreso por día.
  - **CHM con paso de 3 h (28-dic-2026, pregunta del usuario).** CHM toma su `dt` del espaciado del forzante, sin exigir 1 h, pero lee la precipitación como **mm por paso**: FSM divide `p_rain` y `p_snow` por `dt` [C, `src/modules/fsm.cpp` y `src/metdata.cpp`, rama develop]. El escritor la escribía siempre en mm/h (tasa × 3600): con HRES, CHM habría recibido un tercio de la precipitación. Ahora multiplica por el paso real (unidades `mm/hr` si es horario, como SnowDA7; `mm` si no) y anota el `dt` en la procedencia. Con datos horarios el archivo no cambia.
  - **Exportar a MuSA desde la app (29-dic-2026, pedido del usuario).** `core.export_musa` escala el resultado de un trabajo al DEM del trabajo (o a otro GeoTIFF proyectado) en el recuadro de la cuenca, a la resolución que se elija, con `ScalingOptions(model="fsm2")`, y escribe `musa/forcing/*.nc` (un archivo por mes o por día), `musa/DEM/DEM.nc`, `musa/mask/mask.nc` y `musa/forcing.json`. La máscara sigue lo que lee MuSA v2.5.1 [C, `internal_fns.obs_array`]: variable `mask`, 1 en las celdas con el centro en la cuenca y NaN fuera. La app muestra el tamaño de la grilla antes de escribir y, al terminar, los valores de `config.py` (`nc_forcing_path`, `dem_path`, `nc_maks_path`, `date_ini`, `date_end`, `dt`). Si el producto no trae onda larga, se parametriza con Crawford y Duchon. Probado con un trabajo real de HRES 0,1° en El Yeso (2 días, 57 × 46 celdas de 500 m, 2490 en la cuenca, `dt = 10800`, 2,4 s). [H] En 0,01 % de los valores la humedad escalada queda bajo 1 % (cumbres sobre 5000 m); falta ver si viene de extrapolar los niveles de presión. 179 tests.
  - [H] El ensamblado con plazos de 3–12 h es la práctica habitual para series de pronóstico; falta ver cuánto difiere de usar también las corridas de 06 y 18 UTC (stream `scda`, plazos más cortos).
  - 171 tests (grilla y rutas, rechazos del plan, ensamblado y desacumulación con un archivo simulado, estructura antigua del archivo, unidades, app; uno con red, opcional).
- **Siguiente:** armar Mataquito de punta a punta (DEM, ERA5, CR2MET, exportación); correr CHM con el forzante exportado; validación cruzada con TopoPyScale; adaptador de ERA5-Land del CDS; exportar a MuSA desde la app.

## 6. Decisiones (el usuario, 22-dic-2026)

| ID | Decisión |
|---|---|
| FK-1 | **Las dos cosas:** forkairos v2 es un proyecto propio, con usuarios fuera de SPTC, y además la capa de forzantes de SPTC y SnowDA7, que lo instalan en versión fijada. Consecuencia: el núcleo no puede depender de nada de SPTC ni de SnowDA7; los escritores para CHM y MuSA viven en forkairos, no en esos proyectos |
| FK-2 | Rama `v2` en `Jano01/forkairos`; `main` queda como v0.1 |
| FK-3 | Open-Meteo se mantiene en segundo plano (pronóstico y pruebas rápidas). Revisar qué otras fuentes hay: sección 7 |
| FK-4 | Código y API en inglés; documentos de método en español |
| FK-5 | Umbrales de "necesario" configurables, con valores de partida reportados |
| FK-6 | *(Adelantada el 23-dic-2026 a pedido del usuario: primera versión en `forkairos.app`, ver Avance.)* Idea para el final, **no ahora**: una herramienta de visualización tipo software (explorar forzantes, comparar productos, ver las decisiones de escalamiento). Primero el producto principal. Para no cerrarle la puerta, la v2 deja todo lo que una interfaz necesitaría en la procedencia `.json` y en el formato intermedio |

## 7. Otras fuentes y herramientas (búsqueda del 22-dic-2026)

### 7.1 Productos

| Producto | Qué es | Acceso | Para forkairos |
|---|---|---|---|
| ERA5 | Reanálisis global, 0,25°, horario, desde 1940; trae LW (`strd`), orografía (`z`) y niveles de presión | CDS (cuenta gratuita). Copias en la nube: ARCO-ERA5 de Google en Zarr, 1940 a mayo de 2023 y **sin actualizar** [C, documentación de Google Cloud]; copia Icechunk/Zarr de Earthmover en AWS, con o sin cuenta de AWS [C, registro de AWS] | Adaptador principal. La copia en la nube evita la cola del CDS para años anteriores a 2023 |
| ERA5-Land | 0,1°, horario, desde 1950; sin niveles de presión | CDS; también en Google Earth Engine (`ECMWF/ERA5_LAND/HOURLY`) [C]. El CDS tiene una versión ARCO en beta, con credenciales [C] | Segundo adaptador si 0,25° es demasiado grueso. Ya trae su propia corrección por elevación [H: verificar], igual que Open-Meteo: cuidado con escalar dos veces |
| CR2MET v2.5 | P diaria y T máx./mín. diarias, 0,05°, Chile continental, 1960-2021; versiones `R1` (3 meses de latencia) y `NRT` (~9 días) | Zenodo, doi:10.5281/zenodo.7529682 [C]; FTP del CR2 | **No es forzante horario.** Referencia para corrección de sesgo y validación; es la referencia de MBCn en HRES-MBCn (H-25) |
| HRES-MBCn (Courard) | 0,05°, horario, abr-2014 a mar-2023, T y P corregidas | Archivo en el clúster | Adaptador `local`; línea base de SPTC |
| ECMWF IFS/AIFS open data y GFS | Pronósticos operacionales, 0,25° | ECMWF Open Data; NOAA NODD (AWS, Google, Azure) | Modo pronóstico. Mejor directo (vía Herbie, abajo) que a través de Open-Meteo, por E2 |
| MSWX (GloH2O) | 0,1°, basado en ERA5 con corrección de sesgo | A pedido, licencia CC BY-NC 4.0 [C, guía de terceros]; resolución temporal y variables (¿LW?) por confirmar [T] | Candidato a evaluar: licencia no comercial, compatible con investigación |
| Princeton GMFD (RDA d314000) | 3-horario, 0,25° y 1°, con SW, LW, humedad, presión y viento reducidos por elevación | CC BY 4.0 [C] | **Descartado:** termina en 2010 |
| MERRA-2 | Reanálisis de NASA, ~0,5°, horario, con LW [H] | Earthdata (cuenta gratuita) [H] | Opcional, para comparar reanálisis; no prioritario |

### 7.2 Herramientas parecidas (qué reusar y en qué se diferencia forkairos)

| Herramienta | Qué hace | Relación con forkairos |
|---|---|---|
| **Herbie** (`herbie-data`) | Descarga y lee pronósticos (GFS, GEFS, HRRR, IFS y AIFS de ECMWF Open Data, y otros) desde NOMADS y la nube, bajando solo las variables pedidas por rangos de bytes [C, PyPI] | **Reusar** como motor del adaptador de pronóstico, en vez de mantener código propio de GFS/IFS |
| **TopoPyScale** | TopoSCALE sobre datos con convenciones de ERA5; salida en clústeres, puntos o grilla [C, PyPI] | Referencia y validación cruzada del escalamiento (4.3) |
| **CWARHM / datatool** | Flujo reproducible de SUMMA/mizuRoute: descarga y fusión de ERA5, invariantes, recorte [C, documentación] | Mismo principio (Knoben et al. 2022), atado a un modelo; forkairos es el paso independiente del modelo |
| **EASYMORE** | Remapeo de grillas a unidades de cálculo (polígonos, cuencas, HRU) por área [C, GitHub] | Útil para el destino "malla de CHM o unidades" (4.2), en vez de escribirlo |
| eWaterCycle, era5cli | Generación de forzantes desde ERA5 para varios modelos; descarga de ERA5 por línea de comandos | Antecedentes; no aportan escalamiento por terreno |

**El nicho de forkairos v2**, que ninguna de estas cubre junta: (1) cualquier producto, incluidos archivos locales ya corregidos, al mismo formato; (2) un escalamiento que **decide por variable si hace falta y si se puede**, y lo registra; (3) escritores para modelos de nieve (CHM, FSM2/MuSA) con las lecciones de H-17 sobre etiquetas y unidades. Para descargar, conviene apoyarse en `cdsapi` y Herbie en vez de reimplementar.

## Referencias (DOI por verificar antes de citar, según la regla de los proyectos)

- Cannon, A. J. (2018). Climate Dynamics 50, 31-49. doi:10.1007/s00382-017-3580-6 [C en SnowDA7]
- Fiddes, J. y Gruber, S. (2014). TopoSCALE v.1.0. Geoscientific Model Development 7, 387-405. doi:10.5194/gmd-7-387-2014 [C, Crossref 22-dic-2026]
- Filhol, S. et al. (2023). TopoPyScale. Journal of Open Source Software 8(86), 5059. doi:10.21105/joss.05059 [T]
- Knoben, W. J. M. et al. (2022). CWARHM. Water Resources Research. doi:10.1029/2021WR031753 [C en SnowDA7]
- Liston, G. E. y Elder, K. (2006). MicroMet. Journal of Hydrometeorology 7, 217-234. doi:10.1175/JHM486.1 [T]
- Usadas en `scaling/methods.py`, DOI por buscar y verificar [T]: Erbs, Klein y Duffie (1982), Solar Energy 28, 293-302 (fracción difusa); Konzelmann et al. (1994), Global and Planetary Change 9, 143-164 (emisividad de cielo despejado); Crawford y Duchon (1999), J. Appl. Meteor. 38, 474-480 (nubosidad desde la razón solar); Allen et al. (1998), FAO-56, ec. 37 (SW de cielo despejado); Spencer (1971) e Iqbal (1983) (geometría solar); Alduchov y Eskridge (1996), J. Appl. Meteor. 35, 601-609 (presión de vapor, en `units.py`); Hersbach et al. (2020), QJRMS, doi:10.1002/qj.3803 (ERA5).
- DEM (`dem.py`) [C, doi.org y metadatos, 24-dic-2026]: European Space Agency (2022), Copernicus DEM, doi:10.5270/ESA-c5d3d65; NASA JPL (2020), NASADEM Merged DEM Global 1 arc second V001, doi:10.5067/MEaSUREs/NASADEM/NASADEM_HGT.001; Tadono, T. et al. (2014), Precise global DEM generation by ALOS PRISM, ISPRS Annals II-4, 71-76, doi:10.5194/isprsannals-II-4-71-2014.
