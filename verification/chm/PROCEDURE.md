# Prueba de integración con CHM 1.5: procedimiento

Estado al 29-dic-2026: **caso A ejecutado y aprobado**, con autorización del usuario (ver
§7). Lo que sigue es el procedimiento tal como se preparó; la §2 conserva el estado previo a la
corrida.

Las fuentes sobre CHM 1.5 son la documentación de SnowDA7, leída sin modificarla:
`docs/FORZANTE.md`, `docs/CONFIG_CHM.md`, `CLAUDE.md`, `scripts/lib/chm.sh` y
`tools/forzante/preparar_forzante_cf.py`. A esto se suma la revisión del código de CHM (develop)
anotada en `src/forkairos/writers/chm.py`.

## 1. Versión de CHM

`chm/1.4.5-mpi-openmp-zen4-u`, que usaron la tesis y SnowDA6, **ya no está en el clúster**.
SnowDA7 corre CHM 1.5.4:

| Módulos (`module load`) | Comentario |
|---|---|
| `gcc/14.2.0-nlhpc openmpi/5.0.8-zen4-o chm/1.5.4-mpi-zen4-j` | Opción por defecto de SnowDA7. La probó `chm-da`, con el open loop de julio de 2020 en la malla de El Yeso. |
| `gcc/14.2.0-nlhpc openmpi/5.0.7-zen4-t chm/1.5.4.1-mpi-openmp-zen4-y` | La más reciente. En ella cambian `output.ugrid` y `checkpointing.on_frequency`. |

Se propone la 1.5.4, la misma de `chm-da`, para que la comparación del caso A sea directa.

## 2. Qué está demostrado y qué no

| Afirmación | Estado | Evidencia |
|---|---|---|
| El escritor CHM de forkairos, aplicado al forzante HRES-MBCn original, conserva sus valores y marcas | **Demostrado** | `chm_forcing_equivalence.py` (1), julio de 2020, 16 × 14 celdas, 744 pasos: `t`, `t_lapse_rate`, `rh`, `p`, `u`, `vw_dir`, `press`, `Qsi` y `z` con diferencia máxima ≤ 3·10⁻¹⁴ y las mismas marcas (`results/chm_equivalence.json`) |
| El resultado es equivalente, para CHM 1.5.4, al archivo CF con que CHM 1.5.4 **efectivamente** corrió (SnowDA7 `data/forcings/forz_ECMWF_ElYeso_cf.nc`, md5 `fa3ad8bca07ad1df7590556a3c0526b8`) | **No demostrado**: el archivo está en el clúster y no hay copia local | `chm_forcing_equivalence.py --reference` (2) lo decide de forma automática con `chm_compare.py`. Se ensayó con una **reconstrucción local** hecha con el `convertir()` de SnowDA7 (md5 distinto): equivalente, sin ninguna comprobación fallida (`results/chm_equivalence_reconstruction.json`). Eso prueba la comparación, no la equivalencia directa. |
| La etiqueta `W m-2` (forkairos) frente a `Wm-2` (SnowDA7) en `Qsi` no cambia lo que CHM lee | Comprobado en el código fuente de CHM 1.5.4 [C] | `src/metdata.cpp` (etiqueta 1.5.4) usa la unidad solo para convertir `p` en `m` (×1000), `t` en `K` (−273,15) y `rh` en `1` (×100); cualquier otra cadena se ignora. `chm_compare.py` compara ese efecto y deja la diferencia de cadena como información. |
| CHM 1.5 lee un archivo escrito por forkairos | **Pendiente** | Requiere la corrida (caso A) |
| CHM corre con un forzante de otro producto preparado por forkairos (ERA5, con el gradiente térmico tomado de los niveles de presión) | **Pendiente**; parece compatible | Caso B |
| `Qli` (onda larga) es útil para CHM | Solo parece compatible | La leen `Longwave_from_obs` y `lw_no_lapse`, no `Sicart_ilwr`, que es el módulo que usan la tesis y SnowDA7 |

## 3. Contrato del forzante (escritor `forkairos.writers.chm`)

| forkairos | CHM | `standard_name` | Unidades escritas | Lo usa (configuración de SnowDA7) |
|---|---|---|---|---|
| `tas` | `t` | `air_temperature` | `C` | `Dist_tlapse` |
| `tas_lapse_rate` | `t_lapse_rate` | `air_temperature_lapse_rate` | `C/m` | `Dist_tlapse` |
| `hurs` | `rh` | `relative_humidity` | `%` | `rh_from_obs` |
| `pr` | `p` | `precipitation_amount` | `mm/hr` (mm por paso; `mm` si el paso no es de 1 h) | `p_lapse` |
| `sfcWind` | `u` | `wind_speed` | `m/s` | `U_R` → `WindNinja`, `scale_wind_vert` |
| `sfcWindDir` | `vw_dir` | `wind_from_direction` | `degree` | `WindNinja` |
| `ps` | `press` | `surface_air_pressure` | `Pa` | ninguno |
| `rsds` | `Qsi` | `surface_downwelling_shortwave_flux` | `W m-2` | `iswr_from_obs` |
| `rlds` | `Qli` | `surface_downwelling_longwave_flux` | `W m-2` | `Longwave_from_obs`, `lw_no_lapse` |
| `orog` | `z` | `geopotential_height` | `m` | altura de cada estación virtual |

**Formato.** NetCDF4 CF-1.7, con dimensiones `time` (ilimitada, `proleptic_gregorian`, horas
desde 1970), `latitude` y `longitude` (1D). Las variables son float64.

**Tiempo.** Cada marca es el fin de la hora: la de 01:00 cubre de 00:00 a 01:00. CHM toma el paso
del espaciado del archivo, y `p` es la cantidad caída en ese paso. Un período `start..end` va de
`start 01:00` a `end+1 00:00`, que son las mismas marcas que el forzante de SnowDA7.

**Espacio.** Se escribe la grilla nativa del producto. CHM trata cada celda como una estación
virtual y la interpola a la malla (`idw`, 4 vecinas), corrigiendo por altura con `z`. El escritor
**rechaza** las grillas ya escaladas por forkairos, porque CHM aplicaría sus correcciones por
segunda vez. La grilla debe cubrir toda la malla con margen; la de HRES va de −33,97 a −33,22 y de
−70,38 a −69,72.

**Viento.** `u` está a 10 m, y el filtro `scale_wind_speed` (`Z_F` = 10) del forzante lo lleva a la
altura de referencia. Cuando la dirección no está definida (calma), el escritor falla por defecto.
Con `undefined_direction="persist"` repite la última dirección definida de la celda y registra
cuántos casos hubo; en el HRES de julio de 2020 no hubo ninguno.

**Radiación.** `Qsi` es la global horizontal, sin corrección por terreno (la aplica CHM). Si el
producto no trae `Qli`, CHM la parametriza (`Sicart_ilwr`).

## 4. Casos propuestos

**Caso A, equivalencia (prioritario).**
- Forzante: `forcing_chm.nc` de `chm_forcing_equivalence.py`, HRES-MBCn de julio de 2020, 6 MB.
- Configuración: la misma de la corrida de `chm-da` o del open loop de SnowDA7 (plantilla
  `configs/config_template.json` vía `config_chm`). Solo cambian `forcing.file`, `prj_name` y la
  carpeta de salida.
- Período: 2020-07-01 01:00 a 2020-07-31 23:00, la malla `EY_16dir_T15_V2_perm_mesh.np44.partition`
  y 44 rangos.
- Hay que confirmar con el registro de `chm-da` qué fechas y estado inicial usó (con o sin
  calentamiento), para comparar lo mismo con lo mismo.

**Caso B, otro producto (funcional).**
- Forzante: ERA5 (ARCO) sobre la extensión de la malla, julio de 2020, con niveles 700/600/500 hPa.
  Se escribe con `forkairos.app.core.export_chm(..., lapse="levels")`, que calcula
  `t_lapse_rate` desde los niveles. La caché local solo cubre el recuadro D-011 (10 km), así que
  falta descargar la extensión de la malla de ARCO: gratis, sin clave, unos 31 archivos diarios de
  pocos MB. Esta descarga no se ha hecho.
- Configuración: la del caso A.
- Este caso prueba que CHM corre con un forzante de grilla gruesa (0,25°) preparado por forkairos.
  No dice nada de la calidad de ERA5 en El Yeso.

## 5. Criterios de aceptación

**Caso A.**
1. CHM arranca, lee el forzante sin errores de variables ni de unidades y termina el período.
2. El registro de CHM (`chm.out`) muestra que `t`, `t_lapse_rate`, `rh`, `p`, `U_R`, `vw_dir`,
   `Qsi` y `z` se cargaron. Si CHM rechaza la etiqueta `W m-2`, se registra y se corrige el
   escritor.
3. La salida UGRID (`swe`, `snowdepthavg_vert`) es **idéntica**, o difiere solo en el redondeo de
   la compresión, a la de la corrida con `forz_ECMWF_ElYeso_cf.nc` con la misma versión,
   configuración y estado inicial. Hay que comparar contra una corrida de referencia existente
   (`chm-da`) o hacer las dos.

**Caso B.**
1. Igual que el criterio 1 del caso A.
2. La salida no tiene NaN.
3. El SWE es físicamente posible: no negativo, sin saltos de un paso mayores que la precipitación
   de ese paso más el transporte.

Ninguno de los dos casos valida la física de CHM ni la calidad del forzante. Solo demuestran que
el formato es compatible.

## 6. Pasos (para el usuario, en el clúster)

```bash
# 1. escribir el forzante del caso A (6 MB) y compararlo con el CF que CHM 1.5.4 leyó; no corre CHM.
#    Sale con 1 si alguna comprobación falla.
python verification/chm_forcing_equivalence.py <forz_ECMWF_ElYeso.nc> out_chm \
    --reference <SnowDA7>/data/forcings/forz_ECMWF_ElYeso_cf.nc
# 2. copiar out_chm/forcing_chm.nc (+ .json) a SnowDA7/data/forcings/ en el clúster, o a otra carpeta
# 3. generar el JSON con la plantilla de SnowDA7 cambiando solo forcing.file, prj_name y fechas
# 4. sbatch con los módulos de la sección 1 (scripts/lib/chm.sh: cargar_chm, enlazar_malla)
# 5. comparar la salida UGRID con la de referencia (criterio A.3)
```

forkairos no trae un script de `sbatch`. El flujo de corrida pertenece a SnowDA7, y forkairos no
debe duplicarlo.

## 7. Resultado (29-dic-2026)

Todo se hizo en `~/forkairos_aceptacion`, un directorio independiente de SnowDA7: de SnowDA7 solo
se enlazó la malla y se leyeron el CF y la corrida de referencia. Herramientas: `armar_json_fk.py`,
`aceptacion.sh` y `compare_ugrid.py`, en esta carpeta.

- **Comparación directa del forzante** [C]. El forzante de forkairos (2020-06-16 01:00 a
  2020-08-01 00:00, 1104 marcas) se comparó con `forz_ECMWF_ElYeso_cf.nc`, leído en su lugar (md5
  `fa3ad8b…`). Todas las comprobaciones pasan, con una diferencia máxima de 2,8·10⁻¹⁴
  (`results/chm_equivalence_direct.json`).
- **Caso A** [C]. La corrida de referencia fue la prueba de versión A de SnowDA7
  (`results/prueba_version/1.5.4/A`: CHM 1.5.4, del 17 al 24 de junio de 2020, sin estado inicial,
  44 rangos). Se usó el mismo JSON, cambiando solo el forzante y los nombres.
  - Criterio A.1: CHM leyó el archivo y terminó (trabajo 19865695, 138 s, salida limpia).
  - Criterio A.2: CHM cargó `t`, `t_lapse_rate`, `rh`, `p`, `u` → `U_R`, `vw_dir`, `press` y `Qsi`.
  - Criterio A.3: la salida UGRID es **idéntica**: 0 diferencias en 17 063 424 valores de `swe` y
    en otros tantos de `snowdepthavg_vert`. El punto Laguna Negra y los 44 archivos de puntos son
    idénticos byte a byte.
  - Resultado: `results/chm_acceptance_A.json`.
- **Caso B** (ERA5 a 0,25°): no se corrió. El caso A ya demuestra la compatibilidad del formato.
  La prueba funcional con otro producto se hace en la rama v0.3, con WRF-SAAG; su estado está
  documentado en esa rama.
