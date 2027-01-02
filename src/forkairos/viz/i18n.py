"""Texts of the figures in Spanish (``es``) and English (``en``)."""
from __future__ import annotations

LANGS = ("es", "en")

VARIABLES = {
    "tas": ("Temperatura 2 m", "2 m air temperature"),
    "tdps": ("Punto de rocío 2 m", "2 m dew point"),
    "ta": ("Temperatura (nivel de presión)", "Air temperature (pressure level)"),
    "hurs": ("Humedad relativa", "Relative humidity"),
    "hur": ("Humedad relativa (nivel)", "Relative humidity (level)"),
    "huss": ("Humedad específica", "Specific humidity"),
    "pr": ("Precipitación", "Precipitation"),
    "prsn": ("Nieve (equivalente en agua)", "Snowfall (water equivalent)"),
    "rsds": ("Radiación de onda corta incidente", "Downwelling shortwave radiation"),
    "rlds": ("Radiación de onda larga incidente", "Downwelling longwave radiation"),
    "sfcWind": ("Velocidad del viento 10 m", "10 m wind speed"),
    "uas": ("Viento zonal 10 m", "10 m eastward wind"),
    "vas": ("Viento meridional 10 m", "10 m northward wind"),
    "sfcWindDir": ("Dirección del viento 10 m", "10 m wind direction"),
    "ps": ("Presión superficial", "Surface pressure"),
    "clt": ("Nubosidad", "Cloud cover"),
    "zg": ("Altura geopotencial", "Geopotential height"),
    "orog": ("Altura del modelo", "Model surface height"),
    "tas_lapse_rate": ("Gradiente térmico", "Temperature lapse rate"),
    "tmin": ("Temperatura mínima diaria", "Daily minimum temperature"),
    "tmax": ("Temperatura máxima diaria", "Daily maximum temperature"),
    "tmean": ("Temperatura media diaria", "Daily mean temperature"),
    "et0": ("Evapotranspiración de referencia", "Reference evapotranspiration"),
    "sf": ("Nieve (equivalente en agua)", "Snowfall (water equivalent)"),
    "elevation": ("Elevación", "Elevation"),
}

STATS = {
    "instant": ("", ""),
    "sum": ("acumulado", "total"),
    "mean": ("media", "mean"),
    "min": ("mínimo", "minimum"),
    "max": ("máximo", "maximum"),
    "std": ("desviación estándar", "standard deviation"),
    "circmean": ("media circular", "circular mean"),
}

TEXT = {
    "missing": ("Sin datos", "No data"),
    "outside": ("Fuera del dominio", "Outside the domain"),
    "continuous": ("Interpolación gráfica entre centros de celda; resolución nativa {res}",
                   "Graphical interpolation between cell centres; native resolution {res}"),
    "cells": ("Celdas del producto ({res})", "Product cells ({res})"),
    "source": ("Fuente", "Source"),
    "period": ("Período", "Period"),
    "instant_interval": ("intervalo {a} – {b}", "interval {a} – {b}"),
    "incomplete": ("{n} celdas sin valor por datos faltantes en el intervalo",
                   "{n} cells without value (missing data in the interval)"),
    "basin": ("Cuenca", "Basin"),
    "contours": ("Curvas de nivel cada {d} m", "Contours every {d} m"),
    "dem": ("Relieve: {p}, dibujado a {r} m", "Relief: {p}, drawn at {r} m"),
    "domain": ("Dominio", "Domain"),
    "made_with": ("forkairos {v}", "forkairos {v}"),
    "km": ("km", "km"),
    "north": ("N", "N"),
    "easting": ("Este UTM [km]", "UTM easting [km]"),
    "northing": ("Norte UTM [km]", "UTM northing [km]"),
    "x_native": ("x [km]", "x [km]"),
    "y_native": ("y [km]", "y [km]"),
    "lon": ("Longitud", "Longitude"),
    "lat": ("Latitud", "Latitude"),
    "incompatible": ("Campos no comparables cuantitativamente: {why}",
                     "Fields not quantitatively comparable: {why}"),
    "different_grids": ("grillas distintas ({a} y {b}): comparación visual",
                        "different grids ({a} and {b}): visual comparison"),
    "warning": ("Aviso:", "Warning:"),
    "frame": ("Cuadro {i} de {n}", "Frame {i} of {n}"),
}


def _pick(pair: tuple[str, str], lang: str) -> str:
    if lang not in LANGS:
        raise ValueError(f"lang must be one of {LANGS}")
    return pair[LANGS.index(lang)]


def variable(name: str, lang: str = "es") -> str:
    return _pick(VARIABLES[name], lang) if name in VARIABLES else name


def stat(name: str, lang: str = "es") -> str:
    return _pick(STATS.get(name, (name, name)), lang)


def text(key: str, lang: str = "es", **fmt) -> str:
    return _pick(TEXT[key], lang).format(**fmt)


def decimal(value: float, lang: str, digits: int = 1) -> str:
    s = f"{value:.{digits}f}"
    return s.replace(".", ",") if lang == "es" else s
