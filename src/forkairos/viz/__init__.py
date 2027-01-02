"""Spatial exploration and scientific figures of forkairos files (optional: ``pip install "forkairos[viz]"``).

Read only: nothing here writes a NetCDF, changes a file or builds a forcing. The layers:

- :mod:`~forkairos.viz.source`: open a forkairos file lazily (intermediate format, CHM or MuSA
  forcing, CR2MET reference) and know, per variable, its nature (state, flux, amount,
  direction), its display units and its time convention;
- :mod:`~forkairos.viz.stats`: one instant or a statistic over an interval, read by blocks;
- :mod:`~forkairos.viz.scene`: what a panel shows, independent of the drawing library: the
  field, the exact corners of the product's cells in the map CRS, the colour norm, the texts;
- :mod:`~forkairos.viz.terrain`: hypsometry, hillshade and contours from a DEM;
- :mod:`~forkairos.viz.spec`: a figure as JSON (reproducible);
- :mod:`~forkairos.viz.render_mpl` (PNG, SVG, PDF, GIF) and :mod:`~forkairos.viz.render_plotly`
  (the app) draw the same scene.

A "continuous" view is a graphical interpolation between the cell centres, drawn only on
screen: it does not change the data, does not make a forcing and does not add resolution.
"""
from __future__ import annotations

from forkairos.viz.source import Source, open_source
from forkairos.viz.spec import FigureSpec, PanelSpec

__all__ = ["Source", "open_source", "FigureSpec", "PanelSpec"]
