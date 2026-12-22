"""Model writers. Each takes an intermediate dataset and its provenance.

- :mod:`forkairos.writers.musa`: MuSA/FSM2 on a projected grid (after scaling).
- :mod:`forkairos.writers.chm`: CHM 1.5 CF on the product's native lat-lon grid.
- Generic CF (the intermediate format itself): :func:`forkairos.io.write_intermediate`.
"""
from forkairos.writers import chm, musa

__all__ = ["chm", "musa"]
