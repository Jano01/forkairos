"""forkairos: meteorological forcings from any product, in one format, scaled only when needed."""
__version__ = "0.2.0.dev0"

from forkairos.domain import Domain
from forkairos.provenance import Provenance, ScalingDecision
from forkairos.schema import finalize, validate

__all__ = ["Domain", "Provenance", "ScalingDecision", "finalize", "validate", "__version__"]
