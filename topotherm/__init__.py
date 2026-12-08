"""topotherm: A package to design district heating networks."""

from importlib.metadata import PackageNotFoundError
from importlib.metadata import version as _version

from . import create_matrices as create_matrices
from . import preprocessing as preprocessing
from . import hydraulic as hydraulic
from . import models as models
from . import geospatial as geospatial
from . import plotting as plotting
from . import validators as validators
from . import postprocessing as postprocessing
from . import settings as settings
from . import utils as utils

try:
    __version__ = _version("topotherm")
except PackageNotFoundError:  # pragma: no cover - running from a source tree
    __version__ = "0.0.0.dev0"

__all__ = [
    "__version__",
    "create_matrices",
    "geospatial",
    "hydraulic",
    "models",
    "plotting",
    "postprocessing",
    "preprocessing",
    "settings",
    "utils",
    "validators",
]
