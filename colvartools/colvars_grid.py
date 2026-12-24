#!/usr/bin/env python3
# DEPRECATED: this file is kept for backward compatibility and will be removed.
# The code now lives in the colvartools Python package:
#     pip install colvartools
# Source: python/colvartools/src/colvartools/colvars_grid.py

import sys
import warnings

warnings.warn("colvartools/colvars_grid.py is deprecated: install the colvartools package "
              "(pip install colvartools) and use colvartools.colvars_grid instead.",
              FutureWarning)

try:
    from colvartools.colvars_grid import *
except ImportError as e:
    sys.exit(f"{e}\nThis script requires the colvartools package: pip install colvartools")
