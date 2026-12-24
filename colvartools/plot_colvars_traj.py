#!/usr/bin/env python3
# DEPRECATED: this file is kept for backward compatibility and will be removed.
# The code now lives in the colvartools Python package:
#     pip install colvartools
# Source: python/colvartools/src/colvartools/plot_colvars_traj.py

import sys
import warnings

warnings.warn("colvartools/plot_colvars_traj.py is deprecated: install the colvartools package "
              "(pip install colvartools) and use colvartools.plot_colvars_traj instead.",
              FutureWarning)

try:
    from colvartools.plot_colvars_traj import *
    from colvartools.plot_colvars_traj import main
except ImportError as e:
    sys.exit(f"{e}\nThis script requires the colvartools package: pip install colvartools")

if __name__ == '__main__':
    main()
