#!/usr/bin/env python3
# DEPRECATED: this file is kept for backward compatibility and will be removed.
# The code now lives in the colvartools Python package:
#     pip install colvartools
# Source: python/colvartools/src/colvartools/gen_multimap.py

import sys
import warnings

warnings.warn("colvartools/gen_multimap.py is deprecated: install the colvartools package "
              "(pip install colvartools) and use colvartools.gen_multimap instead.",
              FutureWarning)

try:
    from colvartools.gen_multimap import *
    from colvartools.gen_multimap import main
except ImportError as e:
    sys.exit(f"{e}\nThis script requires the colvartools package: pip install colvartools")

if __name__ == '__main__':
    main()
