#!/usr/bin/env python3
# DEPRECATED: this file is kept for backward compatibility and will be removed.
# The code now lives in the colvartools Python package:
#     pip install colvartools
# Source: python/colvartools/src/colvartools/extract_weights_biases.py

import sys
import warnings

warnings.warn("colvartools/extract_weights_biases.py is deprecated: install the colvartools package "
              "(pip install colvartools) and use colvartools.extract_weights_biases instead.",
              FutureWarning)

try:
    from colvartools.extract_weights_biases import *
    from colvartools.extract_weights_biases import main
except ImportError as e:
    sys.exit(f"{e}\nThis script requires the colvartools package: pip install colvartools")

if __name__ == '__main__':
    main()
