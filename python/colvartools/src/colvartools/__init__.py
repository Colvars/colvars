"""colvartools: Python utilities for the Colvars library.

Modules with optional dependencies are not imported here; import them directly:
  colvartools.gen_multimap (needs the [multimap] extra)
  colvartools.extract_weights_biases (needs the [nn] extra)
"""

__version__ = "2026.12.1"

from colvartools.colvars_grid import colvars_grid
from colvartools.plot_colvars_traj import Colvar_traj, Colvars_traj
from colvartools.parse_colvars_log import parse_Colvars_log

__all__ = ["colvars_grid", "Colvar_traj", "Colvars_traj", "parse_Colvars_log"]
