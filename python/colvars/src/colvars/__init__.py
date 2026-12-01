"""Colvars: collective variables library for molecular simulation and analysis.

This package provides the standalone Colvars command-line tools:

  colvars-run              evaluate a Colvars configuration over an XYZ trajectory
  poisson_integrator       integrate ABF/TI free-energy gradients (Poisson equation)
  poisson_integrator_conv  same, monitoring convergence towards a reference
  abf_integrate            legacy MCMC integrator, for PMFs of dimension > 3

Reference manual: https://colvars.github.io
"""

from importlib.metadata import PackageNotFoundError, version as _version

try:
    __version__ = _version("colvars")
except PackageNotFoundError:  # running from a source tree
    __version__ = "unknown"

__all__ = ["__version__"]
