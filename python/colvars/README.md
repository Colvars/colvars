# colvars

Standalone tools of the [Colvars](https://colvars.github.io) collective variables library,
compiled for Linux and macOS.

```
pip install colvars
```

| Command | Purpose |
| --- | --- |
| `colvars-run` | Evaluate a Colvars configuration (variables and biases) over a trajectory in XYZ format, without an MD engine |
| `poisson_integrator` | Integrate a free-energy gradient from ABF/TI into a PMF by solving a Poisson equation |
| `poisson_integrator_conv` | Same, monitoring convergence towards a given reference |
| `abf_integrate` | Legacy integrator (MCMC), still needed for PMFs of dimension higher than 3 |

Example:

```
colvars-run --config colvars.in --trajectory traj.xyz --units real --dt 2.0 --output-prefix out
colvars-run --version
```

Atom numbers in the configuration refer to the order of atoms in the XYZ file, starting from 1.
Output files are written as requested by the configuration (e.g. `colvarsTrajFrequency`).

The wheels include the [Lepton](https://github.com/openmm/openmm/tree/master/libraries/lepton)
expression parser (for `customFunction`); Linux wheels also include OpenMP support.  Scripting (Tcl) and
PyTorch-based variables are not available in these builds.

For Python tools to analyze Colvars output, see the
[colvartools](https://pypi.org/project/colvartools/) package.

Colvars is distributed under the GNU LGPL v3.  The wheels also contain Lepton (MIT) and
CLI11 (BSD-3-Clause); see the license files included in the distribution.
