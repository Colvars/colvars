# colvartools

Python utilities to prepare and analyze simulations that use the
[Colvars](https://colvars.github.io) collective variables library.

```
pip install colvartools              # core modules (numpy only)
pip install colvartools[plot]        # + matplotlib, for plotting trajectories
pip install colvartools[multimap]    # + scipy and MDAnalysis, for gen-multimap
pip install colvartools[nn]          # + tensorflow, for extract-weights-biases
```

## Modules

| Module | Purpose |
| --- | --- |
| `colvartools.colvars_grid` | Read, manipulate and write Colvars grid files (PMFs, gradients, histograms...) |
| `colvartools.plot_colvars_traj` | Read Colvars trajectory files (`.colvars.traj`); select, export or plot variables |
| `colvartools.parse_colvars_log` | Extract the configuration of colvars and biases from a Colvars log |
| `colvartools.gen_multimap` | Generate volumetric maps and a Multi-Map collective variable ([tutorial](https://colvars.github.io/multi-map/multi-map.html)) |
| `colvartools.extract_weights_biases` | Export a dense TensorFlow model to the text files read by the `neuralNetwork` component |

## Command-line tools

- `plot-colvars-traj`: select variables from trajectory files, then write or plot them (`--help`)
- `gen-multimap`: Multi-Map setup (`--help`)
- `extract-weights-biases MODEL.json WEIGHTS.h5`

## Example

```python
from colvartools import colvars_grid, Colvars_traj

pmf = colvars_grid("run.pmf")
traj = Colvars_traj()
traj.read_files(["run.colvars.traj"])
print(traj.variables)
```

This package is developed as part of the Colvars repository
(`python/colvartools/`). It is distributed under the GNU LGPL v3.
