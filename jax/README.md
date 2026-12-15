# Colvars interface for JAX

Runs Colvars inside molecular dynamics loops compiled by [JAX](https://docs.jax.dev), such as those
of [jax-md](https://github.com/jax-md/jax-md), without returning to Python at each step. It works
on CPUs and on NVIDIA GPUs. Colvars itself runs on one CPU thread: on a GPU, only the positions and
forces of the atoms used by Colvars are copied.

## Installation

```
pip install ./jax        # from the root of the Colvars repository
```

This builds Colvars and the interface against the headers of `jaxlib`; neither CUDA headers nor
`nvcc` are needed. To include Lepton (for `customFunction`), give the path of its source code:
`--config-settings=cmake.define.LEPTON_DIR=<openmm>/libraries/lepton`.

## Use

Colvars takes the forces of the model at each step and returns its own, to be added to them:

```python
from colvars_jax import Colvars

cv = Colvars(open("colvars.in").read(), masses=masses, temperature=300.0, timestep=0.5,
             output_prefix="run", reference_positions=positions)

force_fn = cv.wrap_force(jax_md.quantity.canonicalize_force(energy_fn), box=box)
init_fn, apply_fn = jax_md.simulate.nvt_nose_hoover(force_fn, shift_fn, dt, kT)

state = init_fn(key, positions, mass=masses, colvars_step=0)
state = jax.lax.fori_loop(1, 1001, lambda i, s: apply_fn(s, colvars_step=i), state)

cv.check()           # raises the errors of the steps that ran on the GPU
cv.write_output()
```

`cv.forces(position, force, box, step, active)` is the function under `wrap_force()`, for other MD
loops. `cv.script("colvar", "phi", "value")` runs the scripting command `cv colvar phi value`.

- **Units** are those of `metal`: Å, eV, amu and K, with the time step in fs.
- **Positions** are Cartesian. Give `reference_positions` with whole molecules if those of the MD
  engine are wrapped atom by atom.
- **Wrap the force, not the energy.** Colvars must run exactly once per step, and MD codes also call
  the energy function for other purposes. A repeated step returns the same forces again; a
  skipped step is an error.
- **Steps that may be rejected**, e.g. because a neighbor list overflowed: pass `active=False` for
  these. Colvars ignores them, and the MD loop has to go back to the last valid step.
- **Errors** on a GPU cannot interrupt the loop: the forces become NaN, and `cv.check()` raises the
  error.
- **Restarts**: save `cv.state()` with the state of the dynamics, and give it to `cv.load_state()`.
  The first call must then repeat the step that was saved. ABF counts that sample a second time.
- On a GPU, a thread polls for the requests of Colvars, and keeps one CPU core busy during the MD
  loop. Set `COLVARS_JAX_HOST_FUNC=1` to use CUDA host functions instead: the core is then free,
  but each step takes 0.1 to 0.2 ms more.

Not supported yet: constant pressure, several GPUs, AMD GPUs, multiple replicas.

## Development

```
cmake -S jax -B jax/build -DPython_EXECUTABLE=$(which python) && cmake --build jax/build
COLVARS_JAX_LIBRARY=$PWD/jax/build/libcolvars_jax.so python -m pytest jax/tests
```

The tests run on the CPU, and on the GPU if there is one. They include some of the library's
reference tests. `benchmarks/call_overhead.py` measures the time taken by the call itself.
