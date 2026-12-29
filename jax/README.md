# Colvars interface for JAX

Runs Colvars inside molecular dynamics loops compiled by [JAX](https://docs.jax.dev), such as those
of [jax-md](https://github.com/jax-md/jax-md), without returning to Python at each step. It works
on CPUs and on NVIDIA GPUs. Colvars itself runs on one CPU thread: on a GPU, only the positions and
forces of the atoms used by Colvars are copied.

## Installation

In an environment where JAX is installed, from the root of the Colvars repository:

```
pip install scikit-build-core
pip install --no-build-isolation ./jax
```

This builds Colvars and the interface against the headers of the installed `jaxlib`; neither CUDA
headers nor `nvcc` are needed. Without `--no-build-isolation`, pip would build them with the newest
`jaxlib`, and an older one refuses to load the result (an error about the XLA FFI API version).
With uv, use `extra-build-dependencies` with `match-runtime = true` for `jaxlib`.

The build downloads the Lepton library (for `customFunction`) from a fixed OpenMM commit. To use a
local copy instead, e.g. without network access, give the path of its sources:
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
loops. `cv.colvar_value("phi")` gives the value of a variable at the last step, and
`cv.script("colvar", "phi", "value")` runs any scripting command, here `cv colvar phi value`.
`colvars_jax.colvars_version` is the version of the Colvars library.

- **Units** are those of `metal`: Å, eV, amu and K, with the time step in fs.
- **Positions** are Cartesian. Give `reference_positions` with whole molecules if those of the MD
  engine are wrapped atom by atom.
- **Charges** are needed by `dipoleMagnitude` and `dipoleAngle`, which raise an error without them:
  give `charges` (in e) to `Colvars`. They are constant: charges that depend on the positions, as
  predicted by some models, are not supported.
- **Constant pressure**: `cv.forces_and_strain()` also returns the derivatives of the energy of
  Colvars with respect to the strain along x, y and z (minus the virial), to be added to that of the
  model. Positions must be Cartesian, in the box of the same force evaluation. As in GROMACS, the
  virial is the sum of force times unwrapped position. This is inexact if two groups of atoms are
  closest through a periodic boundary, or if each pair of atoms uses its own periodic image
  (`coordNum`).
- **Wrap the force, not the energy.** Colvars must run exactly once per step, and MD codes also call
  the energy function for other purposes. A repeated step returns the same forces again; a
  skipped step is an error.
- **Steps that may be rejected**, e.g. because a neighbor list overflowed: pass `active=False` for
  these (`colvars_active=False` with a wrapped force). Colvars ignores them, and the MD loop has to
  go on from the last valid step: see below.
- **Errors** on a GPU cannot interrupt the loop: the forces become NaN, and `cv.check()` raises the
  error.
- **Restarts**: save `cv.state()` with the state of the dynamics, and give it to `cv.load_state()`.
  The first call must then repeat the step that was saved, whose data biases do not record again.
  `cv.load_state()` also reads a `.colvars.state` file, e.g. to continue the biases of a run made
  with another engine.
- On a GPU, a thread polls for the requests of Colvars, and keeps one CPU core busy during the MD
  loop. Set `COLVARS_JAX_HOST_FUNC=1` to use CUDA host functions instead: the core is then free,
  but each step takes 0.1 to 0.2 ms more.

### Neighbor lists

The usual way to handle an overflow in jax-md is to repeat a whole block of steps with a larger list.
Colvars would then see steps twice. Instead, let the steps after the overflow have no effect, and
`cv.run_cycle()` resumes from there:

```python
def body(i, carry):
    state, nbrs, done = carry
    active = ~jnp.asarray(nbrs.did_buffer_overflow, bool)
    new = apply_fn(state, neighbor=nbrs, colvars_step=i, colvars_active=active)
    new = (new, nbrs.update(new.position), done + 1)
    return jax.tree.map(lambda a, b: jnp.where(active, a, b), new, carry)

@jax.jit
def loop(carry, first, last):       # returns the number of valid steps
    state, nbrs, done = jax.lax.fori_loop(first, last, body, (*carry, 0))
    return (state, nbrs), done

def recover(carry, step):           # called at the last valid step
    state, _ = carry
    return state, neighbor_fn.allocate(state.position)

nbrs = neighbor_fn.allocate(positions)
state = init_fn(key, positions, mass=masses, neighbor=nbrs, colvars_step=0)
carry = state, nbrs
for first in range(1, 100001, 1000):
    carry = cv.run_cycle(loop, carry, first, first + 1000, recover)
```

`jnp.where` is used rather than `jax.lax.cond`, for which a GPU would wait for the CPU at each step.

Not supported yet: several GPUs, AMD GPUs, multiple replicas.

### API stability

The names documented here (`Colvars` and its arguments, `forces`, `forces_and_strain`,
`wrap_force`, `run_cycle`, `colvar_value`, `script`, `state`, `load_state`, `check`, `write_output`,
`energy`, `step`, `atom_ids`, `ColvarsError`, `colvars_version`) are meant to stay, although they
may still change before version 1.0. Names starting with an underscore and the C functions of the
library are internal.

## Development

```
cmake -S jax -B jax/build -DPython_EXECUTABLE=$(which python) && cmake --build jax/build
COLVARS_JAX_LIBRARY=$PWD/jax/build/libcolvars_jax.so python -m pytest jax/tests
```

The tests run on the CPU, and on the GPU if there is one. They include some of the library's
reference tests. With `--full`, they also compute the free energy of a double well with ABF and
well-tempered metadynamics (about 1.5 min). `benchmarks/call_overhead.py` measures the time taken
by the call itself.
