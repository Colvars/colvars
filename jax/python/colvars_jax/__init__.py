"""Colvars in molecular dynamics loops compiled by JAX, such as those of jax-md.

    cv = Colvars(config, masses=masses, temperature=300.0, timestep=0.5)
    force_fn = cv.wrap_force(model_force_fn)
    init, apply = jax_md.simulate.nvt_nose_hoover(force_fn, shift, dt, kT)
    state = init(key, R, mass=masses, colvars_step=0)
    state = jax.lax.fori_loop(1, 1001, lambda i, s: apply(s, colvars_step=i), state)
    cv.write_output()

Units are Angstrom, eV, amu and K (the "metal" units of jax_md), and fs for the time step.
"""

import ctypes
import os
import threading
import weakref
from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np

__all__ = ["Colvars", "ColvarsError", "__version__", "colvars_version"]

try:
    from importlib.metadata import PackageNotFoundError, version as _version
    __version__ = _version("colvars-jax")
except PackageNotFoundError:   # source tree, not installed
    __version__ = "unknown"

_TARGET = "colvars_jax_step"
_HEADER = 11
_lib = None
_lib_lock = threading.Lock()


def __getattr__(name):
    if name == "colvars_version":   # version of the Colvars library, e.g. "2026-12-23"
        return _load().colvars_jax_colvars_version().decode()
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


class ColvarsError(RuntimeError):
    """An error reported by the Colvars library."""


def _load():
    """Load the library and register its handlers with JAX, once."""
    global _lib
    with _lib_lock:
        if _lib is not None:
            return _lib
        path = os.environ.get("COLVARS_JAX_LIBRARY") or Path(__file__).parent / "libcolvars_jax.so"
        lib = ctypes.CDLL(str(path))
        i64, dbl, txt, ptr = ctypes.c_int64, ctypes.c_double, ctypes.c_char_p, ctypes.c_void_p
        for name, restype, argtypes in (
            ("colvars_version", txt, []),
            ("create", i64, [i64, ptr, ptr, dbl, dbl, ctypes.c_uint64, txt, txt]),
            ("delete", None, [i64]),
            ("error", txt, [i64]),
            ("clear_error", None, [i64]),
            ("config", ctypes.c_int, [i64, txt]),
            ("atoms", i64, [i64, ptr]),
            ("script", ctypes.c_int, [i64, ctypes.c_int, ctypes.POINTER(txt)]),
            ("script_result", txt, [i64]),
            ("energy", dbl, [i64]),
            ("current_step", i64, [i64]),
            ("get_state", i64, [i64, ctypes.POINTER(ptr)]),
            ("set_state", ctypes.c_int, [i64, i64, txt]),
            ("load_state_file", ctypes.c_int, [i64, txt]),
            ("unwrapped_positions", i64, [i64, ctypes.c_int, ptr]),
            ("write_output", ctypes.c_int, [i64]),
        ):
            function = getattr(lib, "colvars_jax_" + name)
            function.restype, function.argtypes = restype, argtypes
        for platform, suffix in (("cpu", "cpu"), ("CUDA", "cuda")):
            handler = getattr(lib, f"colvars_jax_step_{suffix}")
            jax.ffi.register_ffi_target(_TARGET, jax.ffi.pycapsule(handler), platform=platform)
        _lib = lib
        return lib


class Colvars:
    """A Colvars configuration applied to one simulation.

    Args:
        config: Colvars configuration, as text.
        masses: masses of all atoms (amu).
        temperature: target temperature (K), 0 if undefined.
        timestep: MD time step (fs).
        charges: charges of all atoms (e), constant; an error is raised if a variable needs
                them (dipoleMagnitude, dipoleAngle) and they are not given.
        output_prefix: prefix of the output files; none are written if empty.
        log_file: file for the messages of Colvars, instead of the standard output.
        reference_positions: positions of all atoms, not split across periodic boundaries, from
            which the first positions are unwrapped. Needed if those are wrapped already.
        seed: seed for the random numbers used by extended Langevin dynamics.

    One object follows one trajectory: it counts steps and accumulates biases. The list of atoms
    used by Colvars is fixed at the first evaluation.

    Positions may be wrapped into the periodic cell in any way, except at the first step, where
    they must not split a group of atoms (see reference_positions).
    """

    def __init__(self, config, *, masses, temperature=0.0, timestep=1.0, charges=None,
                 output_prefix="", log_file="", reference_positions=None, seed=0):
        self._handle = 0
        self._lib = _load()
        masses = np.ascontiguousarray(np.asarray(masses, np.float64).reshape(-1))
        if charges is not None:
            charges = np.ascontiguousarray(np.asarray(charges, np.float64).reshape(-1))
            if charges.shape != masses.shape:
                raise ValueError(f"{charges.size} charges given for {masses.size} atoms")
        self.num_atoms = masses.size
        self._handle = self._lib.colvars_jax_create(
            masses.size, masses.ctypes.data, None if charges is None else charges.ctypes.data,
            float(temperature), float(timestep), seed, os.fspath(output_prefix).encode(),
            os.fspath(log_file).encode())
        if not self._handle:
            raise ColvarsError(self._lib.colvars_jax_error(0).decode())
        # Also called at exit, while the CUDA driver is still usable
        self._finalizer = weakref.finalize(self, self._lib.colvars_jax_delete, self._handle)
        self._ids = None
        try:
            self._check(self._lib.colvars_jax_config(self._handle, config.encode()))
        except ColvarsError:
            self.close()
            raise
        if reference_positions is not None:
            reference = np.asarray(reference_positions, np.float64)
            if reference.shape != (self.num_atoms, 3):
                raise ValueError(f"reference_positions has shape {reference.shape}")
            self._set_unwrapped(reference[self.atom_ids])

    def _set_unwrapped(self, positions):
        positions = np.ascontiguousarray(positions)
        self._lib.colvars_jax_unwrapped_positions(self._handle, 0, positions.ctypes.data)

    def _check(self, code):
        message = self._lib.colvars_jax_error(self._handle).decode()
        if code or message:
            raise ColvarsError(message.strip() or f"Colvars error (code {code})")

    def check(self):
        """Raise ColvarsError if an error occurred in a completed step. On a GPU, steps are run
        asynchronously: an error makes the forces NaN, and the explanation is given here."""
        self._check(0)

    def close(self):
        """Free the object. Compiled functions that use it cannot be called any more."""
        if self._handle:
            self._finalizer()
            self._handle = 0

    @property
    def atom_ids(self):
        """Zero-based indices of the atoms used by Colvars."""
        if self._ids is None:
            ids = np.zeros(self._lib.colvars_jax_atoms(self._handle, None), np.int32)
            self._lib.colvars_jax_atoms(self._handle, ids.ctypes.data)
            self._ids = ids
        return self._ids

    def forces(self, position, force, box=None, step=None, active=None):
        """Forces applied by Colvars to all atoms, and its energy, at the current step.

        Traceable by JAX, but not differentiable. Colvars advances by one step at each call.

        Args:
            position: Cartesian positions, shape (N, 3).
            force: forces from the model at these positions, i.e. not including Colvars.
            box: None or zeros if not periodic, side lengths (a scalar or 3), or a (3, 3) matrix
                with the cell vectors as columns, as in jax_md.
            step: step number, which must increase by one at each call. Giving it is recommended:
                a repeated call at the same step and positions has no effect, and a missing step
                is an error.
            active: if given and False, this call is ignored and the forces are zero. This allows
                the last iterations of a loop to be skipped without a branch, which would make
                the GPU wait for the CPU.
        """
        return self.forces_and_strain(position, force, box, step, active)[:2]

    def forces_and_strain(self, position, force, box=None, step=None, active=None):
        """Same as forces(), with a third result for constant pressure: the derivatives of the
        energy with respect to the strain along x, y and z, i.e. minus the sum of force * position
        over the atoms. Their sum is the contribution to dUdV in the isotropic barostats of jax_md.

        The sum uses positions that are continuous across periodic boundaries. It is inexact if a
        variable uses a minimum-image distance that differs from the one between these positions:
        two groups that are closest through a boundary, or coordNum across boundaries.
        """
        ids = self.atom_ids
        if position.shape != (self.num_atoms, 3):
            raise ValueError(f"positions of shape {position.shape} given for {self.num_atoms} atoms")
        dtype = position.dtype
        box = jnp.zeros(3, dtype) if box is None else jnp.asarray(box, dtype)
        if box.ndim < 2:
            box = jnp.diag(jnp.broadcast_to(box, (3,)))
        # With an explicit type: a Python integer would take that of other operands, e.g. uint8
        step = jnp.asarray(-1 if step is None else step, jax.dtypes.canonicalize_dtype(np.int64))
        # Two numbers that are exact also in single precision
        high = step >> 20
        if active is not None:
            high = jnp.where(jnp.asarray(active, bool), high, -2)
        header = jnp.stack([high, step & 0xFFFFF]).astype(dtype)
        packed = jnp.concatenate([header, box.reshape(-1), position[ids].reshape(-1),
                                  force[ids].astype(dtype).reshape(-1)])
        result = jax.ffi.ffi_call(_TARGET, jax.ShapeDtypeStruct((3 * ids.size + 4,), dtype),
                                  has_side_effect=True)(packed, handle=np.int64(self._handle))
        applied = jnp.zeros_like(position).at[ids].add(result[:-4].reshape(-1, 3))
        return applied, result[-4], result[-3:]

    def wrap_force(self, force_fn, box=None):
        """Force function that adds the forces from Colvars to those of force_fn(R, **kwargs).

        It takes three keyword arguments, passed on by the integrators of jax_md: colvars_step
        and colvars_active (not given to force_fn; they are step and active in forces()), and
        box, which overrides the one given here.

        Wrap the function that gives forces to the integrator, and no other: Colvars advances by
        one step whenever it is evaluated."""
        def wrapped(R, *, colvars_step=None, colvars_active=None, **kwargs):
            force = force_fn(R, **kwargs)
            current_box = kwargs.get("box")
            applied, _ = self.forces(R, force, box if current_box is None else current_box,
                                     colvars_step, colvars_active)
            return force + applied.astype(force.dtype)
        return wrapped

    def run_cycle(self, loop, carry, first, last, recover, max_retries=10):
        """Run steps first to last (excluded), and resume after overflows of neighbor lists.

        Colvars sees each step once, so a block of steps cannot be repeated with larger lists.
        Instead, the steps after an overflow have no effect, and the block is resumed there.

        Args:
            loop: loop(carry, first, last) runs these steps and returns the new carry and the
                number of valid steps. From the first invalid one, steps must leave the carry
                unchanged and be given to Colvars with active=False.
            carry: anything that loop needs, such as the MD state and the neighbor list.
            recover: recover(carry, step) returns the carry with larger lists; step is the last
                valid one, at which the carry is.
            max_retries: number of successive recoveries without a valid step before giving up.

        Returns the carry after the last step.
        """
        retries = 0
        while first < last:
            carry, done = loop(carry, first, last)
            done = int(done)
            self.check()
            first += done
            if first < last:
                retries = 1 if done else retries + 1
                if retries > max_retries:
                    raise RuntimeError(f"The neighbor lists overflowed again after {max_retries} "
                                       f"reallocations at step {first}. Check the structure and "
                                       "the bias.")
                carry = recover(carry, first - 1)
        return carry

    # The methods below read or change the object from Python: first wait for the simulation to
    # complete, e.g. with jax.block_until_ready(state)

    def script(self, *args):
        """Run a command of the Colvars scripting interface, e.g. script("colvar", "d", "value"),
        and return its result as a string."""
        argv = [b"cv"] + [str(a).encode() for a in args]
        code = self._lib.colvars_jax_script(self._handle, len(argv),
                                            (ctypes.c_char_p * len(argv))(*argv))
        result = self._lib.colvars_jax_script_result(self._handle).decode()
        if code:
            self._lib.colvars_jax_clear_error(self._handle)
            raise ColvarsError(result.strip())
        return result

    def colvar_value(self, name):
        """Value of a collective variable at the last step: a float, or a NumPy array for a
        vector."""
        values = self.script("colvar", name, "value").strip("() \n").replace(",", " ").split()
        return float(values[0]) if len(values) == 1 else np.array([float(v) for v in values])

    @property
    def energy(self):
        """Energy of the biases at the last step (eV)."""
        return self._lib.colvars_jax_energy(self._handle)

    @property
    def step(self):
        """Step number of Colvars."""
        return self._lib.colvars_jax_current_step(self._handle)

    def state(self):
        """State needed to continue the simulation, as a dictionary of NumPy arrays."""
        data = ctypes.c_void_p()
        size = self._lib.colvars_jax_get_state(self._handle, ctypes.byref(data))
        self._check(size < 0)
        n = self._lib.colvars_jax_unwrapped_positions(self._handle, 1, None)
        positions = np.zeros((n, 3))
        self._lib.colvars_jax_unwrapped_positions(self._handle, 1, positions.ctypes.data)
        return {"colvars_state": np.frombuffer(ctypes.string_at(data, size), np.uint8),
                "colvars_positions": positions}

    def load_state(self, state):
        """Restore the result of state(), or a Colvars state file (.colvars.state) written by
        any engine. Call this before the first evaluation, which must repeat the last step before
        saving (number cv.step).

        A state file has no unwrapped positions: give reference_positions to the constructor if
        the positions of the first step are wrapped."""
        if isinstance(state, (str, os.PathLike)):
            self._check(self._lib.colvars_jax_load_state_file(self._handle, os.fspath(state).encode()))
            return
        data = np.asarray(state["colvars_state"], np.uint8).tobytes()
        positions = np.asarray(state["colvars_positions"], np.float64)
        if positions.shape not in ((0, 3), (self.atom_ids.size, 3)):
            raise ValueError("this state was saved with different atoms")
        self._check(self._lib.colvars_jax_set_state(self._handle, len(data), data))
        if positions.size:
            self._set_unwrapped(positions)

    def write_output(self):
        """Write the final state and output files, at the end of a simulation."""
        self._check(self._lib.colvars_jax_write_output(self._handle))
