"""Free energy of a known 1D double well, V(x) = K (x^2 - x0^2)^2, with ABF and well-tempered
metadynamics through colvars-jax in a jax-md NVT loop (the system of SO3LR's PySAGES test).

ABF receives the total force, which is exactly -dV/dx here: its free energy checks the total-force
path (sign, units, gradients), and its flat histogram checks the bias forces. The free energy of
metadynamics comes from the biased dynamics alone. With bias forces at half strength, ABF would
sample the barrier top about 25 times less than the wells, and metadynamics would give a profile
twice as steep (barrier ~13 kT).

Bounds, from the seeds tried:
  ABF (2M steps, ~25 s, 6 seeds): barrier error -0.011..-0.005 kT, max error 0.011-0.034 kT,
                                samples top/wells 0.64-1.05 (half bias: 0.038)
  well-tempered meta (5M, ~55 s, 5 seeds): barrier error -0.51..+0.06 kT, max error 0.27-0.43 kT,
                                |left - right well| 0.05-0.36 kT
The spread of the ABF histogram comes from the slow barrier crossings of one thermostatted particle.

Slow: run with --full.
"""
import jax
import jax.numpy as jnp
import numpy as np
import pytest

from colvars_jax import Colvars

jax_md = pytest.importorskip("jax_md")

KB = 8.617333262145e-5            # eV/K
T = 300.0
KT = KB * T
K_DW, X0 = 0.0106, 2.0            # eV/A^4, A: barrier K x0^4 = 6.56 kT
K_YZ, MASS, DT = 5.0, 12.0, 0.05  # eV/A^2, amu, jax-md time unit
TIME_UNIT_FS = 10.1805054836529   # jax-md metal time unit, sqrt(amu A^2 / eV), in fs
LO, HI, NBINS = -3.0, 3.0, 64
BARRIER = K_DW * X0**4

COLVAR = f"""
colvarsTrajFrequency 0
colvar {{
  name x
  width {(HI - LO) / NBINS}
  lowerBoundary {LO}
  upperBoundary {HI}
  distanceZ {{
    main {{ atomNumbers 1 }}
    ref {{ dummyAtom (0.0, 0.0, 0.0) }}
    axis (1.0, 0.0, 0.0)
    oneSiteTotalForce on
  }}
}}
"""


def energy(R, **kwargs):
    x, y, z = R[0]
    return K_DW * (x * x - X0 * X0) ** 2 + 0.5 * K_YZ * (y * y + z * z)


def run(tmp_path, bias, steps, seed=0):
    """Runs NVT (Nose-Hoover chain) on the CPU, and returns the output prefix."""
    prefix = tmp_path / "dw"
    with jax.default_device(jax.devices("cpu")[0]):
        cv = Colvars(COLVAR + bias, masses=[MASS], temperature=T, timestep=DT * TIME_UNIT_FS,
                     output_prefix=prefix, log_file=tmp_path / "dw.log", seed=seed)
        _, shift = jax_md.space.free()
        force = cv.wrap_force(jax_md.quantity.canonicalize_force(energy))
        init, apply = jax_md.simulate.nvt_nose_hoover(force, shift, DT, KT, chain_length=3,
                                                      chain_steps=3, tau=DT * 100)
        state = init(jax.random.PRNGKey(seed), jnp.zeros((1, 3)), mass=MASS, colvars_step=0)
        loop = jax.jit(lambda s, a, b: jax.lax.fori_loop(a, b, lambda i, s: apply(s, colvars_step=i), s))
        block = 500_000
        for first in range(1, steps + 1, block):
            state = loop(state, first, min(first + block, steps + 1))
            jax.block_until_ready(state.position)
            cv.check()
        cv.write_output()
        cv.close()
    return prefix


def profile_errors(prefix):
    """Barrier and errors of the free energy written by Colvars, in kT."""
    x, fe = np.loadtxt(f"{prefix}.pmf", unpack=True)[:2]
    true = K_DW * (x * x - X0 * X0) ** 2
    inside = np.abs(x) < 2.6               # well sampled by both methods
    error = (fe - true)[inside]
    error -= error.mean()                  # the zero of a free energy is arbitrary
    top, left, right = (np.argmin(np.abs(x - c)) for c in (0.0, -X0, X0))
    barrier = fe[top] - 0.5 * (fe[left] + fe[right])
    return (barrier - BARRIER) / KT, np.abs(error).max() / KT, (fe[left] - fe[right]) / KT


@pytest.mark.slow
def test_abf(tmp_path):
    # The total force is exact here (no other degrees of freedom), so the mean force needs no
    # averaging before the bias is applied: a low fullSamples flattens the histogram sooner
    prefix = run(tmp_path, "abf {\n  colvars x\n  fullSamples 10\n}\n", 2_000_000)
    barrier_error, max_error, asymmetry = profile_errors(prefix)
    assert abs(barrier_error) < 0.2, f"barrier off by {barrier_error:.3f} kT"
    assert max_error < 0.2, f"free energy off by up to {max_error:.3f} kT"

    x, count = np.loadtxt(f"{prefix}.count", unpack=True)[:2]
    ratio = count[np.abs(x) < 0.5].mean() / count[np.abs(np.abs(x) - X0) < 0.5].mean()
    assert ratio > 0.4, (f"ABF samples the top {ratio:.3f} times as often as the wells (flat: 1, "
                         f"bias forces at half strength: {np.exp(-0.5 * BARRIER / KT):.3f})")


@pytest.mark.slow
def test_well_tempered_metadynamics(tmp_path):
    bias = ("metadynamics {\n  colvars x\n  hillWeight 0.002\n  hillWidth 2.0\n  newHillFrequency 500\n"
            "  wellTempered on\n  biasTemperature 1500\n}\n")
    barrier_error, max_error, asymmetry = profile_errors(run(tmp_path, bias, 5_000_000))
    assert abs(barrier_error) < 1.0, f"barrier off by {barrier_error:.3f} kT"
    assert max_error < 1.0, f"free energy off by up to {max_error:.3f} kT"
    assert abs(asymmetry) < 0.75, f"wells differ by {asymmetry:.3f} kT"
