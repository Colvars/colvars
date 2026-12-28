"""Tests of the JAX interface on toy systems, and against the reference results of the library."""

from pathlib import Path

import jax
import jax.numpy as jnp
import numpy as np
import pytest

from colvars_jax import Colvars, ColvarsError

INPUTS = Path(__file__).resolve().parents[2] / "tests" / "input_files"

DISTANCE = """
colvarsTrajFrequency {freq}
colvar {{
  name d
  width 0.1
  outputMeasuredForce {total}
  lowerBoundary 0.0
  upperBoundary 20.0
  distance {{
    group1 {{ atomNumbers 1 2 }}
    group2 {{ atomNumbers 4 }}
  }}
}}
"""
HARMONIC = "harmonic { colvars d; centers 2.5; forceConstant 0.02 }\n".replace("; ", "\n")


def distance(freq=0, total="off"):
    return DISTANCE.format(freq=freq, total=total)


MASSES = np.array([12.0, 1.0, 16.0, 14.0, 1.0])
X0 = np.array([[0.1, 0.0, 0.2], [1.0, 0.3, 0.0], [2.1, 1.0, 0.4], [2.2, 2.3, 0.1], [3.0, 2.5, 1.0]])


def zero_force(R, **kwargs):
    return jnp.zeros_like(R)


def chain_energy(R, **kwargs):
    bonds = jnp.linalg.norm(R[1:] - R[:-1], axis=1)
    return jnp.sum(5.0 * (bonds - 1.2) ** 2)


def chain_force(R, **kwargs):
    return -jax.grad(chain_energy)(R)


@pytest.mark.parametrize("dtype", [jnp.float32, jnp.float64])
def test_forces_match_energy(device, dtype):
    cv = Colvars(distance() + HARMONIC, masses=MASSES)
    evaluate = jax.jit(lambda x: cv.forces(x, jnp.zeros_like(x)))
    x = jnp.asarray(X0, dtype)
    f, e = evaluate(x)
    assert f.dtype == e.dtype == dtype
    com = (MASSES[:2, None] * X0[:2]).sum(0) / MASSES[:2].sum()
    d = np.linalg.norm(X0[3] - com)
    assert float(e) == pytest.approx(0.5 * 0.02 / 0.1**2 * (d - 2.5) ** 2, rel=1e-5)
    assert np.all(np.asarray(f)[[2, 4]] == 0.0)
    if dtype == jnp.float64:
        h = 1e-5
        for i in range(5):
            for k in range(3):
                dx = np.zeros_like(X0)
                dx[i, k] = h
                fd = -(evaluate(x + dx)[1] - evaluate(x - dx)[1]) / (2 * h)
                assert float(f[i, k]) == pytest.approx(float(fd), abs=1e-8)


def strain_derivative(cv, x, box, axis, h=1e-5):
    """Finite difference of the energy when the box and the positions are scaled along one axis."""
    e = []
    for sign in (1, -1):
        scale = np.ones(3)
        scale[axis] += sign * h
        e.append(float(cv.forces(jnp.asarray(x * scale), jnp.zeros_like(x), box=jnp.asarray(box * scale))[1]))
    return (e[0] - e[1]) / (2 * h)


@pytest.mark.parametrize("dtype", [jnp.float32, jnp.float64])
def test_strain_matches_energy(device, dtype):
    box = np.array([12.0, 13.0, 14.0])
    cv = Colvars(distance() + HARMONIC, masses=MASSES)
    evaluate = jax.jit(lambda x: cv.forces_and_strain(x, jnp.zeros_like(x), box=box))
    strain = np.asarray(evaluate(jnp.asarray(X0, dtype))[2])
    assert strain.dtype == dtype
    expected = [strain_derivative(cv, X0, box, axis) for axis in range(3)]
    assert np.abs(expected).max() > 0.1
    np.testing.assert_allclose(strain, expected, rtol=1e-4, atol=1e-5)


def test_strain_across_boundary():
    """Known limit, as in GROMACS: if two groups are closest through a periodic boundary, the sum
    of force times position differs from the derivative by force times box length."""
    box, x = np.full(3, 12.0), X0.copy()
    x[3, 0] += 12.0     # another image of group2: same distance, same energy
    cv, shifted = (Colvars(distance() + HARMONIC, masses=MASSES) for _ in range(2))
    _, e0, s0 = cv.forces_and_strain(jnp.asarray(X0), jnp.zeros_like(X0), box=box)
    f, e1, s1 = shifted.forces_and_strain(jnp.asarray(x), jnp.zeros_like(x), box=box)
    assert float(e1) == pytest.approx(float(e0), rel=1e-10)
    assert strain_derivative(shifted, x, box, 0) == pytest.approx(float(s0[0]), abs=1e-6)
    assert float(s1[0] - s0[0]) == pytest.approx(-12.0 * float(f[3, 0]), rel=1e-8)
    assert abs(float(s1[0] - s0[0])) > 0.1


def test_nve_conserves_energy(device):
    from jax_md import simulate, space

    cv = Colvars(distance() + HARMONIC, masses=MASSES)
    _, shift = space.free()
    init, apply = simulate.nve(cv.wrap_force(chain_force), shift, dt=0.02)
    state = init(jax.random.PRNGKey(0), jnp.asarray(X0), kT=0.02, mass=jnp.asarray(MASSES),
                 colvars_step=0)

    def total(state):
        jax.block_until_ready(state)
        return float(simulate.kinetic_energy(state) + chain_energy(state.position)) + cv.energy

    @jax.jit
    def run(state, start):
        return jax.lax.fori_loop(start, start + 200, lambda i, s: apply(s, colvars_step=i), state)

    energies, bias = [total(state)], [cv.energy]
    for k in range(10):
        state = run(state, 1 + 200 * k)
        energies.append(total(state))
        bias.append(cv.energy)
    cv.check()
    assert cv.step == 2000
    assert np.ptp(bias) > 1e-2  # energy is exchanged with the bias...
    assert np.ptp(energies) < 2e-3  # ...and conserved overall


def test_nvt_resumes_after_overflow(device, tmp_path):
    """The example of the README, with neighbor lists that are large enough or not."""
    from jax_md import energy, quantity, simulate, space

    box, n = 8.0, 64
    grid = np.stack(np.meshgrid(*3 * [np.arange(4) * 2.0 + 0.5], indexing="ij"), -1).reshape(-1, 3)
    masses = np.full(n, 12.0)
    displacement, shift = space.periodic(box)
    neighbor_fn, energy_fn = energy.soft_sphere_neighbor_list(
        displacement, box, sigma=2.2, epsilon=0.5, dr_threshold=0.2, capacity_multiplier=1.0)

    def simulation(name, extra_capacity, blocks=2, steps=150):
        cv = Colvars(distance(freq=1) + HARMONIC, masses=masses, temperature=300.0,
                     output_prefix=tmp_path / name)
        init, apply = simulate.nvt_nose_hoover(
            cv.wrap_force(quantity.canonicalize_force(energy_fn), box=box), shift, dt=0.05, kT=0.026)

        def body(i, carry):
            state, nbrs, done = carry
            active = ~jnp.asarray(nbrs.did_buffer_overflow, bool)
            new = apply(state, neighbor=nbrs, colvars_step=i, colvars_active=active)
            new = (new, nbrs.update(new.position), done + 1)
            return jax.tree.map(lambda a, b: jnp.where(active, a, b), new, carry)

        @jax.jit
        def loop(carry, first, last):
            state, nbrs, done = jax.lax.fori_loop(first, last, body, (*carry, 0))
            return (state, nbrs), done

        recovered = []

        def recover(carry, step):
            recovered.append(step)
            state, _ = carry
            return state, neighbor_fn.allocate(state.position, extra_capacity=40)

        nbrs = neighbor_fn.allocate(jnp.asarray(grid), extra_capacity=extra_capacity)
        state = init(jax.random.PRNGKey(1), jnp.asarray(grid), mass=jnp.asarray(masses),
                     neighbor=nbrs, colvars_step=0)
        carry = state, nbrs
        for k in range(blocks):
            carry = cv.run_cycle(loop, carry, 1 + k * steps, 1 + (k + 1) * steps, recover)
        cv.write_output()
        assert cv.step == blocks * steps
        return np.asarray(carry[0].position), np.loadtxt(tmp_path / f"{name}.colvars.traj"), recovered

    x, traj, recovered = simulation("large", 40)
    assert not recovered
    x2, traj2, recovered = simulation("small", 0)
    assert len(recovered) == 1 and recovered[0] % 150  # inside a block
    assert traj2[:, 0].tolist() == list(range(301))
    np.testing.assert_allclose(traj2, traj, atol=1e-8)
    np.testing.assert_allclose(x2, x, atol=1e-8)


def test_run_cycle_gives_up():
    cv = Colvars(distance(), masses=MASSES)
    with pytest.raises(RuntimeError, match="after 3 reallocations at step 5"):
        cv.run_cycle(lambda carry, first, last: (carry, 4 if first == 1 else 0), None, 1, 11,
                     lambda carry, step: carry, max_retries=3)


def read_xyz(path):
    frames, lines = [], path.read_text().splitlines()
    while lines:
        n = int(lines[0])
        frames.append([[float(v) for v in line.split()[1:4]] for line in lines[2:2 + n]])
        lines = lines[2 + n:]
        while lines and not lines[0].strip():
            lines = lines[1:]
    return np.array(frames)


@pytest.mark.parametrize("name", [
    "distance_harmonic-fixed", "dihedral_harmonic-fixed", "distancez_harmonic-fixed",
    "rmsd_harmonic-fixed", "gyration_harmonic-fixed", "coordnum_harmonic-fixed",
    "distance-grid_metadynamics"])
def test_reference_results(device, name, tmp_path, monkeypatch):
    """Same values and forces as run_colvars_test."""
    test = INPUTS / name
    monkeypatch.chdir(INPUTS)
    frames = read_xyz(INPUTS.parent / "input_files" / "trajectory.xyz") \
        if (INPUTS / "trajectory.xyz").exists() else read_xyz(INPUTS / "da.xyz")
    config = (test / "test.in").read_text()
    cv = Colvars(config, masses=np.ones(frames.shape[1]), output_prefix=tmp_path / "out",
                 log_file=tmp_path / "log")
    evaluate = jax.jit(lambda x, step: cv.forces(x, jnp.zeros_like(x), step=step)[0])
    forces = [np.asarray(evaluate(jnp.asarray(x), i)) for i, x in enumerate(frames)]
    cv.check()
    cv.write_output()
    ref = np.loadtxt(test / "AutoDiff" / "test_out.colvars.traj")
    out = np.loadtxt(tmp_path / "out.colvars.traj")
    np.testing.assert_allclose(out, ref, rtol=1e-9, atol=1e-12)
    ref_forces = read_xyz(test / "AutoDiff" / "test_out.forces.xyz")
    np.testing.assert_allclose(forces, ref_forces, rtol=1e-6, atol=1e-8)


def test_wrapped_positions(device):
    """A group crossing a boundary stays whole."""
    box, cv = 12.0, Colvars(distance(), masses=MASSES)
    evaluate = jax.jit(lambda x, i: cv.forces(x, jnp.zeros_like(x), box=box, step=i))
    for i in range(60):
        jax.block_until_ready(evaluate(jnp.asarray((X0 + 1.0 - 0.3 * i) % box), i))
        if i == 0:
            d0 = float(cv.script("colvar", "d", "value"))
        assert float(cv.script("colvar", "d", "value")) == pytest.approx(d0, rel=1e-12)
    cv.check()


def test_total_force(device):
    """Forces of the same step, without the contribution from Colvars."""
    cv = Colvars(distance(total="on") + HARMONIC, masses=MASSES)
    f = np.zeros_like(X0)
    u = X0[3] - (MASSES[:2, None] * X0[:2]).sum(0) / MASSES[:2].sum()
    u /= np.linalg.norm(u)
    f[3], f[0] = 0.7 * u, -0.7 * u
    jax.block_until_ready(jax.jit(cv.forces)(jnp.asarray(X0), jnp.asarray(f)))
    assert float(cv.script("colvar", "d", "getmeasuredforce")) == pytest.approx(0.7, rel=1e-10)


def test_step_numbers(device):
    cv = Colvars(distance(), masses=MASSES)
    evaluate = jax.jit(lambda x, i: cv.forces(x, jnp.zeros_like(x), step=i)[0])
    x, start = jnp.asarray(X0, jnp.float32), 2**30  # not exact in single precision
    for step in (start, start + 1, start + 1, start + 2):
        jax.block_until_ready(evaluate(x, step))
    cv.check()
    assert cv.step == start + 2
    with pytest.raises((ColvarsError, jax.errors.JaxRuntimeError), match="once"):
        f = jax.block_until_ready(evaluate(x, start + 4))
        assert np.isnan(f[0, 0])
        cv.check()


def test_restart(device, tmp_path):
    """Continuing from a saved state gives the same results as a single run."""
    config = distance() + """
metadynamics {
  colvars d
  hillWeight 0.01
  hillWidth 2.0
  newHillFrequency 5
}
"""
    path = np.cumsum(np.random.default_rng(1).normal(scale=0.1, size=(60, 5, 3)), axis=0) + X0
    box = 9.0

    def run(cv, steps):
        evaluate = jax.jit(lambda x, i: cv.forces(x, jnp.zeros_like(x), box=box, step=i))
        return [np.asarray(evaluate(jnp.asarray(path[i] % box if i else path[i]), i)[0]) for i in steps]

    full = run(Colvars(config, masses=MASSES), range(60))
    first = Colvars(config, masses=MASSES)
    run(first, range(31))
    np.savez(tmp_path / "state.npz", **first.state())
    second = Colvars(config, masses=MASSES)
    second.load_state(np.load(tmp_path / "state.npz"))
    assert second.step == 30
    np.testing.assert_allclose(run(second, range(30, 60))[1:], full[31:], rtol=1e-10, atol=1e-14)


@pytest.mark.parametrize("form", ["text", "binary"])
def test_restart_from_state_file(tmp_path, form):
    """A state file, as written by any engine, continues the biases like state()."""
    config = distance() + "metadynamics {\n  colvars d\n  hillWeight 0.01\n  hillWidth 2.0\n  newHillFrequency 5\n}\n"
    path = np.cumsum(np.random.default_rng(4).normal(scale=0.1, size=(40, 5, 3)), axis=0) + X0

    def run(cv, steps):
        evaluate = jax.jit(lambda x, i: cv.forces(x, jnp.zeros_like(x), step=i))
        return [np.asarray(evaluate(jnp.asarray(path[i]), i)[0]) for i in steps]

    full = run(Colvars(config, masses=MASSES), range(40))
    first = Colvars(config, masses=MASSES)
    run(first, range(21))
    if form == "text":
        (tmp_path / "saved.colvars.state").write_text(first.script("savetostring"))
    else:
        (tmp_path / "saved.colvars.state").write_bytes(first.state()["colvars_state"].tobytes())
    second = Colvars(config, masses=MASSES)
    second.load_state(tmp_path / "saved.colvars.state")
    assert second.step == 20
    np.testing.assert_allclose(run(second, range(20, 40))[1:], full[21:], rtol=1e-10, atol=1e-14)


@pytest.mark.parametrize("step_zero", ["off", "on"])
def test_abf_restart_counts(device, tmp_path, step_zero):
    """ABF counts each step once across a restart, including the repeated one (stepZeroData)."""
    config = distance() + f"abf {{\n  colvars d\n  fullSamples 1\n  stepZeroData {step_zero}\n}}\n"
    path = np.cumsum(np.random.default_rng(2).normal(scale=0.02, size=(40, 5, 3)), axis=0) + X0
    total = np.random.default_rng(3).normal(size=(40, 5, 3))

    def run(name, steps, state=None):
        cv = Colvars(config, masses=MASSES, output_prefix=tmp_path / name, log_file=tmp_path / f"{name}.log")
        if state is not None:
            cv.load_state(state)
        evaluate = jax.jit(lambda x, f, i: cv.forces(x, f, step=i))
        for i in steps:
            jax.block_until_ready(evaluate(jnp.asarray(path[i]), jnp.asarray(total[i]), i))
        cv.check()
        cv.write_output()
        return cv, np.loadtxt(tmp_path / f"{name}.count")[:, 1]

    _, full = run("full", range(40))
    first, _ = run("first", range(21))
    _, rest = run("rest", range(20, 40), first.state())
    assert full.sum() == (40 if step_zero == "on" else 39)
    np.testing.assert_array_equal(rest, full)


def test_wrapped_start(device):
    """Atoms that are wrapped at the first step, with reference positions."""
    box, x = 12.0, X0 - 0.5  # atoms 1 and 2 are on two sides of the boundary
    values = []
    for start, reference in ((x, None), (x % box, x)):
        cv = Colvars(distance(), masses=MASSES, reference_positions=reference)
        jax.block_until_ready(cv.forces(jnp.asarray(start), jnp.zeros_like(x), box=box))
        values.append(float(cv.script("colvar", "d", "value")))
    assert values[1] == pytest.approx(values[0], rel=1e-12)


def test_inactive_calls(device):
    cv = Colvars(distance() + HARMONIC, masses=MASSES)
    evaluate = jax.jit(lambda x, i, active: cv.forces(x, jnp.zeros_like(x), step=i, active=active)[0])
    x = jnp.asarray(X0)
    f = [np.asarray(evaluate(x + 0.1 * i, i, i in (0, 1, 2))) for i in (0, 1, 5, 2)]
    cv.check()
    assert cv.step == 2
    assert np.all(f[2] == 0.0) and np.any(f[3] != 0.0)


def test_errors():
    with pytest.raises(ColvarsError, match="no valid components"):
        Colvars("colvar { nonsense }", masses=MASSES)
    with pytest.raises(ColvarsError, match="5 atoms"):
        Colvars("colvar {\n distance {\n group1 { atomNumbers 9 }\n group2 { atomNumbers 1 }\n }\n}",
                masses=MASSES)
    cv = Colvars(distance(), masses=MASSES)
    with pytest.raises(ColvarsError):
        cv.script("colvar", "missing", "value")
    cv.check()


CHARGES = np.array([0.5, -0.3, -0.4, 0.3, -0.1])
DIPOLE = "dipoleMagnitude {\n atoms { atomNumbers 1 2 3 }\n }"
DIPOLES = {
    "magnitude": DIPOLE,
    "angle": """dipoleAngle {
    group1 { atomNumbers 1 2 3 }
    group2 { atomNumbers 4 }
    group3 { atomNumbers 5 }
  }""",
    "nested": f"linearCombination {{\n {DIPOLE}\n }}",
}


def dipole_config(form):
    return f"colvar {{\n name m\n {DIPOLES[form]}\n}}\n"


@pytest.mark.parametrize("form", DIPOLES)
def test_missing_charges(form):
    """Without charges, a variable that needs them is an error and not zero."""
    with pytest.raises(ColvarsError, match='"m" uses the charges'):
        Colvars(dipole_config(form), masses=MASSES)


def test_missing_charges_in_added_variable(device):
    """The same for a variable added by a script, before the first step or later."""
    x = jnp.asarray(X0)
    for steps in (0, 1):
        cv = Colvars(distance() + "colvar {\n name all\n gyration {\n atoms { atomNumbers 1 2 3 }\n }\n}\n",
                     masses=MASSES)
        for step in range(steps):
            jax.block_until_ready(cv.forces(x, jnp.zeros_like(x), step=step))
            cv.check()
        cv.script("config", dipole_config("magnitude"))
        # On a CPU the call itself may raise the error
        with pytest.raises(Exception, match="uses the charges"):
            jax.block_until_ready(cv.forces(x, jnp.zeros_like(x), step=steps))
            cv.check()


@pytest.mark.parametrize("form", DIPOLES)
def test_dipole(device, form):
    cv = Colvars(dipole_config(form), masses=MASSES, charges=CHARGES)
    x = jnp.asarray(X0)
    jax.block_until_ready(cv.forces(x, jnp.zeros_like(x), step=0))
    cv.check()
    com = (MASSES[:3, None] * X0[:3]).sum(0) / MASSES[:3].sum()
    dipole = (CHARGES[:3, None] * (X0[:3] - com)).sum(0)
    expected = np.linalg.norm(dipole)
    if form == "angle":
        axis = X0[4] - X0[3]
        expected = np.degrees(np.arccos(dipole @ axis / expected / np.linalg.norm(axis)))
    assert cv.colvar_value("m") == pytest.approx(expected, rel=1e-8)


def test_colvar_value():
    """A float for a scalar variable, an array for a vector."""
    config = distance() + """
colvar {
  name v
  distanceVec {
    group1 { atomNumbers 1 2 }
    group2 { atomNumbers 4 }
  }
}
"""
    cv = Colvars(config, masses=MASSES)
    cv.forces(jnp.asarray(X0), jnp.zeros_like(jnp.asarray(X0)))
    com = (MASSES[:2, None] * X0[:2]).sum(0) / MASSES[:2].sum()
    d = cv.colvar_value("d")
    assert isinstance(d, float) and d == pytest.approx(np.linalg.norm(X0[3] - com), rel=1e-10)
    np.testing.assert_allclose(cv.colvar_value("v"), X0[3] - com, rtol=1e-10)


def test_colvars_version():
    import re
    import colvars_jax
    header = (Path(__file__).resolve().parents[2] / "src" / "colvars_version.h").read_text()
    assert colvars_jax.colvars_version == re.search(r'COLVARS_VERSION "([^"]+)"', header).group(1)


def test_custom_function():
    # Lepton is part of every build (downloaded if needed)
    config = """
colvar {
  name d2
  customFunction d^2
  distance {
    name d
    group1 { atomNumbers 1 2 }
    group2 { atomNumbers 4 }
  }
}
"""
    cv = Colvars(config, masses=MASSES)
    cv.forces(jnp.asarray(X0), jnp.zeros_like(jnp.asarray(X0)))
    com = (MASSES[:2, None] * X0[:2]).sum(0) / MASSES[:2].sum()
    assert float(cv.script("colvar", "d2", "value")) == pytest.approx(np.sum((X0[3] - com) ** 2), rel=1e-6)


def test_independent_objects(device):
    """Closing an object leaves the others usable, and its own calls fail cleanly."""
    first, second = (Colvars(distance() + HARMONIC, masses=MASSES) for _ in range(2))
    evaluate = [jax.jit(lambda x, cv=cv: cv.forces(x, jnp.zeros_like(x))) for cv in (first, second)]
    x = jnp.asarray(X0)
    expected = np.asarray(evaluate[0](x)[0])
    evaluate[1](x)
    first.close()
    np.testing.assert_array_equal(evaluate[1](x)[0], expected)
    with pytest.raises(jax.errors.JaxRuntimeError, match="closed"):
        jax.block_until_ready(evaluate[0](x))
