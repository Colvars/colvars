"""Tests of the executables installed by the colvars wheel.

The regression tests reuse the library's functional tests (tests/input_files),
so they need a Colvars source checkout and are skipped otherwise.
"""

import os
import shutil
import subprocess

import pytest

import colvars

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
INPUTS = os.path.join(REPO, "tests", "input_files")

needs_inputs = pytest.mark.skipif(not os.path.isdir(INPUTS),
                                  reason="Colvars repository test files not available")


def run(*args, **kwargs):
    return subprocess.run(list(args), capture_output=True, text=True, **kwargs)


@pytest.mark.parametrize("exe", ["colvars-run", "poisson_integrator",
                                 "poisson_integrator_conv", "abf_integrate"])
def test_executables_installed(exe):
    assert shutil.which(exe), f"{exe} not found on PATH"


def test_version():
    out = run("colvars-run", "--version")
    assert out.returncode == 0
    assert "Colvars version" in out.stdout
    assert "Lepton" in out.stdout
    # Package version is derived from the same date string
    y, m, d = (int(x) for x in out.stdout.split()[2].split("-"))
    assert colvars.__version__.startswith(f"{y}.{m}.{d}")


def test_bad_option():
    assert run("colvars-run", "--no-such-option").returncode != 0


def read_numbers(path, comment="#"):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith(comment):
                continue
            words = line.split()
            try:
                rows.append([float(w) for w in words])
            except ValueError:
                continue
    return rows


@needs_inputs
@pytest.mark.parametrize("test_name", ["distance_harmonic-fixed",
                                       "customfunction_harmonic-fixed"])
def test_reference_trajectory(tmp_path, test_name):
    prefix = tmp_path / "test_out"
    out = run("colvars-run",
              "--config", os.path.join(test_name, "test.in"),
              "--trajectory", "trajectory.xyz",
              "--output-prefix", str(prefix),
              "--write-forces",
              cwd=INPUTS)
    assert out.returncode == 0, out.stdout + out.stderr

    ref_dir = os.path.join(INPUTS, test_name, "AutoDiff")
    for suffix in (".colvars.traj", ".forces.xyz"):
        ref = read_numbers(os.path.join(ref_dir, "test_out" + suffix))
        new = read_numbers(str(prefix) + suffix)
        assert [len(r) for r in new] == [len(r) for r in ref]
        flat = lambda rows: [x for r in rows for x in r]
        assert flat(new) == pytest.approx(flat(ref), rel=1e-6, abs=1e-12)


@needs_inputs
def test_config_error(tmp_path):
    bad = tmp_path / "bad.in"
    bad.write_text("colvar { name x distance { group1 { atomNumbers 1 } } }\n")
    out = run("colvars-run", "--config", str(bad), cwd=tmp_path)
    assert out.returncode != 0
