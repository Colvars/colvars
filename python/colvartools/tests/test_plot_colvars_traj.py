import os

import numpy as np
import pytest

from colvartools import Colvars_traj
from colvartools.plot_colvars_traj import main

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "..", ".."))
TRAJ = os.path.join(REPO, "tests", "input_files", "angle_harmonic-fixed",
                    "AutoDiff", "test_out.colvars.traj")

pytestmark = pytest.mark.skipif(not os.path.exists(TRAJ),
                                reason="Colvars repository test files not available")


def test_read_traj():
    traj = Colvars_traj()
    traj.read_files([TRAJ])
    assert "one" in traj.variables
    cv = traj["one"]
    assert len(cv.steps) == len(cv.values) > 0


def test_cli_export(tmp_path):
    out = tmp_path / "out.dat"
    main([TRAJ, "--variables", "one", "--output-file", str(out)])
    data = np.loadtxt(out)
    traj = Colvars_traj()
    traj.read_files([TRAJ])
    np.testing.assert_allclose(data[:, 1], traj["one"].values)


def test_cli_list_variables(capsys):
    main([TRAJ, "--list-variables"])
    assert "one" in capsys.readouterr().out
