"""Regression tests for FEP validation and nonbonded switching."""

import math
from pathlib import Path
import tempfile
import unittest

import openmm as mm
from openmm import unit
from openmm_fep import (
    FEPAtoms,
    FEPConfig,
    FEPOutWriter,
    PreparedFEPSystem,
    prepare_fep_system,
    prepare_lambda_abf_system,
    run_fep,
)
from openmm_fep.openmm import set_context_lambda


def make_config(**overrides):
    values = dict(
        alch_atoms=FEPAtoms(grow=[0, 1]),
        windows=[0.0, 0.5, 1.0],
        steps=[4, 6],
        alch_elec_lambda_start=0.0,
        alch_out_freq=1,
        double_wide=False,
    )
    values.update(overrides)
    return FEPConfig(**values)


def distance_in_nanometers(value):
    if hasattr(value, "value_in_unit"):
        return float(value.value_in_unit(unit.nanometer))
    return float(value)


def two_particle_switching_system():
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(mm.Vec3(3, 0, 0), mm.Vec3(0, 3, 0), mm.Vec3(0, 0, 3))
    nonbonded = mm.NonbondedForce()
    nonbonded.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
    nonbonded.setCutoffDistance(1.0)
    nonbonded.setSwitchingDistance(0.8)
    nonbonded.setUseSwitchingFunction(True)
    # Two nonexcluded charges in one alchemical partition generate the correction.
    for charge in (0.4, -0.4):
        system.addParticle(12.0)
        nonbonded.addParticle(charge, 0.3, 0.3)
    system.addForce(nonbonded)
    return system


class RecordingSimulation:
    def __init__(self):
        self.context = self
        self.steps = []

    def getParameters(self):
        return {}

    def step(self, steps):
        self.steps.append(steps)


class TestFEPConfigRegressions(unittest.TestCase):
    def test_electrostatic_lambda_start_is_half_open(self):
        for value in (0.0, 0.5, 0.999999):
            with self.subTest(valid=value):
                self.assertEqual(make_config(alch_elec_lambda_start=value).alch_elec_lambda_start, value)
        for value in (-0.001, 1.0, 1.001, math.nan, math.inf, -math.inf):
            with self.subTest(invalid=value):
                with self.assertRaisesRegex(
                    ValueError, r"alch_elec_lambda_start must be in \[0, 1\)"
                ):
                    make_config(alch_elec_lambda_start=value)

    def test_vdw_lambda_end_is_closed(self):
        for value in (0.0, 1.0):
            with self.subTest(valid=value):
                self.assertEqual(make_config(alch_vdw_lambda_end=value).alch_vdw_lambda_end, value)
        for value in (-0.001, 1.001, math.nan, math.inf, -math.inf):
            with self.subTest(invalid=value):
                with self.assertRaisesRegex(
                    ValueError, r"alch_vdw_lambda_end must be in \[0, 1\]"
                ):
                    make_config(alch_vdw_lambda_end=value)

    def test_equilibration_must_be_shorter_than_every_window(self):
        for value in (4, 5, 6, 7):
            with self.subTest(invalid=value):
                with self.assertRaisesRegex(ValueError, r"alch_equil_steps.*window [01] total steps"):
                    make_config(alch_equil_steps=value)
        config = make_config(alch_equil_steps=3)
        self.assertEqual(config.steps, (4, 6))
        self.assertEqual(tuple(window.steps for window in config.iter_windows()), (4, 6))


class TestFEPRunRegressions(unittest.TestCase):
    def test_run_revalidates_before_calling_simulation_factory(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "invalid.fepout"
            config = make_config(alch_out_file=str(output))
            # Emulate an invalid prepared config to exercise the runner's own guard.
            object.__setattr__(config, "alch_equil_steps", config.steps[0])
            prepared = PreparedFEPSystem(object(), config, 0, 1)
            factory_calls = []

            def factory(system):
                factory_calls.append(system)
                return RecordingSimulation()

            with self.assertRaisesRegex(ValueError, r"alch_equil_steps.*window 0 total steps"):
                run_fep(prepared, factory)
            self.assertEqual(factory_calls, [])
            self.assertFalse(output.exists())

    def test_empty_window_does_not_report_zero_free_energy(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "empty.fepout"
            config = make_config(
                windows=[0.0, 0.5],
                steps=[4],
                alch_equil_steps=3,
                alch_out_freq=10,
                alch_out_file=str(output),
            )
            prepared = PreparedFEPSystem(object(), config, 0, 1)
            simulation = RecordingSimulation()
            with self.assertRaisesRegex(RuntimeError, "no FEP samples collected"):
                run_fep(prepared, lambda system: simulation)
            # Equilibration is part of, not additional to, the four-step window.
            self.assertEqual(simulation.steps, [3, 1])
            self.assertEqual(sum(simulation.steps), config.steps[0])
            self.assertNotIn("#Free energy change", output.read_text(encoding="utf-8"))


    def test_window_headers_omit_negative_idws(self):
        """NAMD prints LAMBDA_IDWS only for a window with backward sampling"""
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "headers.fepout"
            with FEPOutWriter(output, 300.0) as writer:
                for window in make_config(double_wide=True).iter_windows():
                    writer.start_window(window.lambda1, window.lambda2, window.lambda_idws)
            headers = [line for line in output.read_text(encoding="utf-8").splitlines() if "NEW FEP WINDOW" in line]
        self.assertEqual(
            headers,
            [
                "#NEW FEP WINDOW: LAMBDA SET TO 0 LAMBDA2 0.5",
                "#NEW FEP WINDOW: LAMBDA SET TO 0.5 LAMBDA2 1 LAMBDA_IDWS 0",
                "#NEW FEP WINDOW: LAMBDA SET TO 1 LAMBDA2 0.5",
            ],
        )


class TestFEPSwitchingRegressions(unittest.TestCase):
    def check_coulomb_correction(self, prepare, continuous):
        config = make_config()
        prepared = prepare(two_particle_switching_system(), config)
        custom = [
            (index, force)
            for index, force in enumerate(prepared.system.getForces())
            if isinstance(force, mm.CustomNonbondedForce)
        ]
        self.assertEqual(len(custom), 2)
        corrections = [entry for entry in custom if "lambda_correction" in entry[1].getEnergyFunction()]
        self.assertEqual(len(corrections), 1)
        correction_index, correction = corrections[0]
        vdw = next(force for index, force in custom if index != correction_index)

        # Native NonbondedForce switching is LJ-only.  Only the custom vdW force
        # should inherit it; the Coulomb correction must remain unswitched.
        self.assertFalse(correction.getUseSwitchingFunction())
        self.assertNotAlmostEqual(distance_in_nanometers(correction.getSwitchingDistance()), 0.8)
        self.assertTrue(vdw.getUseSwitchingFunction())
        self.assertAlmostEqual(distance_in_nanometers(vdw.getSwitchingDistance()), 0.8)

        # Isolate the correction so native electrostatics cannot mask a switching error.
        for index in reversed(range(prepared.system.getNumForces())):
            if index != correction_index:
                prepared.system.removeForce(index)
        integrator = mm.VerletIntegrator(0.001)
        context = mm.Context(
            prepared.system, integrator, mm.Platform.getPlatformByName("Reference")
        )
        context.setPositions([mm.Vec3(0.0, 0.0, 0.0), mm.Vec3(0.95, 0.0, 0.0)])
        if continuous:
            context.setParameter(prepared.lambda_parameter_name, 0.5)
        else:
            set_context_lambda(context, config, 0.5)
        energy = context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
            unit.kilojoules_per_mole
        )
        expected = 138.935456 * 0.4 * -0.4 * (0.5 - 0.5**2) / 0.95
        self.assertAlmostEqual(energy, expected, delta=1.0e-6)

    def test_fep_coulomb_correction_ignores_lj_switching(self):
        self.check_coulomb_correction(prepare_fep_system, continuous=False)

    def test_lambda_abf_coulomb_correction_ignores_lj_switching(self):
        self.check_coulomb_correction(prepare_lambda_abf_system, continuous=True)


if __name__ == "__main__":
    unittest.main()
