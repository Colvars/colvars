"""Regression tests for FEP validation and interactions within a partition."""

import itertools
import math
import os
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


PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference").split()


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


def two_particle_system(method, epsilon=0.0):
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(mm.Vec3(4, 0, 0), mm.Vec3(0, 4, 0), mm.Vec3(0, 0, 4))
    nonbonded = mm.NonbondedForce()
    nonbonded.setNonbondedMethod(getattr(mm.NonbondedForce, method))
    nonbonded.setPMEParameters(4.0, 40, 40, 40)
    nonbonded.setCutoffDistance(1.0)
    nonbonded.setSwitchingDistance(0.8)
    nonbonded.setUseSwitchingFunction(True)
    nonbonded.setUseDispersionCorrection(False)
    # Two nonexcluded charges in one alchemical partition generate the correction.
    for charge in (0.4, -0.4):
        system.addParticle(12.0)
        nonbonded.addParticle(charge, 0.3, epsilon)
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

    def test_values_must_be_finite(self):
        for value in (math.nan, math.inf, -math.inf):
            for name, values in (("windows", [0.0, value, 1.0]), ("temperature", value),
                                 ("alch_vdw_shift_coeff", value)):
                with self.subTest(name=name, value=value):
                    with self.assertRaisesRegex(ValueError, name):
                        make_config(**{name: values})
        with self.assertRaisesRegex(ValueError, "not a number"):
            make_config().lambda_state(math.nan)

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
        for name, value, message in (("alch_equil_steps", 4, r"alch_equil_steps.*window 0 total steps"),
                                     ("windows", (0.0, math.nan, 1.0), "windows must be in")):
            with self.subTest(name=name):
                self.check_revalidation(name, value, message)

    def check_revalidation(self, name, value, message):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "invalid.fepout"
            config = make_config(alch_out_file=str(output))
            # Emulate an invalid prepared config to exercise the runner's own guard.
            object.__setattr__(config, name, value)
            prepared = PreparedFEPSystem(object(), config, 0, 1)
            factory_calls = []

            def factory(system):
                factory_calls.append(system)
                return RecordingSimulation()

            with self.assertRaisesRegex(ValueError, message):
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


class TestSamePartitionInteractions(unittest.TestCase):
    """Complete energy of two particles that belong to the same partition"""

    PREPARE = ((prepare_fep_system, False), (prepare_lambda_abf_system, True))

    def check_all(self, check):
        """Call check(method, make_energy), where make_energy(epsilon) returns a function energy(coupling, distance)"""
        for platform, method, (prepare, continuous), partition in itertools.product(
            PLATFORMS, ("NoCutoff", "CutoffNonPeriodic", "CutoffPeriodic", "PME"), self.PREPARE, ("grow", "vanish")
        ):
            if continuous and method == "CutoffNonPeriodic":
                continue  # Not supported
            config = make_config(alch_atoms=FEPAtoms(**{partition: [0, 1]}))

            def make_energy(epsilon=0.0):
                prepared = prepare(two_particle_system(method, epsilon), config)
                return self.energy_function(prepared, platform, continuous, partition)
            with self.subTest(platform=platform, method=method, continuous=continuous, partition=partition):
                check(method, make_energy)

    @staticmethod
    def energy_function(prepared, platform, continuous, partition):
        properties = {"Precision": "double"} if platform == "CUDA" else {}
        context = mm.Context(prepared.system, mm.VerletIntegrator(0.001),
                             mm.Platform.getPlatformByName(platform), properties)

        def energy(coupling, distance):
            lam = coupling if partition == "grow" else 1.0-coupling
            if continuous:
                context.setParameter(prepared.lambda_parameter_name, lam)
            else:
                set_context_lambda(context, prepared.config, lam)
            context.setPositions([mm.Vec3(0.3, 0.3, 0.3), mm.Vec3(0.3+distance, 0.3, 0.3)])
            state = context.getState(energy=True)
            return state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
        return energy

    def test_electrostatics_are_linear(self):
        def check(method, make_energy):
            energy = make_energy()
            for distance in (0.5, 0.95, 1.5):
                full = energy(1.0, distance)
                # In PME, interactions with periodic images are quadratic
                pair = 138.93545764438198*0.4*-0.4/distance if method == "PME" else full
                for coupling in (0.0, 0.25, 0.5, 0.75):
                    expected = coupling*pair + coupling**2*(full-pair)
                    self.assertAlmostEqual(energy(coupling, distance), expected, delta=1e-5)
        self.check_all(check)

    def test_energy_is_continuous(self):
        """At the switching and cutoff distances, and at half of the box size"""
        def check(method, make_energy):
            energy = make_energy(epsilon=0.3)
            for coupling in (0.5, 1.0):
                for distance in (0.8, 1.0, 2.0):
                    jump = energy(coupling, distance+1e-6) - energy(coupling, distance-1e-6)
                    self.assertAlmostEqual(jump, 0.0, delta=2e-4)
        self.check_all(check)

    def test_lennard_jones_is_switched(self):
        for prepare, _continuous in self.PREPARE:
            with self.subTest(prepare=prepare.__name__):
                prepared = prepare(two_particle_system("CutoffPeriodic", 0.3), make_config())
                [vdw] = [force for force in prepared.system.getForces() if isinstance(force, mm.CustomNonbondedForce)
                         and force.getForceGroup() == prepared.force_group_vdw]
                self.assertTrue(vdw.getUseSwitchingFunction())
                self.assertAlmostEqual(vdw.getSwitchingDistance().value_in_unit(unit.nanometer), 0.8)


if __name__ == "__main__":
    unittest.main()
