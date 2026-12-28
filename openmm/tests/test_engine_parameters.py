#!/usr/bin/env python3
"""Parameters of OpenMM followed or driven by Colvars, including temperature scaling (tABF)."""

import os
from pathlib import Path
import tempfile
import unittest

import openmm as mm
from openmm_colvars import ColvarsForce, TemperatureScalingIntegrator

PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference CPU").split()
TOLERANCE = 1e-5  # relative; CPU uses single precision
K, R0, SHIFT = 800.0, 0.1, 0.05
BOLTZMANN = 0.00831446261815324


def parameter(name, component, *options, extended=True, lower=0, upper=1):
    dynamics = ("extendedLagrangian on\nextendedMass 100\nextendedLangevinDamping 0\n"
                "reflectingLowerBoundary on\nreflectingUpperBoundary on\n") if extended else ""
    return (f"colvar {{\nname {name}\nwidth 0.01\nlowerBoundary {lower}\nupperBoundary {upper}\noutputTotalForce on\n"
            f"{dynamics}{chr(10).join(options)}\n{component}\n}}\n")


ALPHA = parameter("alpha", "temperatureScaling { }", lower=1, upper=1.02)
LAMBDA = parameter("l", "alchLambda { }")
DISTANCE = ("colvar {\nname d\nwidth 0.1\noutputTotalForce on\n"
            "distance {\ngroup1 { atomNumbers 1 }\ngroup2 { atomNumbers 2 }\n}\n}\n")
HEADER = "colvarsTrajFrequency 1\n"


def bond_force(name="alchLambda", value=0.5, derivative=True):
    """0.5*K*(r-R0-SHIFT*p)^2"""
    force = mm.CustomBondForce(f"0.5*{K}*(r-{R0}-{SHIFT}*{name})^2")
    force.addGlobalParameter(name, value)
    if derivative:
        force.addEnergyParameterDerivative(name)
    force.addBond(0, 1)
    return force


def read_trajectory(prefix):
    lines = Path(f"{prefix}.colvars.traj").read_text().splitlines()
    columns = lines[0].split()[1:]
    return [dict(zip(columns, map(float, line.split()))) for line in lines if not line.startswith("#")]


class TestEngineParameters(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.prefix = str(Path(directory.name) / "out")

    def context(self, config, integrator, platform="Reference", forces=None, group=0, restart=None, later=()):
        system = mm.System()
        for _ in range(2):
            system.addParticle(12.0)
        for force in [bond_force()] if forces is None else forces:
            system.addForce(force)
        self.colvars = ColvarsForce.fromConfigString(HEADER + config, self.prefix)
        self.colvars.setTargetTemperature(300)
        # Without fixed seeds, a driven parameter can end close to its initial value by chance
        self.colvars.setRandomSeed(1)
        if hasattr(integrator, "setRandomNumberSeed"):
            integrator.setRandomNumberSeed(1)
        self.colvars.setForceGroup(group)
        if restart:
            self.colvars.setRestartInputPrefix(restart)
        system.addForce(self.colvars)
        for force in later:
            system.addForce(force)
        properties = {"Precision": "double"} if platform == "CUDA" else {}
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName(platform), properties)
        context.setPositions([mm.Vec3(0, 0, 0), mm.Vec3(0.2, 0, 0)])
        return context

    def assertClose(self, value, expected, tolerance=TOLERANCE):
        self.assertAlmostEqual(value, expected, delta=tolerance * (1 + abs(expected)))

    @staticmethod
    def energy_and_derivative(row, p):
        x = row["d"] - R0 - SHIFT * p
        return 0.5 * K * x**2, -SHIFT * K * x

    def test_follow_any_parameter(self):
        # No derivative is needed, also for a parameter of NonbondedForce
        config = parameter("s", "externalParameter {\nparameter scale\n}", extended=False).replace(
            "outputTotalForce on\n", "")
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                nonbonded = mm.NonbondedForce()
                nonbonded.addGlobalParameter("scale", 0.25)
                for _ in range(2):
                    nonbonded.addParticle(0, 0.1, 0)
                integrator = mm.VerletIntegrator(0.001)
                context = self.context(config, integrator, platform, [nonbonded])
                integrator.step(2)
                context.setParameter("scale", 0.75)
                integrator.step(2)
                del context
                self.assertEqual([row["s"] for row in read_trajectory(self.prefix)], [0.25, 0.25, 0.75, 0.75])

    def check_driven(self, name, component, integrator, platform, group=0, ends_step=False):
        forces = [bond_force(name)]
        context = self.context(parameter("l", component) + DISTANCE, integrator, platform, forces, group)
        integrator.step(50)
        # Value for step 50, or 51 if the integrator has evaluated step 50 at the end of the run
        current = context.getParameter(name)
        integrator.step(1)
        self.colvars.finishRun(context)
        del context
        rows = read_trajectory(self.prefix)
        # Such an integrator does not know the derivative (from another force group) at step 0
        self.assertEqual([row["step"] for row in rows], list(range(1 if ends_step else 0, 52)))
        self.assertClose(rows[-1 if ends_step else -2]["l"], current)
        self.assertGreater(abs(current - 0.5), 1e-3)
        for row in rows:
            self.assertClose(row["ft_l"], -self.energy_and_derivative(row, row["l"])[1], 1e-4)

    def test_drive_any_parameter(self):
        for platform in PLATFORMS:
            for name in ("alchLambda", "myParameter"):
                components = [f"externalParameter {{\nparameter {name}\n}}"]
                if name == "alchLambda":
                    components.append("alchLambda { }")
                for component in components:
                    with self.subTest(platform=platform, component=component):
                        self.check_driven(name, component, mm.LangevinMiddleIntegrator(300, 1, 0.001), platform)

    @unittest.skipUnless("CUDA" in PLATFORMS, "CUDA only")
    def test_drive_with_multiple_time_steps_on_cuda(self):
        self.check_driven("alchLambda", "alchLambda { }", mm.MTSIntegrator(0.001, [(0, 2), (1, 1)]), "CUDA", 1,
                          ends_step=True)

    def test_custom_integrators_that_overwrite_parameters(self):
        computes = mm.CustomIntegrator(0.001)
        computes.addUpdateContextState()
        computes.addComputeGlobal("alchLambda", "0.5")
        computes.addComputePerDof("v", "v+dt*f/m")
        computes.addComputePerDof("x", "x+dt*v")
        for platform in PLATFORMS:
            compound = mm.CompoundIntegrator()
            compound.addIntegrator(mm.VerletIntegrator(0.001))
            compound.addIntegrator(TemperatureScalingIntegrator(0.001, 300, 1))
            integrators = [computes.__copy__(), compound]
            if platform != "CUDA":
                integrators.append(mm.MTSIntegrator(0.001, [(0, 1)]))
            for integrator in integrators:
                with self.subTest(platform=platform, integrator=type(integrator).__name__), \
                        self.assertRaisesRegex(mm.OpenMMException, "overwrites the values|requires"):
                    self.context(LAMBDA, integrator, platform)

    def test_configuration_errors(self):
        nonbonded = mm.NonbondedForce()
        nonbonded.addGlobalParameter("alchLambda", 0.5)
        for _ in range(2):
            nonbonded.addParticle(0, 0.1, 0)
        external = mm.CustomExternalForce("alchLambda*x^2")
        external.addGlobalParameter("alchLambda", 0.5)
        mixed = mm.CustomCVForce("E*alchLambda")
        mixed.addCollectiveVariable("E", bond_force(derivative=False))
        mixed.addGlobalParameter("alchLambda", 0.5)
        mixed.addEnergyParameterDerivative("alchLambda")
        unknown = parameter("l", "externalParameter {\nparameter foo\n}")
        fixed = parameter("l", "alchLambda { }", extended=False)
        cases = [
            ("unknown", unknown, [bond_force()], (), "supported parameters: alchLambda"),
            ("unknown, hint", unknown, [bond_force()], (), "before ColvarsForce"),
            ("no lambda", LAMBDA, [], (), "\"alchLambda\" is not available"),
            ("no derivative", LAMBDA, [bond_force(derivative=False)], (), "without providing the derivative"),
            ("total force only", fixed, [bond_force(derivative=False)], (), "without providing the derivative"),
            ("NonbondedForce", LAMBDA, [bond_force(), nonbonded], (), "NonbondedForce depends on it"),
            ("CustomExternalForce", LAMBDA, [bond_force(), external], (), "CustomExternalForce depends on it"),
            ("inside CustomCVForce", LAMBDA, [mixed], (), "CustomCVForce depends on it"),
            ("order", LAMBDA, [bond_force()], [bond_force()], "must be added to the System before"),
            ("no scaling", ALPHA, [bond_force()], (), "requires a TemperatureScalingIntegrator"),
        ]
        for name, config, forces, later, message in cases:
            with self.subTest(name), self.assertRaisesRegex(mm.OpenMMException, message):
                self.context(config, mm.VerletIntegrator(0.001), forces=forces, later=later)

    def test_temperature_scaling_errors(self):
        no_upper = ALPHA.replace("upperBoundary 1.02\n", "").replace("reflectingUpperBoundary on\n", "")
        no_reflection = ALPHA.replace("reflectingUpperBoundary on", "reflectingUpperBoundary off")
        cases = [
            ("boundary", no_upper, 0, 1, "requires lowerBoundary and upperBoundary"),
            ("reflection", no_reflection, 0, 1, "requires reflectingLowerBoundary"),
            ("Colvars group", ALPHA, 0, 0, "ColvarsForce in group 1"),
            ("physical group", ALPHA, 2, 1, "all physical forces in force group 0"),
        ]
        for name, config, physical, group, message in cases:
            force = bond_force()
            force.setForceGroup(physical)
            with self.subTest(name), self.assertRaisesRegex(mm.OpenMMException, message):
                self.context(config, TemperatureScalingIntegrator(0.001, 300, 1), forces=[force], group=group)
        system = mm.System()
        system.addParticle(1)
        with self.assertRaisesRegex(mm.OpenMMException, "requires a ColvarsForce"):
            mm.Context(system, TemperatureScalingIntegrator(0.001, 300, 1), mm.Platform.getPlatformByName("Reference"))

    def test_drive_temperature_scaling_and_lambda(self):
        config = ALPHA + LAMBDA + DISTANCE + "abf {\ncolvars alpha\nfullSamples 5\n}\n"
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                integrator = TemperatureScalingIntegrator(0.001, 300, 1, 1.01)
                context = self.context(config, integrator, platform, group=1)
                integrator.step(400)
                alpha = context.getParameter("temperatureScaling")
                self.colvars.finishRun(context)
                del context
                rows = read_trajectory(self.prefix)
                self.assertEqual([row["step"] for row in rows], list(range(401)))
                values = [row["alpha"] for row in rows]
                self.assertEqual(values[0], 1.01)
                self.assertClose(values[-1], alpha)
                self.assertGreaterEqual(min(values), 1.0)
                self.assertLessEqual(max(values), 1.02)
                self.assertGreater(max(values) - min(values), 1e-3)
                for row in rows:
                    energy, derivative = self.energy_and_derivative(row, row["l"])
                    self.assertClose(row["ft_l"], -derivative / row["alpha"], 1e-4)
                    self.assertClose(row["ft_alpha"], energy / row["alpha"]**2, 1e-4)

    def test_total_forces_are_scaled(self):
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                integrator = TemperatureScalingIntegrator(0.001, 300, 1, 2.0)
                context = self.context(DISTANCE, integrator, platform, group=1)
                integrator.step(10)
                del context
                for row in read_trajectory(self.prefix):
                    force = -K * (row["d"] - R0 - SHIFT * 0.5)
                    jacobian = 2 * BOLTZMANN * 300 / row["d"]  # At the temperature of the thermostat
                    self.assertClose(row["ft_d"], force / 2 + jacobian, 1e-4)

    def test_restart(self):
        config = ALPHA + LAMBDA + DISTANCE
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                rows = []
                restart = state = None
                for length in (40, 20, 20):
                    # First a complete run, then the same in two parts
                    if length == 40 or len(rows) == 1:
                        restart = state = None
                    integrator = TemperatureScalingIntegrator(0.001, 300, 0, 1.01)
                    context = self.context(config, integrator, platform, group=1, restart=restart)
                    if restart:
                        self.assertClose(context.getParameter("temperatureScaling"), rows[-1][-1]["alpha"], 1e-10)
                        self.assertClose(context.getParameter("alchLambda"), rows[-1][-1]["l"], 1e-10)
                        context.setPositions(state.getPositions())
                        context.setVelocities(state.getVelocities())
                    integrator.step(length)
                    self.colvars.finishRun(context)
                    state = context.getState(positions=True, velocities=True)
                    del context
                    rows.append(read_trajectory(self.prefix))
                    restart = self.prefix
                    self.prefix += "-next"
                for row, expected in zip(rows[1] + rows[2][1:], rows[0]):
                    for column, value in expected.items():
                        self.assertClose(row[column], value, 1e-4)
                self.assertEqual(rows[2][-1]["step"], 40)

    def test_sampled_energy(self):
        # Harmonic wells: the mean potential energy is that at the temperature alpha*T
        particles, alpha = 300, 2.0
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                system = mm.System()
                wells = mm.CustomExternalForce(f"0.5*{K}*(x^2+y^2+z^2)")
                for i in range(particles):
                    system.addParticle(12.0)
                    wells.addParticle(i)
                system.addForce(wells)
                colvars = ColvarsForce.fromConfigString(
                    parameter("alpha", "temperatureScaling { }", extended=False, lower=1, upper=2), self.prefix)
                colvars.setForceGroup(1)
                system.addForce(colvars)
                integrator = TemperatureScalingIntegrator(0.001, 300, 20, alpha)
                integrator.setRandomNumberSeed(1)  # The mean varies by 1.25% (standard deviation) between seeds
                context = mm.Context(system, integrator, mm.Platform.getPlatformByName(platform))
                context.setPositions([mm.Vec3(0, 0, 0)] * particles)
                integrator.step(300)
                integrator.setStepSize(0.004)  # Coefficients depend on the step size
                integrator.step(200)
                total, samples = 0.0, 150
                for _ in range(samples):
                    integrator.step(15)
                    total += context.getState(energy=True).getPotentialEnergy()._value
                del context  # Only one Colvars instance may exist at a time
                expected = 1.5 * particles * BOLTZMANN * 300 * alpha
                self.assertClose(total / samples, expected, 0.03)


if __name__ == "__main__":
    unittest.main()
