#!/usr/bin/env python3
"""Regressions for AlchemicalPMEForce imaging and CUDA numeric literals."""

import os
import unittest

import openmm as mm
from openmm import unit
from openmm_colvars import AlchemicalPMEForce


PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference").split()


def evaluate(force, positions, box_vectors, platform):
    system = mm.System()
    for _ in positions:
        system.addParticle(1.0)
    vectors = [mm.Vec3(*vector) for vector in box_vectors]
    system.setDefaultPeriodicBoxVectors(*vectors)
    system.addForce(force)
    properties = {"Precision": "double"} if platform == "CUDA" else {}
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName(platform), properties)
    context.setPositions([mm.Vec3(*position) for position in positions])
    context.setPeriodicBoxVectors(*vectors)
    state = context.getState(energy=True, forces=True)
    energy = state.getPotentialEnergy().value_in_unit(unit.kilojoules_per_mole)
    forces = state.getForces().value_in_unit(unit.kilojoules_per_mole/unit.nanometer)
    del context
    return energy, forces


def alchemical_lj(cutoff, sigma, epsilon):
    force = AlchemicalPMEForce()
    force.setNonbondedMethod(AlchemicalPMEForce.CutoffPeriodic)
    force.setCutoffDistance(cutoff)
    for _ in range(2):
        force.addParticle(0.0, 0.0, sigma, sigma, epsilon, epsilon)
    return force


def native_lj(cutoff, sigma, epsilon):
    force = mm.NonbondedForce()
    force.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
    force.setCutoffDistance(cutoff)
    # AlchemicalPMEForce has no analytical long-range dispersion correction.
    force.setUseDispersionCorrection(False)
    for _ in range(2):
        force.addParticle(0.0, sigma, epsilon)
    return force


class TestAlchemicalRegressions(unittest.TestCase):
    def test_reduced_triclinic_minimum_image_matches_native(self):
        box_vectors = ((2.0, 0.0, 0.0), (0.9, 2.0, 0.0), (0.9, 0.9, 2.0))
        positions = ((0.0, 0.0, 0.0), (0.63, 1.1525, 0.45))
        expected_energy, expected_forces = evaluate(
            native_lj(1.0, 0.5, 0.2), positions, box_vectors, "Reference")
        actual_energy, actual_forces = evaluate(
            alchemical_lj(1.0, 0.5, 0.2), positions, box_vectors, "Reference")

        # The sequential image is within the cutoff; independent fractional
        # rounding leaves the pair outside it and incorrectly gives zero energy.
        self.assertGreater(abs(expected_energy), 1.0e-6)
        self.assertAlmostEqual(actual_energy, expected_energy, delta=1.0e-10)
        for actual, expected in zip(actual_forces, expected_forces):
            for component, reference in zip(actual, expected):
                self.assertAlmostEqual(component, reference, delta=1.0e-8)

    def test_small_cutoff_literals_match_analytical_energy(self):
        # With six decimal places, these cutoff squares become 0.000001 and
        # 0.000000 respectively.  The separations expose both wrong directions.
        cases = ((0.00071, 0.00075), (0.00070, 0.00065))
        sigma = 0.0005
        epsilon = 0.001
        box_vectors = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
        for cutoff, separation in cases:
            sr6 = (sigma/separation)**6
            included = separation < cutoff
            expected = 4.0*epsilon*(sr6*sr6-sr6) if included else 0.0
            expected_force = 24.0*epsilon*(sr6-2.0*sr6*sr6)/separation if included else 0.0
            positions = ((0.0, 0.0, 0.0), (separation, 0.0, 0.0))
            for platform in PLATFORMS:
                with self.subTest(cutoff=cutoff, separation=separation, platform=platform):
                    energy, forces = evaluate(
                        alchemical_lj(cutoff, sigma, epsilon), positions, box_vectors, platform)
                    self.assertAlmostEqual(energy, expected, delta=1.0e-6)
                    for atom, sign in ((0, 1.0), (1, -1.0)):
                        for axis, component in enumerate(forces[atom]):
                            expected_component = sign*expected_force if axis == 0 else 0.0
                            self.assertAlmostEqual(
                                component, expected_component,
                                delta=1.0e-6*max(1.0, abs(expected_component)))


if __name__ == "__main__":
    unittest.main()
