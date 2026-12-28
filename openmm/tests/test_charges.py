#!/usr/bin/env python3
"""Charges used by dipole variables: read from the forces, or set by the user."""

import math
import os
from pathlib import Path
import tempfile
import unittest

import openmm as mm
from openmm import unit
from openmm_colvars import ColvarsForce
from openmm_fep import FEPAtoms, FEPConfig, prepare_lambda_abf_system

PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference CPU").split()
CHARGES = [0.5, -0.8, 0.3, 0.2, -0.6, 0.4]
MASSES = [12.0, 16.0, 1.0, 14.0, 12.0, 1.0]
POSITIONS = [(0.1, 0.2, 0.1), (0.3, 0.25, 0.1), (0.2, 0.5, 0.3), (0.6, 0.1, 0.4), (0.9, 0.3, 0.2), (0.7, 0.6, 0.6)]
OTHER = [0.1, 0.2, -0.7, 0.0, 0.0, 0.0]


def group(name, atoms):
    return f"{name} {{ atomNumbers {atoms} }}\n"


MAGNITUDE = "colvarsTrajFrequency 1\ncolvar {\nname d\ndipoleMagnitude {\n" + group("atoms", "1 2 3") + "}\n}\n"
ANGLE = ("colvarsTrajFrequency 1\ncolvar {\nname d\ndipoleAngle {\n" + group("group1", "1 2 3") +
         group("group2", "4") + group("group3", "5") + "}\n}\n")
COMBINATION = ("colvarsTrajFrequency 1\ncolvar {\nname d\nlinearCombination {\ndipoleMagnitude {\n" +
               group("atoms", "1 2 3") + "}\n}\n}\n")
DISTANCE = ("colvarsTrajFrequency 1\ncolvar {\nname d\ndistance {\n" + group("group1", "1") + group("group2", "2") +
            "}\n}\n")


def dipole(charges, masses=MASSES, positions=POSITIONS, atoms=(0, 1, 2)):
    """Relative to the center of mass"""
    mass = sum(masses[i] for i in atoms)
    center = [sum(masses[i] * positions[i][k] for i in atoms) / mass for k in range(3)]
    return [sum(charges[i] * (positions[i][k] - center[k]) for i in atoms) for k in range(3)]


def nonbonded_force(charges=CHARGES):
    force = mm.NonbondedForce()
    for charge in charges:
        force.addParticle(charge, 0.1, 0.0)
    return force


class TestCharges(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.prefix = str(Path(directory.name) / "out")

    def value(self, config, forces, setup=lambda colvars: None, platform="Reference", system=None):
        """Value of the variable at the initial positions"""
        if system is None:
            system = mm.System()
            for mass in MASSES:
                system.addParticle(mass)
            for force in forces:
                system.addForce(force)
        colvars = ColvarsForce.fromConfigString(config, self.prefix)
        setup(colvars)
        system.addForce(colvars)
        context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(platform))
        context.setPositions(POSITIONS)
        context.computeVirtualSites()
        colvars.finishRun(context)
        del context
        lines = Path(self.prefix + ".colvars.traj").read_text().splitlines()
        return float(next(line for line in lines if not line.startswith("#")).split()[1])

    def assertDipole(self, value, charges, **arguments):
        self.assertAlmostEqual(value, math.hypot(*dipole(charges, **arguments)), delta=1e-6)

    def test_default_charges(self):
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                self.assertDipole(self.value(MAGNITUDE, [nonbonded_force()], platform=platform), CHARGES)
                self.assertDipole(self.value(COMBINATION, [nonbonded_force()], platform=platform), CHARGES)
                vector = dipole(CHARGES)
                axis = [b - a for a, b in zip(POSITIONS[3], POSITIONS[4])]
                cosine = sum(a * b for a, b in zip(vector, axis)) / math.hypot(*vector) / math.hypot(*axis)
                self.assertAlmostEqual(self.value(ANGLE, [nonbonded_force()], platform=platform),
                                       math.degrees(math.acos(cosine)), delta=1e-4)

    def test_virtual_site(self):
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                system = mm.System()
                masses = [12.0, 16.0, 0.0, 1.0, 1.0, 1.0]
                for mass in masses:
                    system.addParticle(mass)
                system.setVirtualSite(2, mm.TwoParticleAverageSite(0, 1, 0.3, 0.7))
                system.addForce(nonbonded_force())
                positions = list(POSITIONS)
                positions[2] = tuple(0.3 * a + 0.7 * b for a, b in zip(*POSITIONS[:2]))
                self.assertDipole(self.value(MAGNITUDE, [], platform=platform, system=system), CHARGES,
                                  masses=masses, positions=positions)

    def test_user_charges(self):
        single = [CHARGES[0], 0.9] + CHARGES[2:]
        with_units = [charge * unit.elementary_charge for charge in OTHER]
        cases = [
            ("all", lambda c: c.setParticleCharges(OTHER), OTHER),
            ("list of quantities", lambda c: c.setParticleCharges(with_units), OTHER),
            ("quantity", lambda c: c.setParticleCharges(OTHER * unit.elementary_charge), OTHER),
            ("one", lambda c: c.setParticleCharge(1, 0.9), single),
            ("one, with unit", lambda c: c.setParticleCharge(1, 0.9 * unit.elementary_charge), single),
            ("all, then one", lambda c: (c.setParticleCharges(OTHER), c.setParticleCharge(1, 0.9)),
             [OTHER[0], 0.9] + OTHER[2:]),
            ("one, then all", lambda c: (c.setParticleCharge(1, 0.9), c.setParticleCharges(OTHER)), OTHER),
            ("back to default", lambda c: (c.setParticleCharge(1, 0.9), c.setParticleCharges([])), CHARGES),
        ]
        for name, setup, expected in cases:
            with self.subTest(name):
                self.assertDipole(self.value(MAGNITUDE, [nonbonded_force()], setup), expected)
        self.assertDipole(self.value(MAGNITUDE, [], lambda c: c.setParticleCharges(OTHER)), OTHER)

    def test_getters(self):
        colvars = ColvarsForce.fromConfigString(MAGNITUDE, self.prefix)
        self.assertEqual(list(colvars.getParticleCharges()), [])
        self.assertFalse(colvars.hasParticleCharge(1))
        with self.assertRaisesRegex(mm.OpenMMException, "has not been set"):
            colvars.getParticleCharge(1)
        colvars.setParticleCharge(1, 0.9)
        self.assertEqual(colvars.getParticleCharge(1), 0.9)
        self.assertFalse(colvars.hasParticleCharge(0))
        colvars.setParticleCharges(OTHER)
        self.assertEqual(list(colvars.getParticleCharges()), OTHER)
        self.assertEqual(colvars.getParticleCharge(1), OTHER[1])

    def test_unknown_charges(self):
        inside = mm.CustomCVForce("E")
        inside.addCollectiveVariable("E", nonbonded_force())

        def offset(particle, scale=0.1):
            force = nonbonded_force()
            force.addGlobalParameter("alchLambda", 0.0)
            force.addParticleParameterOffset("alchLambda", particle, scale, 0.01, 0.0)
            return force

        cases = [
            ("no force", [], "atom number 1 has no charge"),
            ("inside CustomCVForce", [inside], "atom number 1 has no charge"),
            ("different charges", [nonbonded_force(), nonbonded_force(OTHER)], "atom number 1 has different charges"),
            ("parameter", [offset(2)], "atom number 3 has a charge that depends on alchLambda"),
        ]
        for name, forces, message in cases:
            for config in (MAGNITUDE, ANGLE, COMBINATION):
                with self.subTest(name), self.assertRaisesRegex(mm.OpenMMException, message + ".*setParticleCharges"):
                    self.value(config, [mm.XmlSerializer.clone(force) for force in forces])
            with self.subTest(name + ", not needed"):
                self.value(DISTANCE, [mm.XmlSerializer.clone(force) for force in forces])
            with self.subTest(name + ", set by the user"):
                self.assertDipole(self.value(MAGNITUDE, forces, lambda c: c.setParticleCharges(OTHER)), OTHER)
        # The other atoms, including those of the other groups of dipoleAngle, do not matter
        self.assertDipole(self.value(MAGNITUDE, [offset(3)]), CHARGES)
        self.value(ANGLE, [offset(3)])
        self.assertDipole(self.value(MAGNITUDE, [offset(2, scale=0.0)]), CHARGES)
        self.assertDipole(self.value(MAGNITUDE, [nonbonded_force(), nonbonded_force()]), CHARGES)

    def test_wrong_number_of_charges(self):
        for setup, message in ((lambda c: c.setParticleCharges(OTHER[:3]), "given 3 charges, but the System has 6"),
                               (lambda c: c.setParticleCharge(6, 0.1), "for particle 6, but the System has 6")):
            with self.assertRaisesRegex(mm.OpenMMException, message):
                self.value(MAGNITUDE, [nonbonded_force()], setup)

    def test_fep_system(self):
        def prepare(grow):
            system = mm.System()
            system.setDefaultPeriodicBoxVectors(mm.Vec3(3, 0, 0), mm.Vec3(0, 3, 0), mm.Vec3(0, 0, 3))
            for mass in MASSES:
                system.addParticle(mass)
            force = nonbonded_force()
            force.setNonbondedMethod(force.PME)
            force.setPMEParameters(3.0, 24, 24, 24)
            system.addForce(force)
            config = FEPConfig(alch_atoms=FEPAtoms(grow=grow), windows=[0.0, 1.0], steps=[1],
                               alch_elec_lambda_start=0.0)
            return prepare_lambda_abf_system(system, config).system

        self.assertDipole(self.value(MAGNITUDE, [], system=prepare([4, 5])), CHARGES)
        with self.assertRaisesRegex(mm.OpenMMException, "atom number 2 has a charge that depends on"):
            self.value(MAGNITUDE, [], system=prepare([1]))


if __name__ == "__main__":
    unittest.main()
