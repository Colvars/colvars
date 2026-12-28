#!/usr/bin/env python3
"""Energies and forces of alchemical systems, compared with native OpenMM forces."""

import copy
import os
import unittest

import numpy as np
import openmm as mm
from openmm import unit
from openmm_colvars import AlchemicalPMEForce
from openmm_fep import FEPAtoms, FEPConfig, prepare_fep_system, prepare_lambda_abf_system
from openmm_fep.openmm import set_context_lambda


PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference").split()
KJ = unit.kilojoules_per_mole
LAMBDA = "alchLambda"
BOX = 2.4
GROW, VANISH = range(5), range(5, 10)
METHODS = ("NoCutoff", "CutoffPeriodic", "PME")
# (alch_elec_lambda_start, alch_vdw_lambda_end)
SCHEDULES = ((0.0, 1.0), (0.5, 1.0), (0.5, 0.6))


def make_config(elec_start=0.5, vdw_end=1.0):
    return FEPConfig(alch_atoms=FEPAtoms(grow=GROW, vanish=VANISH), windows=[0.0, 1.0], steps=[1],
                     alch_elec_lambda_start=elec_start, alch_vdw_lambda_end=vdw_end)


def periodic_system():
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(mm.Vec3(BOX, 0, 0), mm.Vec3(0, BOX, 0), mm.Vec3(0, 0, BOX))
    return system


def dual_topology(method="PME", overlap=False):
    """Growing and vanishing chains of 5 atoms among ions; the end atoms of each chain interact normally."""
    rng = np.random.default_rng(1)
    grid = np.array([(i, j, k) for i in range(5) for j in range(5) for k in range(5)])*(BOX/5)
    grid += rng.uniform(-0.03, 0.03, grid.shape)
    chain = np.array([[0.75+0.12*i, 1.0+0.05*(i % 2), 1.0] for i in range(5)])
    chains = np.vstack([chain, chain if overlap else chain+[0.0, 0.45, 0.05]])
    distances = np.linalg.norm(grid[:, None]-chains[None], axis=2).min(axis=1)
    ions = grid[distances > 0.3]
    charges = [0.3, -0.4, 0.2, -0.3, 0.4]
    # Both chains have a net charge
    parameters = [(q, 0.3, 0.4) for q in charges] + [(0.05-1.2*q, 0.33, 0.3) for q in charges]
    parameters += [(0.4*(-1)**i, 0.28, 0.5) for i in range(len(ions))]

    system = periodic_system()
    force = mm.NonbondedForce()
    force.setNonbondedMethod(getattr(mm.NonbondedForce, method))
    force.setCutoffDistance(1.0)
    force.setUseDispersionCorrection(False)
    if method == "PME":
        force.setPMEParameters(3.2, 32, 32, 32)
    for p in parameters:
        system.addParticle(12.0)
        force.addParticle(*p)
    for first in (0, 5):
        for i in range(first, first+5):
            for j in range(i+1, first+5):
                if j-i <= 2:
                    force.addException(i, j, 0.0, 1.0, 0.0)
                elif j-i == 3:
                    force.addException(i, j, 0.8*parameters[i][0]*parameters[j][0], 0.3, 0.2)
    system.addForce(force)
    return system, np.vstack([chains, ions])


def nonbonded_force(system):
    return next(f for f in system.getForces() if isinstance(f, mm.NonbondedForce))


def end_state(system, absent):
    """The same system with only native forces, without the interactions of the absent chain."""
    system = copy.deepcopy(system)
    force = nonbonded_force(system)
    for i in absent:
        force.setParticleParameters(i, 0.0, 1.0, 0.0)
    for index in range(force.getNumExceptions()):
        i, j, *_ = force.getExceptionParameters(index)
        if i in absent or j in absent:
            force.setExceptionParameters(index, i, j, 0.0, 1.0, 0.0)
    for i in GROW:
        for j in VANISH:
            force.addException(i, j, 0.0, 1.0, 0.0)
    return system


def make_context(system, positions, platform):
    properties = {"Precision": "double"} if platform == "CUDA" else {}
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(platform), properties)
    set_positions(context, positions)
    return context


def set_positions(context, positions):
    context.setPositions([mm.Vec3(*p) for p in positions])


def evaluate(context):
    state = context.getState(energy=True, forces=True)
    return (state.getPotentialEnergy().value_in_unit(KJ),
            state.getForces(asNumpy=True).value_in_unit(KJ/unit.nanometer))


class TestAlchemicalEnergies(unittest.TestCase):
    def assertSame(self, actual, expected, energy_tolerance=1e-3, force_tolerance=1e-3):
        self.assertAlmostEqual(actual[0], expected[0], delta=energy_tolerance)
        self.assertLess(np.abs(actual[1]-expected[1]).max(), force_tolerance)

    def test_end_states_match_native_forces(self):
        config = make_config()
        for platform in PLATFORMS:
            for method in METHODS:
                system, positions = dual_topology(method)
                fep = make_context(prepare_fep_system(system, config).system, positions, platform)
                continuous = make_context(prepare_lambda_abf_system(system, config).system, positions, platform)
                for lam, absent in ((0.0, GROW), (1.0, VANISH)):
                    with self.subTest(platform=platform, method=method, lam=lam):
                        native = evaluate(make_context(end_state(system, absent), positions, platform))
                        set_context_lambda(fep, config, lam)
                        self.assertSame(evaluate(fep), native)
                        continuous.setParameter(LAMBDA, lam)
                        self.assertSame(evaluate(continuous), native)

    def test_continuous_lambda_matches_fep(self):
        system, positions = dual_topology()
        for platform in PLATFORMS:
            for schedule in SCHEDULES:
                config = make_config(*schedule)
                fep = make_context(prepare_fep_system(system, config).system, positions, platform)
                continuous = make_context(prepare_lambda_abf_system(system, config).system, positions, platform)
                for lam in (0.2, 0.5, 0.77):
                    with self.subTest(platform=platform, schedule=schedule, lam=lam):
                        set_context_lambda(fep, config, lam)
                        continuous.setParameter(LAMBDA, lam)
                        self.assertSame(evaluate(continuous), evaluate(fep))

    def test_exception_between_identical_particles(self):
        """On GPUs, OpenMM reorders identical particles unless an exception distinguishes them"""
        spacing, n = 0.4, 12
        box = n*spacing
        rng = np.random.default_rng(5)
        positions = np.array([(i, j, k) for i in range(n) for j in range(n) for k in range(n)])*spacing
        positions += rng.uniform(-0.05, 0.05, positions.shape)
        native = mm.NonbondedForce()
        native.setNonbondedMethod(mm.NonbondedForce.CutoffPeriodic)
        alchemical = AlchemicalPMEForce()
        alchemical.setNonbondedMethod(AlchemicalPMEForce.CutoffPeriodic)
        for _ in positions:
            native.addParticle(0.3, 0.2, 0.0)
            alchemical.addParticle(0.3, 0.3, 0.2, 0.2, 0.0, 0.0)
        native.addException(0, 1, 5.0, 0.2, 0.0)
        # As AlchemicalPMEForce always does
        native.setExceptionsUsePeriodicBoundaryConditions(True)
        alchemical.addException(0, 1, 5.0, 5.0, 0.2, 0.2, 0.0, 0.0)
        systems = []
        for force in (native, alchemical):
            force.setCutoffDistance(1.0)
            system = mm.System()
            system.setDefaultPeriodicBoxVectors(mm.Vec3(box, 0, 0), mm.Vec3(0, box, 0), mm.Vec3(0, 0, box))
            for _ in positions:
                system.addParticle(20.0)
            system.addForce(force)
            systems.append(system)
        reference = make_context(systems[0], positions, "Reference")
        for platform in PLATFORMS:
            context = make_context(systems[1], positions, platform)
            for shuffle in range(2):
                with self.subTest(platform=platform, shuffle=shuffle):
                    if shuffle:
                        positions = positions[rng.permutation(len(positions))]
                        set_positions(context, positions)
                        set_positions(reference, positions)
                    self.assertSame(evaluate(context), evaluate(reference), energy_tolerance=0.05)


class TestUnsupportedInput(unittest.TestCase):
    def test_pme_grid_too_small_for_interpolation_order(self):
        for platform in PLATFORMS:
            for grid, order, valid in (((4, 8, 8), 5, False), ((8, 8, 4), 5, False), ((5, 5, 5), 5, False),
                                       ((6, 6, 6), 5, True)):
                with self.subTest(platform=platform, grid=grid, order=order):
                    system = periodic_system()
                    force = AlchemicalPMEForce()
                    force.setPMEParameters(3.2, *grid)
                    force.setPMEInterpolationOrder(order)
                    for charge in (0.4, -0.4):
                        system.addParticle(12.0)
                        force.addParticle(charge, charge, 0.3, 0.3, 0.0, 0.0)
                    system.addForce(force)

                    def run():
                        return evaluate(make_context(system, [(0, 0, 0), (0.5, 0, 0)], platform))
                    if valid:
                        self.assertTrue(np.isfinite(run()[0]))
                    else:
                        with self.assertRaisesRegex(mm.OpenMMException, "larger than the interpolation order"):
                            run()


if __name__ == "__main__":
    unittest.main()
