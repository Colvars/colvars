"""Check which OpenMM force evaluations Colvars counts as simulation steps.

Energy queries and Monte Carlo barostat moves must not change the state of Colvars,
multiple time step integrators must provide total forces from all force groups, and
finishRun() must add the last step of a run, as in other MD engines.
"""

import os
import tempfile
import unittest
from pathlib import Path

import openmm as mm
from openmm_colvars import ColvarsForce

PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference CPU").split()

COLVAR = """
colvarsTrajFrequency 1
colvarsRestartFrequency 5
colvar {{
  name d
  width 0.05
  lowerBoundary 0.0
  upperBoundary 3.0
  {options}
  distance {{ forceNoPBC yes
    group1 {{ atomNumbers 1 }}
    group2 {{ atomNumbers 2 }} }}
}}
"""
EXTENDED = """extendedLagrangian on
  extendedFluctuation 0.02
  extendedTimeConstant 100
  extendedLangevinDamping 1"""
ABF = "abf { colvars d\n fullSamples 2\n outputFreq 1 }\n"
BIASES = {
    "histogram": "histogram { colvars d\n outputFreq 1 }\n",
    "metadynamics": "metadynamics { colvars d\n hillWeight 0.05\n newHillFrequency 1\n hillWidth 2\n outputFreq 1 }\n",
    "opes": "opes_metad { colvars d\n newHillFrequency 1\n barrier 5\n gaussianSigma 0.05\n neighborList on\n"
            " outputFreq 1 }\n",
    "abf": ABF,
    "moving restraint": "harmonic { colvars d\n centers 0.5\n targetCenters 0.6\n targetNumSteps 20\n"
                        " forceConstant 1\n outputAccumulatedWork on }\n",
}


def data_lines(path):
    return [line for line in path.read_text().splitlines() if line.strip() and not line.startswith("#")]


def trajectory(prefix):
    path = Path(f"{prefix}.colvars.traj")
    columns = path.read_text().splitlines()[0].split()[1:]
    return [dict(zip(columns, map(float, line.split()))) for line in data_lines(path)]


def samples(prefix):
    return sum(float(line.split()[1]) for line in data_lines(Path(f"{prefix}.count")))


def make_context(config, prefix, platform, integrator, barostat=None, num_atoms=8,
                 restart=None):
    """Particles in a periodic box. barostat: None, "before" or "after" ColvarsForce."""
    system = mm.System()
    system.setDefaultPeriodicBoxVectors(mm.Vec3(3, 0, 0), mm.Vec3(0, 3, 0), mm.Vec3(0, 0, 3))
    nonbonded = mm.NonbondedForce()
    nonbonded.setNonbondedMethod(nonbonded.CutoffPeriodic)
    nonbonded.setCutoffDistance(1.2)
    for _ in range(num_atoms):
        system.addParticle(12)
        nonbonded.addParticle(0, 0.3, 0.2)
    system.addForce(nonbonded)
    monte_carlo = mm.MonteCarloBarostat(1, 300, 1)
    monte_carlo.setRandomNumberSeed(3)
    if barostat == "before":
        system.addForce(monte_carlo)
    force = ColvarsForce.fromConfigString(config, str(prefix))
    if restart:
        force.setRestartInputPrefix(str(restart))
    force.setTargetTemperature(300)
    force.setRandomSeed(5)
    system.addForce(force)
    if barostat == "after":
        system.addForce(monte_carlo)
    properties = {"Threads": "1"} if platform == "CPU" else {"Precision": "double"} if platform == "CUDA" else {}
    context = mm.Context(system, integrator, mm.Platform.getPlatformByName(platform), properties)
    context.setPositions([mm.Vec3(0.4 + (k % 2) * 0.5 + 0.02 * k, 0.4 + 0.8 * ((k // 2) % 2), 0.4 + 0.8 * (k // 4))
                          for k in range(num_atoms)])
    context.setVelocitiesToTemperature(300, 11)
    return system, force, context


def langevin():
    integrator = mm.LangevinMiddleIntegrator(300, 1, 0.001)
    integrator.setRandomNumberSeed(7)
    return integrator


class TestTrialEvaluations(unittest.TestCase):
    def run_system(self, config, platform, integrator, barostat, query, steps=20):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "x"
            system, force, context = make_context(config, prefix, platform, integrator, barostat)
            for _ in range(steps):
                if query:
                    context.getState(energy=True)
                    context.getState(forces=True)
                integrator.step(1)
            force.finishRun(context)
            if query:
                context.getState(energy=True, forces=True)
            positions = [tuple(p) for p in context.getState(positions=True).getPositions()._value]
            volume = context.getState().getPeriodicBoxVolume()._value
            del context
            files = {path.name: data_lines(path) for path in Path(tmp).iterdir()}
            return files, positions, volume

    def test_queries_and_barostat_do_not_change_results(self):
        cases = [(name, COLVAR.format(options="") + bias) for name, bias in BIASES.items()]
        cases += [("extended " + name, COLVAR.format(options=EXTENDED) + BIASES[name])
                  for name in ("abf", "metadynamics")]
        for platform in PLATFORMS:
            for integrator in (langevin, lambda: mm.VerletIntegrator(0.001)):
                for barostat in (None, "before"):
                    for name, config in cases:
                        with self.subTest(platform=platform, bias=name, barostat=barostat,
                                          integrator=type(integrator()).__name__):
                            reference = self.run_system(config, platform, integrator(), barostat, False)
                            queried = self.run_system(config, platform, integrator(), barostat, True)
                            self.assertEqual(len(reference[0]["x.colvars.traj"]), 21)
                            self.assertEqual(queried, reference)
                            if barostat:
                                self.assertNotAlmostEqual(reference[2], 27.0, places=3)

    def test_unsupported_barostat_cases_are_rejected(self):
        two = COLVAR.format(options="") + COLVAR.format(options="").split("5\n", 1)[1].replace("name d", "name e")
        abf2d = "abf { colvars d e\n outputFreq 1 }\n"
        no_update = mm.CustomIntegrator(0.001)
        no_update.addComputePerDof("v", "v+dt*f/m")
        no_update.addComputePerDof("x", "x+dt*v")
        harmonic = "harmonic { colvars d\n centers 0.5\n forceConstant 1\n outputFreq 2\n timeStepFactor 2 }\n"
        cases = [
            ("order", COLVAR.format(options=""), langevin(), "after", "must be added to the System after"),
            ("integrator", COLVAR.format(options=""), no_update, "before", "addUpdateContextState"),
            ("2D ABF", two + abf2d, langevin(), "before", "ABF on two or more variables"),
            ("timeStepFactor", COLVAR.format(options="") + harmonic, langevin(), "before", "timeStepFactor"),
        ]
        with tempfile.TemporaryDirectory() as tmp:
            for name, config, integrator, barostat, message in cases:
                with self.subTest(case=name), self.assertRaisesRegex(mm.OpenMMException, message):
                    make_context(config, Path(tmp) / "x", "Reference", integrator, barostat)
            make_context(two + abf2d, Path(tmp) / "y", "Reference", langevin())


class TestForceGroups(unittest.TestCase):
    # Force on d: (f2 - f1)/2, from a slow constant force and a fast harmonic one
    SLOW = 100.0
    SPRING = 5000.0

    def run_groups(self, platform, integrator, colvars_group, steps=20, options="", bias=ABF, virtual=False,
                   positions=None, query=False, total_force=True):
        with tempfile.TemporaryDirectory() as tmp:
            prefix = Path(tmp) / "x"
            system = mm.System()
            system.addParticle(12)
            system.addParticle(12)
            slow = mm.CustomExternalForce("-g*x")
            slow.addPerParticleParameter("g")
            slow.addParticle(1, [self.SLOW])
            fast = mm.HarmonicBondForce()
            fast.addBond(0, 1, 1.0, self.SPRING)
            fast.setForceGroup(1)
            system.addForce(slow)
            system.addForce(fast)
            if virtual:
                system.addParticle(0)
                system.setVirtualSite(2, mm.TwoParticleAverageSite(0, 1, 0.25, 0.75))
                fast.addBond(0, 2, 0.75, self.SPRING)
                fast.addBond(1, 2, 0.25, 2 * self.SPRING)
            force = ColvarsForce.fromConfigString(
                COLVAR.format(options="outputTotalForce on\n" * total_force + options) + bias, str(prefix))
            force.setTargetTemperature(300)
            force.setForceGroup(colvars_group)
            system.addForce(force)
            context = mm.Context(system, integrator, mm.Platform.getPlatformByName(platform))
            context.setPositions([mm.Vec3(0, 0, 0), mm.Vec3(1.05, 0, 0)] + [mm.Vec3(0, 0, 0)] * virtual)
            if virtual:
                context.computeVirtualSites()
            if positions is None:
                integrator.step(steps)
            else:
                def record():
                    xyz = context.getState(positions=True).getPositions()._value
                    positions.append(sum((a - b)**2 for a, b in zip(xyz[1], xyz[0]))**0.5)
                record()
                for _ in range(steps):
                    if query:
                        context.getState(energy=True)
                        context.getState(forces=True)
                    integrator.step(1)
                    record()
            force.finishRun(context)
            del context
            return trajectory(prefix), samples(prefix) if bias == ABF else None

    def check_total_forces(self, rows, virtual, delta):
        for row in rows[1:]:
            spring = self.SPRING
            stretch = row["d"] - 1.0
            # Colvars adds the geometric (Jacobian) contribution 2kT/d
            expected = self.SLOW / 2 - spring * stretch + 2 * 0.00831446 * 300 / row["d"]
            if virtual:
                # Energy k/2 (3d/4-3/4)^2 + k (d/4-1/4)^2
                expected -= spring * stretch * (0.75**2 + 2 * 0.25**2)
            self.assertAlmostEqual(row["ft_d"], expected, delta=delta)

    def test_total_force_includes_all_groups(self):
        integrators = {
            "Verlet": lambda: mm.VerletIntegrator(0.001),
            "MTS": lambda: mm.MTSIntegrator(0.002, [(0, 1), (1, 2)]),
            # No noise: the distance stays parallel to the constant force
            "MTSLangevin": lambda: mm.MTSLangevinIntegrator(0, 1, 0.002, [(0, 1), (1, 4)]),
        }
        for platform in PLATFORMS:
            for name, integrator in integrators.items():
                for group, virtual in ((0, False), (0, True), (1, False), (1, True)):
                    if platform == "CUDA" and name != "Verlet" and group == 1:
                        continue  # See test_fast_group_on_cuda_is_rejected
                    with self.subTest(platform=platform, integrator=name, group=group, virtual_site=virtual):
                        rows, _ = self.run_groups(platform, integrator(), group, virtual=virtual,
                                                      bias=ABF.replace("outputFreq", "applyBias off\n outputFreq"))
                        self.assertGreater(max(abs(r["d"] - 1.05) for r in rows), 1e-3)
                        # On Reference and CPU, OpenMM itself uses the virtual site of the previous step
                        # for forces computed within a CustomIntegrator step
                        stale_site = virtual and name != "Verlet"
                        self.check_total_forces(rows, virtual, 2.0 if stale_site else 1e-3)

    def test_each_step_is_sampled_once(self):
        for platform in PLATFORMS:
            # 20 steps and the final one, without step zero
            self.assertEqual(self.run_groups(platform, mm.VerletIntegrator(0.001), 0)[1], 20)
            for group in (0, 1):
                if platform == "CUDA" and group == 1:
                    continue  # See test_fast_group_on_cuda_is_rejected
                integrator = mm.MTSIntegrator(0.002, [(0, 1), (1, 2)])
                self.assertEqual(self.run_groups(platform, integrator, group)[1], 20)

    def test_incomplete_total_forces_are_rejected(self):
        for platform in PLATFORMS:
            for update, message in ((True, "same positions"), (False, "addUpdateContextState")):
                # The two groups are never evaluated at the same positions
                integrator = mm.CustomIntegrator(0.001)
                if update:
                    integrator.addUpdateContextState()
                for group in (0, 1):
                    integrator.addComputePerDof("v", f"v+dt*f{group}/m")
                    integrator.addComputePerDof("x", "x+0.5*dt*v")
                with self.subTest(platform=platform, message=message), \
                        self.assertRaisesRegex(mm.OpenMMException, message):
                    self.run_groups(platform, integrator, 0)

    @unittest.skipUnless("CUDA" in PLATFORMS, "CUDA only")
    def test_fast_group_on_cuda_is_rejected(self):
        # CUDA reuses the forces of all groups from the end of the previous step, so the fast group
        # is always computed before the slow one. Reference and CPU compute it again.
        for name in ("abf", "metadynamics"):
            with self.subTest(bias=name), \
                    self.assertRaisesRegex(mm.OpenMMException, "group evaluated least often"):
                self.run_groups("CUDA", mm.MTSIntegrator(0.002, [(0, 1), (1, 2)]), 1, bias=BIASES[name])

    def test_biases_without_total_forces(self):
        for platform in PLATFORMS:
            for group in (0, 1):
                if platform == "CUDA" and group == 1:
                    continue  # See test_fast_group_on_cuda_is_rejected
                with self.subTest(platform=platform, group=group):
                    integrator = mm.MTSIntegrator(0.002, [(0, 1), (1, 2)])
                    rows, _ = self.run_groups(platform, integrator, group, options=EXTENDED,
                                              bias=BIASES["metadynamics"])
                    self.assertEqual([r["step"] for r in rows], list(range(21)))

    def test_recorded_positions_match_steps(self):
        integrators = {
            "Verlet": lambda: mm.VerletIntegrator(0.001),
            "MTS": lambda: mm.MTSIntegrator(0.002, [(0, 1), (1, 2)]),
            "MTS, 4 substeps": lambda: mm.MTSIntegrator(0.002, [(0, 1), (1, 4)]),
            "MTS, one group": lambda: mm.MTSIntegrator(0.002, [(0, 1)]),
            "MTSLangevin": lambda: mm.MTSLangevinIntegrator(300, 1, 0.002, [(0, 1), (1, 2)]),
        }
        for platform in PLATFORMS:
            for name, integrator in integrators.items():
                for bias in ("abf", "moving restraint"):
                    for group in (0, 1):
                        if group == 1 and (platform == "CUDA" and name != "Verlet" or name == "MTS, one group"):
                            continue
                        with self.subTest(platform=platform, integrator=name, bias=bias, group=group):
                            positions = []
                            mts = integrator()
                            if name == "MTS, one group":
                                mts.setIntegrationForceGroups({0})
                            rows, _ = self.run_groups(platform, mts, group, steps=8, bias=BIASES[bias],
                                                      positions=positions, total_force=(bias == "abf"))
                            # ABF in the slow group lacks forces at step zero, which it does not count
                            first = rows[0]["step"]
                            self.assertIn(first, (0, 1) if bias == "abf" else (0,))
                            self.assertEqual([r["step"] for r in rows], list(range(int(first), 9)))
                            for row in rows:
                                self.assertAlmostEqual(row["d"], positions[int(row["step"])], delta=1e-6)

    def test_particles_at_rest_are_sampled(self):
        # Evaluations at the start and at the end of a step then have the same positions
        for platform in PLATFORMS:
            for name in ("MTS", "custom"):
                for query in (False, True):
                    with self.subTest(platform=platform, integrator=name, query=query), \
                            tempfile.TemporaryDirectory() as tmp:
                        if name == "MTS":
                            integrator = mm.MTSIntegrator(0.001, [(0, 1), (1, 2)])
                        else:
                            integrator = mm.CustomIntegrator(0.001)
                            integrator.addUpdateContextState()
                            integrator.addComputePerDof("v", "v+dt*f/m")
                            integrator.addComputePerDof("x", "x+dt*v")
                        system = mm.System()
                        system.addParticle(12)
                        system.addParticle(12)
                        prefix = Path(tmp) / "x"
                        force = ColvarsForce.fromConfigString(COLVAR.format(options="") + BIASES["histogram"],
                                                              str(prefix))
                        system.addForce(force)
                        context = mm.Context(system, integrator, mm.Platform.getPlatformByName(platform))
                        context.setPositions([mm.Vec3(0, 0, 0), mm.Vec3(1, 0, 0)])
                        for _ in range(5):
                            if query:
                                context.getState(energy=True, forces=True)
                            integrator.step(1)
                        force.finishRun(context)
                        del context
                        self.assertEqual([r["step"] for r in trajectory(prefix)], list(range(6)))

    def test_queries_do_not_change_mts_runs(self):
        for platform in PLATFORMS:
            for name in ("abf", "metadynamics", "moving restraint"):
                with self.subTest(platform=platform, bias=name):
                    results = [self.run_groups(platform, mm.MTSIntegrator(0.002, [(0, 1), (1, 2)]), 0,
                                               bias=BIASES[name], positions=[], query=query,
                                               total_force=(name == "abf"))[0]
                               for query in (False, True)]
                    self.assertEqual([r["step"] for r in results[0]], [r["step"] for r in results[1]])
                    for row, queried in zip(*results):
                        self.assertAlmostEqual(row["d"], queried["d"], delta=1e-5)


class TestFinishRun(unittest.TestCase):
    def test_final_step_and_continuation(self):
        for platform in PLATFORMS:
            for options in ("", EXTENDED):
                with self.subTest(platform=platform, extended=bool(options)), \
                        tempfile.TemporaryDirectory() as tmp:
                    prefix = Path(tmp) / "x"
                    integrator = langevin()
                    system, force, context = make_context(COLVAR.format(options=options) + ABF, prefix,
                                                          platform, integrator)
                    integrator.step(7)
                    force.finishRun(context)
                    self.assertEqual([r["step"] for r in trajectory(prefix)], list(range(8)))
                    self.assertEqual(samples(prefix), 7)
                    state = Path(f"{prefix}.colvars.state").read_text().split()
                    self.assertEqual(state[state.index("step") + 1], "7")
                    force.finishRun(context)  # Nothing more to evaluate
                    self.assertEqual(samples(prefix), 7)
                    integrator.step(5)
                    force.finishRun(context)
                    self.assertEqual(samples(prefix), 12)
                    self.assertEqual(sorted({r["step"] for r in trajectory(prefix)}), list(range(13)))
                    del context

    def test_abf_restart_counts(self):
        # The first step of a restarted run repeats the last one of the previous run: count it once
        integrators = {"Langevin": langevin, "MTS": lambda: mm.MTSIntegrator(0.001, [(0, 1), (1, 2)])}
        for platform in PLATFORMS:
            for name, integrator in integrators.items():
                for step_zero in ("off", "on"):
                    with self.subTest(platform=platform, integrator=name, stepZeroData=step_zero), \
                            tempfile.TemporaryDirectory() as tmp:
                        config = COLVAR.format(options="") + ABF.replace("outputFreq", f"stepZeroData {step_zero}\n outputFreq")
                        first, second = Path(tmp) / "a", Path(tmp) / "b"
                        for prefix, restart in ((first, None), (second, first)):
                            system, force, context = make_context(config, prefix, platform, integrator(),
                                                                  restart=restart)
                            context.getIntegrator().step(10)
                            force.finishRun(context)
                            del context
                        # All forces are in the group of Colvars, so they are known at step zero
                        extra = int(step_zero == "on")
                        self.assertEqual(samples(first), 10 + extra)
                        self.assertEqual(samples(second), 20 + extra)
                        self.assertEqual(trajectory(second)[-1]["step"], 20)


class TestNeighborListOverflow(unittest.TestCase):
    """GPU platforms repeat an evaluation when the neighbor list is too small. The forces of the first
    attempt are incomplete, and must not be used. An energy query beforehand enlarges the list."""

    SIDE = 16
    OUTPUT = "outputAppliedForce on\n outputTotalForce on"
    CONFIGS = {
        "abf": COLVAR.format(options=OUTPUT) + ABF,
        "metadynamics": COLVAR.format(options="outputAppliedForce on") + BIASES["metadynamics"],
        "extended": COLVAR.format(options=EXTENDED.replace("Damping 1", "Damping 0") + "\n outputEnergy on")
        + "harmonic { colvars d\n centers 0.5\n forceConstant 5 }\n",
        "lambda": """colvarsTrajFrequency 1
            colvar {
              name l
              outputTotalForce on
              extendedLagrangian on
              extendedMass 1000
              extendedLangevinDamping 0
              reflectingLowerBoundary on
              reflectingUpperBoundary on
              alchLambda { }
            }
            """,
    }

    def set_spacing(self, context, spacing):
        length = spacing * self.SIDE
        context.setPeriodicBoxVectors(mm.Vec3(length, 0, 0), mm.Vec3(0, length, 0), mm.Vec3(0, 0, length))
        # Slightly irregular, so that forces are not zero
        context.setPositions([mm.Vec3(*(spacing * (n + 0.5) + 0.01 * ((7 * i + 3 * j + 5 * k + 11 * n) % 13) / 13
                                        for n in (i, j, k)))
                              for i in range(self.SIDE) for j in range(self.SIDE) for k in range(self.SIDE)])

    def run_dense(self, name, platform, enlarge_first, dilute_steps, prefix):
        system = mm.System()
        system.setDefaultPeriodicBoxVectors(mm.Vec3(9.6, 0, 0), mm.Vec3(0, 9.6, 0), mm.Vec3(0, 0, 9.6))
        nonbonded = mm.CustomNonbondedForce("(1+alchLambda)*0.8*((0.2/r)^12-(0.2/r)^6)")
        nonbonded.addGlobalParameter("alchLambda", 0.5)
        nonbonded.addEnergyParameterDerivative("alchLambda")
        nonbonded.setNonbondedMethod(nonbonded.CutoffPeriodic)
        nonbonded.setCutoffDistance(1.2)
        for _ in range(self.SIDE**3):
            system.addParticle(12)
            nonbonded.addParticle([])
        system.addForce(nonbonded)
        force = ColvarsForce.fromConfigString(self.CONFIGS[name], str(prefix))
        system.addForce(force)
        integrator = mm.VerletIntegrator(0.001)
        properties = {"Precision": "double"} if platform == "CUDA" else {}
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName(platform), properties)
        if enlarge_first:
            self.set_spacing(context, 0.2)
            context.getState(energy=True)
        if dilute_steps:
            self.set_spacing(context, 0.6)
            integrator.step(dilute_steps)
        self.set_spacing(context, 0.2)
        integrator.step(5)
        force.finishRun(context)
        del context
        return trajectory(prefix), samples(prefix) if name == "abf" else None

    @unittest.skipUnless("CUDA" in PLATFORMS, "CUDA only")
    def test_overflow(self):
        for name in self.CONFIGS:
            for dilute_steps in (0, 5):
                with self.subTest(name=name, dilute_steps=dilute_steps), tempfile.TemporaryDirectory() as tmp:
                    expected, count = self.run_dense(name, "CUDA", True, dilute_steps, Path(tmp) / "a")
                    rows, other_count = self.run_dense(name, "CUDA", False, dilute_steps, Path(tmp) / "b")
                    self.assertEqual(len(rows), len(expected))
                    self.assertEqual(count, other_count)
                    for row, reference in zip(rows, expected):
                        for column, value in reference.items():
                            self.assertAlmostEqual(row[column], value, delta=1e-7 * (1 + abs(value)),
                                                   msg=f"{column} at step {reference['step']}")


if __name__ == "__main__":
    unittest.main()
