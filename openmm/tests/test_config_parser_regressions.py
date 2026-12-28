"""Regressions for the OpenMM geometrical-eABF configuration heuristic."""

import os
from pathlib import Path
import tempfile
import unittest

import openmm as mm
from openmm_colvars import ColvarsForce


PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference CPU").split()


def colvar(name, extended, mixed_case=False):
    keyword = "CoLvAr" if mixed_case else "colvar"
    name_keyword = "NaMe" if mixed_case else "name"
    extended_keyword = "ExTeNdEdLaGrAnGiAn" if mixed_case else "extendedLagrangian"
    distance_keyword = "DiStAnCe" if mixed_case else "distance"
    lines = [f"{keyword} {{"]
    if name is not None:
        lines.append(f"  {name_keyword} {name}")
    lines += [
        "  width 0.1",
        "  lowerBoundary 0.0",
        "  upperBoundary 3.0",
    ]
    if extended:
        lines += [
            f"  {extended_keyword} on",
            "  extendedFluctuation 0.02",
            "  extendedTimeConstant 100",
            "  extendedLangevinDamping 0",
        ]
    lines += [
        f"  {distance_keyword} {{",
        "    group1 { atomNumbers 1 }",
        "    group2 { atomNumbers 2 }",
        "  }",
        "}",
    ]
    return "\n".join(lines) + "\n"


def abf(name, mixed_case=False):
    keyword = "AbF" if mixed_case else "abf"
    colvars_keyword = "CoLvArS" if mixed_case else "colvars"
    step_keyword = "StEpZeRoDaTa" if mixed_case else "stepZeroData"
    return (f"{keyword} {{\n  {colvars_keyword} {name}\n  fullSamples 2\n"
            f"  {step_keyword} on\n  outputFreq 1\n  applyBias off\n}}\n")


def sample_count(config, platform):
    with tempfile.TemporaryDirectory() as directory:
        prefix = Path(directory) / "x"
        system = mm.System()
        system.addParticle(12.0)
        system.addParticle(12.0)
        external = mm.CustomExternalForce("0.1*x")
        external.addParticle(0)
        external.addParticle(1)
        system.addForce(external)
        force = ColvarsForce.fromConfigString("colvarsTrajFrequency 1\n" + config, str(prefix))
        force.setTargetTemperature(300.0)
        force.setRandomSeed(1)
        system.addForce(force)
        integrator = mm.VerletIntegrator(0.001)
        properties = {"Threads": "1"} if platform == "CPU" else {
            "Precision": "double"
        } if platform == "CUDA" else {}
        context = mm.Context(system, integrator, mm.Platform.getPlatformByName(platform), properties)
        context.setPositions([mm.Vec3(0, 0, 0), mm.Vec3(1, 0, 0)])
        integrator.step(1)
        force.finishRun(context)
        del context
        lines = [line for line in Path(f"{prefix}.count").read_text().splitlines()
                 if line.strip() and not line.startswith("#")]
        return sum(float(line.split()[1]) for line in lines)


class TestConfigParserRegressions(unittest.TestCase):
    def test_unnamed_colvar_uses_the_core_default_name(self):
        named = colvar("d", True) + abf("d")
        unnamed = colvar(None, True) + abf("colvar1")
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                expected = sample_count(named, platform)
                self.assertGreater(expected, 0.0)
                self.assertEqual(sample_count(unnamed, platform), expected)

    def test_unnamed_colvar_after_a_named_block(self):
        explicit = colvar("first", False) + colvar("colvar2", True) + abf("colvar2")
        unnamed = colvar("first", False) + colvar(None, True) + abf("colvar2")
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                expected = sample_count(explicit, platform)
                self.assertGreater(expected, 0.0)
                self.assertEqual(sample_count(unnamed, platform), expected)

    def test_case_distinct_colvar_names_remain_distinct(self):
        distinct = colvar("X", True) + colvar("x", False) + abf("x")
        control = colvar("X", True) + colvar("y", False) + abf("y")
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                expected = sample_count(control, platform)
                self.assertGreater(expected, 0.0)
                self.assertEqual(sample_count(distinct, platform), expected)

    def test_mixed_case_keywords_keep_existing_behavior(self):
        named = colvar("d", True) + abf("d")
        mixed_named = colvar("d", True, True) + abf("d", True)
        unnamed = colvar(None, True) + abf("colvar1")
        mixed_unnamed = colvar(None, True, True) + abf("colvar1", True)
        for platform in PLATFORMS:
            with self.subTest(platform=platform):
                expected = sample_count(named, platform)
                self.assertEqual(sample_count(mixed_named, platform), expected)
                self.assertEqual(sample_count(unnamed, platform), expected)
                self.assertEqual(sample_count(mixed_unnamed, platform), expected)


if __name__ == "__main__":
    unittest.main()
