#!/usr/bin/env python3
"""Errors of Colvars are raised as one exception, with all messages, on return to OpenMM."""

import os
from pathlib import Path
import tempfile
import unittest

import openmm as mm
from openmm_colvars import ColvarsForce

PLATFORMS = os.environ.get("OPENMM_COLVARS_TEST_PLATFORMS", "Reference CPU").split()
NUM_ATOMS = 4


def distance(group1="atomNumbers 1", options="", component="distance"):
    return (f"colvar {{\nname d\nwidth 0.1\n{options}\n{component} {{\ngroup1 {{\n{group1}\n}}\n"
            "group2 {\natomNumbers 2\n}\n}\n}\n")


def pdb_line(index, occupancy="  1.00", beta="  1.00", x="   1.000"):
    return f"ATOM  {index:5d}  C   ALA A   1    {x}   2.000   3.000{occupancy}{beta}"


class TestErrors(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.directory = Path(directory.name)
        self.prefix = str(self.directory / "out")

    def context(self, config, platform="Reference"):
        system = mm.System()
        for _ in range(NUM_ATOMS):
            system.addParticle(12.0)
        self.force = ColvarsForce.fromConfigString("colvarsTrajFrequency 1\n" + config, self.prefix)
        system.addForce(self.force)
        context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName(platform))
        context.setPositions([(0.3 * i, 0.1 * i * i, 0) for i in range(NUM_ATOMS)])
        return context

    def error_of(self, function, *arguments):
        with self.assertRaises(mm.OpenMMException) as caught:
            function(*arguments)
        return str(caught.exception)

    def test_configuration_errors(self):
        harmonic = "harmonic {\ncolvars d\nforceConstant 1\n%s\n}\n"
        cases = [
            ("atom number too large", distance("atomNumbers 99"), "invalid atom number specified, 99"),
            ("atom number 0", distance("atomNumbers 0"), "invalid atom number specified, 0"),
            ("first atoms valid", distance("atomNumbers 1 3 99 4"), "invalid atom number specified, 99"),
            ("atom range", distance("atomNumbersRange 3-9"), "invalid atom number specified, 5"),
            ("empty group", distance(""), "no atoms defined for atom group"),
            ("unknown keyword", distance(options="noSuchKeyword 1"), "nosuchkeyword"),
            ("unknown component", distance(component="noSuchComponent"), "no valid components were provided"),
            ("bias without variable", harmonic % "centers 1", "cannot find a colvar named \"d\""),
            ("missing centers", distance() + harmonic % "", "must define the initial centers"),
            ("missing index file", "indexFile missing.ndx\n", "missing.ndx"),
            ("missing PDB file", distance("atomsFile missing.pdb\natomsCol B"), "missing.pdb"),
            ("unbalanced braces", "colvar {\nname d\n", "unmatched curly braces"),
        ]
        for name, config, message in cases:
            with self.subTest(name):
                error = self.error_of(self.context, config)
                self.assertIn("Colvars-OpenMM: ", error)
                self.assertIn(message, error)
                lines = [line for line in error.splitlines() if message in line]
                self.assertEqual(len(lines), len(set(lines)), error)
        # The library is still usable
        self.context(distance()).getState(energy=True)

    def test_pdb_errors(self):
        path = self.directory / "atoms.pdb"
        select = distance(f"atomsFile {path}\natomsCol %s")
        fit = distance(f"atomNumbers 1 3 4\nrotateToReference on\ncenterToReference on\nrefPositionsFile {path}")
        good = [pdb_line(i + 1) for i in range(NUM_ATOMS)]
        cases = [
            ("short line", select % "B", good[:2] + [good[2][:58]], "cannot read field B of atom number 3"),
            ("not a number", select % "O", good[:1] + [pdb_line(2, occupancy="  abc ")],
             "cannot read field O of atom number 2"),
            ("invalid field", select % "Q", good, "O, B, X, Y or Z"),
            ("too many atoms", select % "B", good + [pdb_line(5)], "outside the OpenMM System"),
            ("invalid position", fit, good[:2] + [pdb_line(3, x="   1.0x0")] + good[3:], "cannot read atom number 3"),
            ("missing atom", fit, good[:3], "does not contain requested atom number 4"),
        ]
        for name, config, lines, message in cases:
            with self.subTest(name):
                path.write_text("\n".join(lines) + "\n")
                self.assertIn(message, self.error_of(self.context, config))
        path.write_text("\n".join(good) + "\n")
        self.context(select % "B").getState(energy=True)

    def test_error_during_run(self):
        """An error in a step is raised again by later evaluations, without repeating its message"""
        config = distance(options="scriptedFunction noSuchFunction") + "harmonic {\ncolvars d\ncenters 1\n}\n"
        for platform in PLATFORMS:
            with self.subTest(platform):
                context = self.context(config, platform)
                message = "scripted Colvars functions are not supported"
                errors = [self.error_of(context.getIntegrator().step, 1),
                          self.error_of(lambda: context.getState(energy=True)),
                          self.error_of(self.force.finishRun, context)]
                for error in errors:
                    self.assertEqual(error.count(message), 1, error)
                self.assertFalse(Path(self.prefix + ".colvars.state").exists())
                del context


if __name__ == "__main__":
    unittest.main()
