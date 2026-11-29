#!/usr/bin/env python3
"""
Regression test: with ``useInertiaParams=True`` the Vec6d specialisations of BeamHookeLawForceField and
HookeSeratPCSForceField must build the section stiffness from the registered ``GI``, ``EI``, ``EA`` and
``GA`` data, like the Vec3d specialisations do.

Before the fix the Vec6d ``reinit()`` read ``d_EIy`` / ``d_EIz``, which are declared but never registered
(they stay at 0), so K[1][1] = K[2][2] = 0: a Vec6d beam had no bending stiffness at all.

The force is read after one explicit Euler step: f_i = -K (x_i - x0_i) length_i, with the strain ordered
[torsion, bending y, bending z, extension, shear y, shear z].

Run it with the Python that SOFA is built against, with the SofaPython3 modules on the path:

    SOFA_ROOT=<sofa build> PYTHONPATH=<sofa build>/lib/python3/site-packages python3 test_beam_hooke_inertia_params.py

``COSSERAT_PLUGIN`` (default ``Cosserat``) can be the full path of a libCosserat to test.
"""
import os
import unittest

try:
    import Sofa
    import Sofa.Core
    import Sofa.Simulation
    SOFA_AVAILABLE = True
except ImportError as error:                                    # the test is skipped without SofaPython3
    print(f"Warning: could not import SOFA modules: {error}")
    SOFA_AVAILABLE = False

SECTIONS = 3
SECTION_LENGTH = 0.5
STRAIN = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06]          # torsion, bending y, bending z, extension, shear y, shear z
GI, EI, EA, GA = 11.0, 13.0, 17.0, 19.0                # all different: a swapped or missing entry shows up


def force_after_one_step(forcefield, template, **options):
    """Force on every section of a beam started at STRAIN (truncated to the size of the template)."""
    strain = STRAIN[:3] if template == "Vec3d" else STRAIN
    root = Sofa.Core.Node("root")
    root.addObject("RequiredPlugin", name="cosserat", pluginName=os.environ.get("COSSERAT_PLUGIN", "Cosserat"))
    root.addObject("RequiredPlugin", name="state", pluginName="Sofa.Component.StateContainer")
    root.addObject("RequiredPlugin", name="mass", pluginName="Sofa.Component.Mass")
    root.addObject("RequiredPlugin", name="scheme", pluginName="Sofa.Component.IntegrationScheme.Forward")
    root.addObject("DefaultAnimationLoop")
    root.gravity = [0.0, 0.0, 0.0]
    root.dt = 1e-3

    beam = root.addChild("beam")
    beam.addObject("EulerExplicitIntegrationScheme", name="scheme")
    # the force is -K (x - x0) length: x0 is the rest position, which defaults to the initial position
    state = beam.addObject("MechanicalObject", template=template, name="strain", position=[strain] * SECTIONS,
                           rest_position=[[0.0] * len(strain)] * SECTIONS)
    beam.addObject("UniformMass", totalMass=1.0)
    beam.addObject(forcefield, name="hooke", length=[SECTION_LENGTH] * SECTIONS, **options)

    Sofa.Simulation.init(root)
    Sofa.Simulation.animate(root, root.dt.value)
    return [list(f) for f in state.force.value]


def expected_force(stiffness):
    return [-k * s * SECTION_LENGTH for k, s in zip(stiffness, STRAIN)]


@unittest.skipUnless(SOFA_AVAILABLE, "SofaPython3 is not available")
class TestBeamHookeInertiaParams(unittest.TestCase):
    FORCEFIELDS = ("BeamHookeLawForceField", "HookeSeratPCSForceField")

    def check_force(self, forcefield, template, stiffness, **options):
        forces = force_after_one_step(forcefield, template, **options)
        self.assertEqual(len(forces), SECTIONS)
        for force in forces:
            for component, (got, want) in enumerate(zip(force, expected_force(stiffness))):
                self.assertAlmostEqual(got, want, places=9, msg=f"{forcefield}<{template}> component {component}")

    def test_vec6_inertia_params_give_bending_stiffness(self):
        for forcefield in self.FORCEFIELDS:
            with self.subTest(forcefield=forcefield):
                self.check_force(forcefield, "Vec6d", [GI, EI, EI, EA, GA, GA],
                                 useInertiaParams=True, GI=GI, GA=GA, EI=EI, EA=EA)

    def test_vec3_inertia_params_are_unchanged(self):
        # Vec3 strain is [torsion, bending y, bending z]: the reference the Vec6d path has to agree with
        for forcefield in self.FORCEFIELDS:
            with self.subTest(forcefield=forcefield):
                forces = force_after_one_step(forcefield, "Vec3d", useInertiaParams=True, GI=GI, GA=GA, EI=EI, EA=EA)
                for force in forces:
                    for got, want in zip(force, [-GI * 0.01 * SECTION_LENGTH, -EI * 0.02 * SECTION_LENGTH,
                                                 -EI * 0.03 * SECTION_LENGTH]):
                        self.assertAlmostEqual(got, want, places=9)

    def test_vec6_material_parameters_are_unchanged(self):
        # without inertia parameters: K = diag(G J, E Iy, E Iz, E A, G A, G A) from E, nu and the radius
        E, nu, radius = 1.0e3, 0.3, 0.1
        G = E / (2.0 * (1.0 + nu))
        import math
        area, inertia, polar = math.pi * radius ** 2, math.pi * radius ** 4 / 4.0, math.pi * radius ** 4 / 2.0
        for forcefield in self.FORCEFIELDS:
            with self.subTest(forcefield=forcefield):
                self.check_force(forcefield, "Vec6d", [G * polar, E * inertia, E * inertia, E * area, G * area, G * area],
                                 crossSectionShape="circular", radius=radius, youngModulus=E, poissonRatio=nu)


if __name__ == "__main__":
    unittest.main()
