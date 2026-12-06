# -*- coding: utf-8 -*-
"""Linear Strain Element rod: mapped formulation against LinearStrainElementForceField (and BeamAdapter).

Three cantilevers fall side by side under gravity:

    blue    "mapping"      frames and strain slopes as unknowns, LinearStrainElementMapping and two Hooke laws
    orange  "direct"       frames only, LinearStrainElementForceField (slopes condensed element by element)
    green   "beamadapter"  BeamAdapter, if the plugin is available (another beam theory and mass matrix)

With EulerImplicitIntegrationScheme, "mapping" and "direct" must stay equal up to rounding.

    runSofa linear_strain_forcefield_comparison.py
    runSofa -g batch -n 500 linear_strain_forcefield_comparison.py    prints the tips and the difference

Environment variables: ROD_SECTIONS (32), ROD_DT (0.01), ROD_DAMPING (0.5), ROD_PRINT_EVERY (50 steps),
ROD_MODELS ("mapping,direct,beamadapter"), see frames_forcefield_comparison.py.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import comparison_common as common  # noqa: E402  (adds the cosserat package to the path)
from cosserat.linear_strain import add_linear_strain_rod  # noqa: E402

MODELS = ("mapping", "direct", "beamadapter")


def elements():
    return [[i, i + 1] for i in range(common.NB_SECTIONS)]


def add_mapped_rod(root, index):
    node = common.rod_node(root, "mapping", solver="ldl")  # the slopes break the block tridiagonal structure
    rest = common.poses(index)
    rod = add_linear_strain_rod(node, rest, elements(), young_modulus=common.YOUNG_MODULUS,
                                poisson_ratio=common.POISSON_RATIO, radius=common.RADIUS,
                                lengths=[common.LENGTH / common.NB_SECTIONS] * common.NB_SECTIONS)
    rod.node.addObject("FixedProjectiveConstraint", indices=[0])
    common.add_lumped_masses(rod.node, rod.nodes_mo)
    common.add_tube(rod.node, rod.nodes_mo, rest, [0.2, 0.4, 0.9, 1.0])
    return rod.nodes_mo


def add_direct_rod(root, index):
    node = common.rod_node(root, "direct")
    rest = common.poses(index)
    frames = node.addObject("MechanicalObject", name="frames", template="Rigid3d", position=rest)
    node.addObject("FixedProjectiveConstraint", indices=[0])
    common.add_lumped_masses(node, frames)
    node.addObject("LinearStrainElementForceField", name="elastic", elements=elements(),
                   length=[common.LENGTH / common.NB_SECTIONS] * common.NB_SECTIONS, **common.MATERIAL)
    common.add_tube(node, frames, rest, [0.95, 0.5, 0.1, 1.0])
    return frames


def createScene(root):
    models = common.selected_models(MODELS)
    common.create_root(root, models, extra_plugins=["Sofa.Component.Mapping.Linear"])
    builders = {"mapping": add_mapped_rod, "direct": add_direct_rod, "beamadapter": common.add_beam_adapter_rod}
    rods = {name: (index, builders[name](root, index)) for index, name in enumerate(models)}
    root.addObject(common.Comparison(rods, name="comparison"))
    return root
