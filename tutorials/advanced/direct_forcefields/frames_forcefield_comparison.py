# -*- coding: utf-8 -*-
"""Constant strain rod: mapped formulation against CosseratFramesForceField (and BeamAdapter).

Three cantilevers fall side by side under gravity:

    blue    "mapping"      Rigid3 frames, Frames2StrainCosseratMapping, BeamHookeLawForceField on the strains
    orange  "direct"       the same frames with CosseratFramesForceField, no mapping
    green   "beamadapter"  BeamAdapter, if the plugin is available (another beam theory and mass matrix)

"mapping" and "direct" are the same discrete model: they must stay equal up to rounding.

    runSofa frames_forcefield_comparison.py
    runSofa -g batch -n 500 frames_forcefield_comparison.py          prints the tips and the difference

Environment variables: ROD_SECTIONS (32), ROD_DT (0.01), ROD_DAMPING (0.5), ROD_PRINT_EVERY (50 steps),
ROD_MODELS ("mapping,direct,beamadapter").  To time one formulation, keep it alone, for instance
ROD_MODELS=direct ROD_SECTIONS=256 ROD_PRINT_EVERY=100000, and read the duration printed by the batch mode.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import comparison_common as common  # noqa: E402

MODELS = ("mapping", "direct", "beamadapter")


def add_mapped_rod(root, index):
    node = common.rod_node(root, "mapping")
    rest = common.poses(index)
    frames = node.addObject("MechanicalObject", name="frames", template="Rigid3d", position=rest)
    node.addObject("FixedProjectiveConstraint", indices=[0])
    common.add_lumped_masses(node, frames)

    strain_node = node.addChild("strain")
    straight = [[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]] * common.NB_SECTIONS  # [kappa ; nu]
    strain = strain_node.addObject("MechanicalObject", name="state", template="Vec6d", position=straight,
                                   rest_position=straight)
    sections = [common.LENGTH / common.NB_SECTIONS] * common.NB_SECTIONS
    strain_node.addObject("BeamHookeLawForceField", length=sections, **common.MATERIAL)
    strain_node.addObject("Frames2StrainCosseratMapping", input=frames.getLinkPath(), output=strain.getLinkPath(),
                          curv_abs_input=common.abscissae(), curv_abs_output=common.abscissae(),
                          radius=common.RADIUS)
    common.add_tube(node, frames, rest, [0.2, 0.4, 0.9, 1.0])
    return frames


def add_direct_rod(root, index):
    node = common.rod_node(root, "direct")
    rest = common.poses(index)
    frames = node.addObject("MechanicalObject", name="frames", template="Rigid3d", position=rest)
    node.addObject("FixedProjectiveConstraint", indices=[0])
    common.add_lumped_masses(node, frames)
    node.addObject("CosseratFramesForceField", name="elastic",
                   length=[common.LENGTH / common.NB_SECTIONS] * common.NB_SECTIONS,
                   restStrain=[[0.0, 0.0, 0.0, 1.0, 0.0, 0.0]], **common.MATERIAL)
    common.add_tube(node, frames, rest, [0.95, 0.5, 0.1, 1.0])
    return frames


def createScene(root):
    models = common.selected_models(MODELS)
    common.create_root(root, models)
    builders = {"mapping": add_mapped_rod, "direct": add_direct_rod, "beamadapter": common.add_beam_adapter_rod}
    rods = {name: (index, builders[name](root, index)) for index, name in enumerate(models)}
    root.addObject(common.Comparison(rods, name="comparison"))
    return root
