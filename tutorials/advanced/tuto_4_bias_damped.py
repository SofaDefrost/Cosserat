# -*- coding: utf-8 -*-
"""
    tuto_4 with the inertial bias force, and the Rayleigh damping that keeps it stable.

    The CosseratBase prefab adds CosseratBiasForceField: the force -M (Jdot qdot) that the
    strain formulation needs for correct dynamics. This force is evaluated explicitly in
    velocity. tuto_4 has no damping at all and, with it, diverges at its time step of 0.01 s
    (NaN after about 26 s of simulated time), so tuto_4 switches it off.

    This scene differs from tuto_4 in two ways:
      - the bias force is switched back on;
      - the implicit solver is damped. The damping also changes the motion, which dies out
        instead of going on.
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tuto_4  # noqa: E402

RAYLEIGH_MASS = 0.1
RAYLEIGH_STIFFNESS = 0.2


def _find_by_class(node, matches):
    """Objects of the node and its descendants whose class name satisfies matches, once each."""
    found = {obj.getPathName(): obj for obj in node.objects if matches(obj.getClassName())}
    for child in node.children:
        found.update({obj.getPathName(): obj for obj in _find_by_class(child, matches)})
    return list(found.values())


def _only(objects, what):
    if len(objects) != 1:
        raise RuntimeError(f"expected one {what} in solver_node, found {len(objects)}")
    return objects[0]


def createScene(root_node):
    tuto_4.createScene(root_node)
    solver_node = root_node.getChild("solver_node")

    bias = _only(_find_by_class(solver_node, lambda name: name == "CosseratBiasForceField"),
                 "CosseratBiasForceField")
    bias.scale.value = 1.0

    solver = _only(_find_by_class(solver_node, lambda name: "Euler" in name), "implicit Euler solver")
    solver.rayleighMass.value = RAYLEIGH_MASS
    solver.rayleighStiffness.value = RAYLEIGH_STIFFNESS

    return root_node
