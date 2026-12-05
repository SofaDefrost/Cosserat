# -*- coding: utf-8 -*-
"""Shared parts of the scenes comparing the rods acting directly on frames with other formulations.

Every rod is the same cantilever falling under gravity; the rods are placed side by side along z.  Settings come from
environment variables (see the scenes), so that they also work with ``runSofa -g batch``.
"""

import math
import os
import sys

import Sofa
import SofaRuntime

# Make the maintained cosserat package win over any installed legacy duplicate.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "python"))

LENGTH = 6.0  # m
RADIUS = 0.1  # m
YOUNG_MODULUS = 1.0e5  # Pa
POISSON_RATIO = 0.4
DENSITY = 10.0  # kg/m^3
GRAVITY = 9.81  # m/s^2, along -y
SPACING = 1.0  # m, between two rods along z

DT = float(os.environ.get("ROD_DT", "0.01"))
NB_SECTIONS = int(os.environ.get("ROD_SECTIONS", "32"))
DAMPING = float(os.environ.get("ROD_DAMPING", "0.5"))  # Rayleigh mass damping
PRINT_EVERY = int(os.environ.get("ROD_PRINT_EVERY", "50"))

MATERIAL = dict(crossSectionShape="circular", radius=RADIUS, youngModulus=YOUNG_MODULUS, poissonRatio=POISSON_RATIO)

PLUGINS = [
    "Sofa.Component.AnimationLoop",
    "Sofa.Component.Constraint.Projective",
    "Sofa.Component.IntegrationScheme.Backward",
    "Sofa.Component.LinearSolver.Direct",
    "Sofa.Component.Mapping.NonLinear",
    "Sofa.Component.Mass",
    "Sofa.Component.StateContainer",
    "Sofa.Component.Topology.Container.Constant",
    "Sofa.Component.Visual",
    "Sofa.GL.Component.Rendering3D",
    "Cosserat",
]


def selected_models(default):
    """Names listed in ROD_MODELS (comma separated), among those of ``default``; all of them if it is unset."""
    wanted = [name.strip() for name in os.environ.get("ROD_MODELS", ",".join(default)).split(",") if name.strip()]
    unknown = sorted(set(wanted) - set(default))
    if unknown:
        raise ValueError(f"ROD_MODELS: unknown model(s) {unknown}, choose among {list(default)}")
    if "beamadapter" in wanted and not SofaRuntime.importPlugin("BeamAdapter"):
        print("ROD: the BeamAdapter plugin is not available, its rod is skipped")
        wanted.remove("beamadapter")
    return wanted


def create_root(root, models, extra_plugins=()):
    extra = list(extra_plugins) + (["BeamAdapter"] if "beamadapter" in models else [])
    root.addObject("RequiredPlugin", pluginName=PLUGINS + extra)
    root.addObject("VisualStyle", displayFlags="showVisualModels showBehaviorModels")
    root.gravity = [0.0, -GRAVITY, 0.0]
    root.dt = DT
    root.addObject("DefaultAnimationLoop")


def rod_node(root, name, solver="btd"):
    """Child of the root holding the solvers of one rod."""
    node = root.addChild(name)
    node.addObject("EulerImplicitIntegrationScheme", rayleighMass=DAMPING)
    if solver == "btd":
        node.addObject("BTDLinearSolver", template="BTDMatrix6d")
    else:
        node.addObject("SparseLDLSolver", template="CompressedRowSparseMatrixd")
    return node


def poses(index):
    """Rest poses of the rod number ``index``: straight along x, shifted along z."""
    return [[LENGTH * i / NB_SECTIONS, 0.0, index * SPACING, 0.0, 0.0, 0.0, 1.0] for i in range(NB_SECTIONS + 1)]


def abscissae():
    return [LENGTH * i / NB_SECTIONS for i in range(NB_SECTIONS + 1)]


def add_lumped_masses(node, frames):
    """Mass rho A h at the nodes (half at both ends), with the rotary inertia of the circular section."""
    area = math.pi * RADIUS**2
    inertia_axial, inertia_transverse = RADIUS**2 / 2.0, RADIUS**2 / 4.0  # per unit of mass
    h = LENGTH / NB_SECTIONS
    for label, indices, length in (("endMass", [0, NB_SECTIONS], 0.5 * h), ("mass", list(range(1, NB_SECTIONS)), h)):
        if indices:
            node.addChild(label).addObject(
                "UniformMass",
                template="Rigid3d",
                mstate=frames.getLinkPath(),
                indices=indices,
                vertexMass=f"{DENSITY * area * length:.17g} 1 {inertia_axial:.17g} 0 0 0 {inertia_transverse:.17g} "
                f"0 0 0 {inertia_transverse:.17g}",
            )


def add_tube(node, frames, rest_poses, colour, sides=12):
    """Coloured tube following the frames (visual only)."""
    points, indices, quads = [], [], []
    for i in range(len(rest_poses)):
        for k in range(sides):
            angle = 2.0 * math.pi * k / sides
            points.append([0.0, RADIUS * math.cos(angle), RADIUS * math.sin(angle)])  # in the frame
            indices.append(i)
    for i in range(len(rest_poses) - 1):
        for k in range(sides):
            a, b = i * sides + k, i * sides + (k + 1) % sides
            quads.append([a, b, b + sides, a + sides])
    visual = node.addChild("visual")
    model = visual.addObject("OglModel", name="surface", position=points, quads=quads, color=colour)
    visual.addObject(
        "RigidMapping",
        input=frames.getLinkPath(),
        output=model.getLinkPath(),
        rigidIndexPerPoint=indices,
        globalToLocalCoords=False,
        mapForces=False,
        mapConstraints=False,
        mapMasses=False,
    )


def add_beam_adapter_rod(root, index):
    """The same rod with BeamAdapter (Euler-Bernoulli beams, consistent mass: not the same theory)."""
    node = rod_node(root, "beamadapter")
    rest = poses(index)
    frames = node.addObject("MechanicalObject", name="frames", template="Rigid3d", position=rest)
    node.addObject("MeshTopology", lines=[[i, i + 1] for i in range(NB_SECTIONS)])
    node.addObject("FixedProjectiveConstraint", indices=[0])
    node.addObject("BeamInterpolation", radius=RADIUS, defaultYoungModulus=YOUNG_MODULUS,
                   defaultPoissonRatio=POISSON_RATIO)
    node.addObject("AdaptiveBeamForceFieldAndMass", computeMass=True, massDensity=[DENSITY] * NB_SECTIONS)
    add_tube(node, frames, rest, [0.2, 0.7, 0.3, 1.0])
    return frames


class Comparison(Sofa.Core.Controller):
    """Prints the tip deflection of every rod, and how far the ``direct`` rod is from the ``mapping`` one."""

    def __init__(self, rods, **kwargs):
        Sofa.Core.Controller.__init__(self, **kwargs)
        self.rods = rods  # name -> (index along z, MechanicalObject<Rigid3d>)
        self.step = 0
        self.largest = 0.0

    def difference(self):
        """Largest difference between the nodal positions of the mapped and direct rods, offsets removed."""
        (i, mapped), (j, direct) = self.rods["mapping"], self.rods["direct"]
        a, b = mapped.position.value, direct.position.value
        return max(
            abs((a[n][k] - (i * SPACING if k == 2 else 0.0)) - (b[n][k] - (j * SPACING if k == 2 else 0.0)))
            for n in range(len(a))
            for k in range(3)
        )

    def onAnimateEndEvent(self, event):
        self.step += 1
        compare = "mapping" in self.rods and "direct" in self.rods
        if compare:
            self.largest = max(self.largest, self.difference())
        if self.step % PRINT_EVERY:
            return
        tips = "  ".join(f"{name} y={mo.position.value[-1][1]:+.8f}" for name, (_, mo) in self.rods.items())
        gap = f"  |mapping - direct| now {self.difference():.2e}, largest {self.largest:.2e} m" if compare else ""
        print(f"ROD t={self.step * DT:6.2f}  tip: {tips}{gap}", flush=True)

    def reset(self):
        self.step, self.largest = 0, 0.0
