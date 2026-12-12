# -*- coding: utf-8 -*-
"""
    Cosserat class in SofaPython3.
"""

__authors__ = "adagolodjo"
__contact__ = "adagolodjo@protonmail.com"
__version__ = "1.0.0"
__copyright__ = "(c) 2021,Inria"
__date__ = "October, 26 2021"

import os
import sys

# Use the maintained cosserat package (python/cosserat), not the legacy examples/python3 copy
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))

from cosserat import addHeader, addSolverNode, CosseratBase, Parameters, BeamGeometryParameters
from cosserat.params import BeamPhysicsParametersNoInertia, SimulationParameters
from math import sqrt
from splib3.numerics import Quat
import Sofa
from math import pi

geoParams = BeamGeometryParameters(beam_length=30., nb_section=6, nb_frames=12, build_collision_model=0)
physicsParams = BeamPhysicsParametersNoInertia(beam_mass=1., young_modulus=1.0e4, poisson_ratio=0.38,
                                               beam_radius=0.5, beam_length=30)
simuParams = SimulationParameters()
Params = Parameters(beam_geo_params=geoParams, beam_physics_params=physicsParams, simu_params=simuParams)

force_null = [0., 0., 0., 0., 0., 0.]  # N

class ForceController(Sofa.Core.Controller):
    def __init__(self, *args, **kwargs):
        Sofa.Core.Controller.__init__(self, *args, **kwargs)
        # self.forceNode = kwargs['forceNode']
        self.frames = kwargs['frame_node'].FramesMO
        #self.edite_frames()
        self.edit_pos = True

    def onAnimateEndEvent(self, event):
        if self.edit_pos == True:
            self.edite_frames()
            self.edit_pos = False 
        
        

    def edite_frames(self):
        with self.frames.rest_position.writeable() as position:
            last_frame = len(position)
            print(f'===> The position : {position[last_frame-1]}')
            position[last_frame-1][1] = 2
            
                

    def compute_orthogonal_force(self):
        position = self.frames.position[self.size]  # get the last rigid of the cosserat frame
        orientation = Quat(position[3], position[4], position[5], position[6])  # get the orientation
        # Calculate the direction of the force in order to remain orthogonal to the x_axis
        # of the last frame of the beam.
        with self.forceNode.forces.writeable() as force:
            vec = orientation.rotate([0., self.forceCoeff * 5.e-2, 0.])
            # vec.normalize()
            # print(f' The new vec is : {vec}')
            for count in range(3):
                force[0][count] = vec[count]

    def rotate_force(self):
        if self.forceCoeff <= 100. * pi:
            with self.tip_controller.position.writeable() as position:
                last_frame = self.frames.position[self.size]
                vec = Quat(last_frame[3], last_frame[4], last_frame[5], last_frame[6])  # get the orientation

                vec.rotateFromEuler([self.theta, 0., 0.])  # apply rotation arround x-axis 
                vec.normalize()
                for i, v in enumerate(vec):
                    position[0][i + 3] = v

    def onKeypressedEvent(self, event):
        key = event['key']
        if key == "+":
            self.applyForce = True
        elif key == "-":
            self.applyForce = False


controller_type = 2

def createScene(root_node):
    addHeader(root_node)
    root_node.gravity = [0, 0., 0.]

    solver_node = addSolverNode(root_node, name="solver_node")

    # create cosserat Beam
    cosserat_beam = solver_node.addChild(CosseratBase(parent=solver_node, params=Params))
    cosserat_frames = cosserat_beam.cosserat_frame
    solver_node.addObject(ForceController(frame_node=cosserat_frames))

    

    # solver_node.addObject(ForceController(forceNode=const_force_node, frame_node=cosserat_frames, force_type=controller_type, tip_controller=controller_state))

    return root_node
