# -*- coding: utf-8 -*-
"""
Uniform-section Cosserat rod prefab for SofaPython3.
"""

import Sofa
from numpy import array

from useful.geometry import CosseratGeometry, generate_edge_list
from useful.params import Parameters
from useful.utils import addEdgeCollision, addPointsCollision


class CosseratBase(Sofa.Prefab):
    prefabParameters = [
        {"name": "name", "type": "string", "help": "Node name",
         "default": "Cosserat"},
        {"name": "translation", "type": "Vec3d",
         "help": "Cosserat base translation",
         "default": array([0.0, 0.0, 0.0])},
        {"name": "rotation", "type": "Vec3d",
         "help": "Cosserat base rotation",
         "default": array([0.0, 0.0, 0.0])},
        {"name": "attachingToLink", "type": "string",
         "help": "Add a RestShapeSpringsForceField on the base",
         "default": "1"},
        {"name": "showObject", "type": "string",
         "help": "Draw base frame",
         "default": "0"},
    ]

    def __init__(self, *args, **kwargs):
        Sofa.Prefab.__init__(self, *args, **kwargs)
        self.params = kwargs.get("params", Parameters())
        beam_physics = self.params.beamPhysicsParams
        beam_geometry = self.params.beamGeoParams

        self.parent = kwargs.get("parent")
        self.beamMass = beam_physics.beamMass
        self.useInertiaParams = beam_physics.useInertia
        self.radius = beam_physics.beamRadius

        self.rigidBaseNode = self._addRigidBaseNode()

        cosserat_geometry = CosseratGeometry(beam_geometry)
        self.frames3D = cosserat_geometry.cable_positionF

        self.cosseratCoordinateNode = self._addCosseratCoordinate(
            cosserat_geometry.bendingState,
            cosserat_geometry.sectionsLengthList)
        self.cosseratFrame = self._addCosseratFrame(
            cosserat_geometry.framesF,
            cosserat_geometry.curv_abs_inputS,
            cosserat_geometry.curv_abs_outputF)

    def init(self):
        pass

    def addCollisionModel(self, stride=1, radius=None, group="2"):
        edges = generate_edge_list(self.frames3D)
        collision_radius = self.radius if radius is None else radius
        return addEdgeCollision(self.cosseratFrame, self.frames3D, edges,
                                stride=stride, radius=collision_radius,
                                group=group)

    def _addPointCollisionModel(self, nodeName="CollisionPoints"):
        edges = generate_edge_list(self.frames3D)
        return addPointsCollision(self.cosseratFrame, self.frames3D, edges,
                                  nodeName)

    def _addSlidingPoints(self):
        sliding_point = self.cosseratFrame.addChild("slidingPoint")
        sliding_point.addObject("MechanicalObject", name="slidingPointMO",
                                position=self.frames3D,
                                showObject="0", showIndices="0")
        sliding_point.addObject("IdentityMapping")
        return sliding_point

    def _addRigidBaseNode(self):
        rigid_base = self.addChild("rigidBase")
        ix, iy, iz = self.params.beamGeoParams.init_pos
        qx, qy, qz, qw = self.params.beamGeoParams.init_rot
        positions = [[ix, iy, iz, qx, qy, qz, qw]]

        rigid_base_mo = rigid_base.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="RigidBaseMO",
            showObjectScale=0.2,
            position=positions)
        rigid_base_mo.showObject.setParent(self.showObject)

        if int(self.attachingToLink.value):
            rigid_base.addObject(
                "RestShapeSpringsForceField",
                name="spring",
                stiffness=1e8,
                angularStiffness=1e8,
                external_points=0,
                mstate="@RigidBaseMO",
                points=0,
                template="Rigid3d")
        return rigid_base

    def _addCosseratCoordinate(self, bendingStates, listOfSectionsLength):
        coord = self.addChild("cosseratCoordinate")
        coord.addObject("MechanicalObject", template="Vec3d",
                        name="cosseratCoordinateMO",
                        position=bendingStates,
                        showIndices=0)

        phy = self.params.beamPhysicsParams
        common_kwargs = dict(
            crossSectionShape=phy.beamShape,
            length=listOfSectionsLength,
            radius=self.radius,
            innerRadius=phy.innerRadius,
            rayleighStiffness=self.params.simuParams.rayleighStiffness,
            lengthY=phy.length_Y,
            lengthZ=phy.length_Z)

        if not self.useInertiaParams:
            coord.addObject("BeamHookeLawForceField",
                            **common_kwargs,
                            youngModulus=phy.youngModulus,
                            poissonRatio=phy.poissonRatio)
        else:
            coord.addObject("BeamHookeLawForceField",
                            **common_kwargs,
                            useInertiaParams=True,
                            GI=phy.GI, GA=phy.GA,
                            EI=phy.EI, EA=phy.EA)
        return coord

    def _addCosseratFrame(self, framesF, curv_abs_inputS, curv_abs_outputF):
        frame_node = self.rigidBaseNode.addChild("cosseratInSofaFrameNode")
        self.cosseratCoordinateNode.addChild(frame_node)

        frames_mo = frame_node.addObject(
            "MechanicalObject",
            template="Rigid3d",
            name="FramesMO",
            position=framesF,
            showIndices=self.params.beamGeoParams.show_frames_indices,
            showObject=self.params.beamGeoParams.show_frames_object,
            showObjectScale=1.8)

        frame_node.addObject("UniformMass", totalMass=self.beamMass,
                             showAxisSizeFactor="0")
        frame_node.addObject(
            "DiscreteCosseratMapping",
            curv_abs_input=curv_abs_inputS,
            curv_abs_output=curv_abs_outputF,
            name="cosseratMapping",
            input1=self.cosseratCoordinateNode.cosseratCoordinateMO.getLinkPath(),
            input2=self.rigidBaseNode.RigidBaseMO.getLinkPath(),
            output=frames_mo.getLinkPath(),
            debug=0,
            radius=self.radius)
        return frame_node
