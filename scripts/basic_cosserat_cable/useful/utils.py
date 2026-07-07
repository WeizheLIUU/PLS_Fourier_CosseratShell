def addEdgeCollision(parentNode, position3D, edges,
                     nodeName="collisInstrumentCombined",
                     stride=1, radius=0.5, group="2"):
    node = parentNode.addChild(nodeName)
    node.addObject("EdgeSetTopologyContainer", name="collisEdgeSet",
                   position=position3D, edges=edges)
    node.addObject("EdgeSetTopologyModifier", name="collisEdgeModifier")
    node.addObject("MechanicalObject", name="CollisionDOFs")
    node.addObject("IdentityMapping", name="mapping")

    stride = max(1, int(stride))
    if stride == 1:
        node.addObject("SphereCollisionModel", group=str(group),
                       radius=float(radius))
        return node

    pos_list = position3D.tolist() if hasattr(position3D, "tolist") else list(position3D)
    sparse_idx = list(range(0, len(pos_list), stride))
    sparse = node.addChild("sparseSpheres")
    sparse.addObject("MechanicalObject", name="SparseDOFs")
    sparse.addObject("SubsetMapping",
                     input="@../CollisionDOFs",
                     output="@SparseDOFs",
                     indices=sparse_idx)
    sparse.addObject("SphereCollisionModel", group=str(group),
                     radius=float(radius))
    return node


def addPointsCollision(parentNode, position3D, edges, nodeName):
    node = parentNode.addChild(nodeName)
    node.addObject("EdgeSetTopologyContainer", name="beamContainer",
                   position=position3D, edges=edges)
    node.addObject("EdgeSetTopologyModifier", name="beamModifier")
    node.addObject("MechanicalObject", name="collisionStats",
                   showObject=False, showIndices=False)
    node.addObject("PointCollisionModel", name="beamColMod", group="2")
    node.addObject("RigidMapping", name="beamMapping")
    return node
