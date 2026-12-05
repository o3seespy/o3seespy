from o3seespy.command.element.base_element import ElementBase


class BeamColumnJoint(ElementBase):
    """
    The BeamColumnJoint Element Class
    
    This command is used to construct a two-dimensional beam-column-joint element object. The element may be used with
    both two-dimensional and three-dimensional structures; however, load is transferred only in the plane of the
    element.

    
    """
    op_type = 'beamColumnJoint'

    def __init__(self, osi, ele_nodes, mat1, mat2, mat3, mat4, mat5, mat6, mat7, mat8, mat9, mat10, mat11, mat12, mat13, ele_height_fac=1.0, ele_width_fac=1.0):
        """
        Initial method for BeamColumnJoint

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of four element nodes
        mat1: obj
            Uniaxial material object for left bar-slip spring at node 1
        mat2: obj
            Uniaxial material object for right bar-slip spring at node 1
        mat3: obj
            Uniaxial material object for interface-shear spring at node 1
        mat4: obj
            Uniaxial material object for lower bar-slip spring at node 2
        mat5: obj
            Uniaxial material object for upper bar-slip spring at node 2
        mat6: obj
            Uniaxial material object for interface-shear spring at node 2
        mat7: obj
            Uniaxial material object for left bar-slip spring at node 3
        mat8: obj
            Uniaxial material object for right bar-slip spring at node 3
        mat9: obj
            Uniaxial material object for interface-shear spring at node 3
        mat10: obj
            Uniaxial material object for lower bar-slip spring at node 4
        mat11: obj
            Uniaxial material object for upper bar-slip spring at node 4
        mat12: obj
            Uniaxial material object for interface-shear spring at node 4
        mat13: obj
            Uniaxial material object for shear-panel
        ele_height_fac: float, optional
            Floating point value (as a ratio to the total height of the element) to be considered for determination of
            the distance in between the tension-compression couples (optional, default: 1.0)
        ele_width_fac: float, optional
            Floating point value (as a ratio to the total width of the element) to be considered for determination of
            the distance in between the tension-compression couples (optional, default: 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None) for x in range(13)]
        >>> o3.element.BeamColumnJoint(osi, ele_nodes, *mats, ele_height_fac=1.0, ele_width_fac=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat1 = mat1
        self.mat2 = mat2
        self.mat3 = mat3
        self.mat4 = mat4
        self.mat5 = mat5
        self.mat6 = mat6
        self.mat7 = mat7
        self.mat8 = mat8
        self.mat9 = mat9
        self.mat10 = mat10
        self.mat11 = mat11
        self.mat12 = mat12
        self.mat13 = mat13
        self.ele_height_fac = float(ele_height_fac)
        self.ele_width_fac = float(ele_width_fac)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat1.tag, self.mat2.tag, self.mat3.tag, self.mat4.tag, self.mat5.tag, self.mat6.tag, self.mat7.tag, self.mat8.tag, self.mat9.tag, self.mat10.tag, self.mat11.tag, self.mat12.tag, self.mat13.tag, self.ele_height_fac, self.ele_width_fac]
        self.to_process(osi)


class ElasticTubularJoint(ElementBase):
    """
    The ElasticTubularJoint Element Class
    
    This command is used to construct an ElasticTubularJoint element object, which models joint flexibility of tubular
    joints in two dimensional analysis of any structure having tubular joints.

    
    """
    op_type = 'ElasticTubularJoint'

    def __init__(self, osi, ele_nodes, brace_diameter, brace_angle, big_e, chord_diameter, chord_thickness, chord_angle):
        """
        Initial method for ElasticTubularJoint

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        brace_diameter: float
            Outer diameter of brace
        brace_angle: float
            Angle between brace and chord axis 0 < brace_angle < 90
        big_e: float
            Young's modulus
        chord_diameter: float
            Outer diameter of chord
        chord_thickness: float
            Thickness of chord
        chord_angle: float
            Angle between chord axis and global x-axis 0 < chord_angle < 180

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.ElasticTubularJoint(osi, ele_nodes=ele_nodes, brace__diameter=1.0, brace__angle=1.0, big_e=1.0, chord__diameter=1.0, chord__thickness=1.0, chord__angle=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.brace_diameter = float(brace_diameter)
        self.brace_angle = float(brace_angle)
        self.big_e = float(big_e)
        self.chord_diameter = float(chord_diameter)
        self.chord_thickness = float(chord_thickness)
        self.chord_angle = float(chord_angle)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.brace_diameter, self.brace_angle, self.big_e, self.chord_diameter, self.chord_thickness, self.chord_angle]
        self.to_process(osi)


class Joint2D(ElementBase):
    """
    The Joint2D Element Class

    This command is used to construct a two-dimensional beam-column-joint element object. The two dimensional
    beam-column joint is idealized as a parallelogram shaped shear panel with adjacent elements connected to its
    mid-points. The midpoints of the parallelogram are referred to as external nodes. These nodes are the only
    analysis components that connect the joint element to the surrounding structure.

    Requires ndm=2 and ndf=3.
    """
    op_type = 'Joint2D'

    def __init__(self, osi, ele_nodes, mat_c, lrg_dsp=0, mat1=None, mat2=None, mat3=None, mat4=None, dmg=None):
        """
        Initial method for Joint2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of five element nodes = ``[nd1,nd2,nd3,nd4,ndc]``. ``ndc`` is the central node of beam-column joint.
            (the object ``ndc`` is used to generate the internal node, thus, the node should not exist in the domain or
            be used by any other node, create it with ``build=0``). The mid-points of nd1-nd3 and nd2-nd4 must coincide.
        mat_c: obj
            Uniaxial material object for rotational spring of the central node that describes shear panel behavior
        lrg_dsp: int, optional
            An integer indicating the flag for considering large deformations: * ``0`` - for small deformations and
            constant geometry * ``1`` - for large deformations and time varying geometry * ``2`` - for large deformations
            ,time varying geometry and length correction
        mat1: obj, optional
            Uniaxial material object for interface rotational spring at node 1. None indicates that a beam-column
            element is rigidly framed to the joint (if any of ``mat1`` to ``mat4`` is given then the others default
            to rigid).
        mat2: obj, optional
            Uniaxial material object for interface rotational spring at node 2.
        mat3: obj, optional
            Uniaxial material object for interface rotational spring at node 3.
        mat4: obj, optional
            Uniaxial material object for interface rotational spring at node 4.
        dmg: list, optional
            Damage model objects (or integer tags), only the central panel damage model if no interface springs are
            given, otherwise ``[dmg1, dmg2, dmg3, dmg4, dmg_c]``

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0.5], [0.5, 0], [1, 0.5], [0.5, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> ele_nodes.append(o3.node.Node(osi, 0.5, 0.5, build=0))  # internal node must not exist in the domain
        >>> mat_c = o3.uniaxial_material.Elastic(osi, e_mod=1.0e5)
        >>> o3.element.Joint2D(osi, ele_nodes=ele_nodes, mat_c=mat_c, lrg_dsp=0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat_c = mat_c
        self.lrg_dsp = int(lrg_dsp)
        self.mat1 = mat1
        self.mat2 = mat2
        self.mat3 = mat3
        self.mat4 = mat4
        self.dmg = dmg
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags]
        if mat1 is None and mat2 is None and mat3 is None and mat4 is None:
            self._parameters += [self.mat_c.tag, self.lrg_dsp]
        else:
            mat_tags = [0 if x is None else x.tag for x in (mat1, mat2, mat3, mat4)]
            self._parameters += [*mat_tags, self.mat_c.tag, self.lrg_dsp]
        if self.dmg is not None:
            self._parameters += ['-damage', *[getattr(x, 'tag', x) for x in self.dmg]]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Joint3D(ElementBase):
    """
    The Joint3D Element Class

    This command is used to construct a three-dimensional beam-column-joint element object. The joint is idealized as
    a shear block with three rotational springs (about the x, y and z axes) and the adjacent elements are connected
    to its mid-points. The central node is generated internally.

    Requires ndm=3 and ndf=6.
    """
    op_type = 'Joint3D'

    def __init__(self, osi, ele_nodes, mat_x, mat_y, mat_z, lrg_dsp=0):
        """
        Initial method for Joint3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of seven element nodes = ``[nd1,nd2,nd3,nd4,nd5,nd6,ndc]``. ``ndc`` is the central node of the joint
            (the object ``ndc`` is used to generate the internal node, thus, the node should not exist in the domain,
            create it with ``build=0``). The mid-points of nd1-nd2, nd3-nd4 and nd5-nd6 must coincide.
        mat_x: obj
            Uniaxial material object for the rotational spring about the x axis
        mat_y: obj
            Uniaxial material object for the rotational spring about the y axis
        mat_z: obj
            Uniaxial material object for the rotational spring about the z axis
        lrg_dsp: int, optional
            Flag for considering large deformations (0 - small deformations, default)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[-0.5, 0, 0], [0.5, 0, 0], [0, -0.5, 0], [0, 0.5, 0], [0, 0, -0.5], [0, 0, 0.5]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(6)]
        >>> ele_nodes.append(o3.node.Node(osi, 0.0, 0.0, 0.0, build=0))  # internal node must not exist in the domain
        >>> mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0e5) for x in range(3)]
        >>> o3.element.Joint3D(osi, ele_nodes, *mats, lrg_dsp=0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat_x = mat_x
        self.mat_y = mat_y
        self.mat_z = mat_z
        self.lrg_dsp = int(lrg_dsp)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat_x.tag, self.mat_y.tag,
                            self.mat_z.tag, self.lrg_dsp]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


Joint3d = Joint3D


class LehighJoint2D(ElementBase):
    """
    The LehighJoint2D Element Class

    This command is used to construct a two-dimensional beam-column-joint element object with nine uniaxial
    springs (a Lehigh University beam-column joint). Requires ndm=2 and ndf=3.
    """
    op_type = 'LehighJoint2D'

    def __init__(self, osi, ele_nodes, mat1, mat2, mat3, mat4, mat5, mat6, mat7, mat8, mat9):
        """
        Initial method for LehighJoint2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of four element nodes
        mat1: obj
            Uniaxial material object for the first spring
        mat2: obj
            Uniaxial material object for the second spring
        mat3: obj
            Uniaxial material object for the third spring
        mat4: obj
            Uniaxial material object for the fourth spring
        mat5: obj
            Uniaxial material object for the fifth spring
        mat6: obj
            Uniaxial material object for the sixth spring
        mat7: obj
            Uniaxial material object for the seventh spring
        mat8: obj
            Uniaxial material object for the eighth spring
        mat9: obj
            Uniaxial material object for the ninth spring

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0e5) for x in range(9)]
        >>> o3.element.LehighJoint2D(osi, ele_nodes, *mats)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat1 = mat1
        self.mat2 = mat2
        self.mat3 = mat3
        self.mat4 = mat4
        self.mat5 = mat5
        self.mat6 = mat6
        self.mat7 = mat7
        self.mat8 = mat8
        self.mat9 = mat9
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat1.tag, self.mat2.tag, self.mat3.tag,
                            self.mat4.tag, self.mat5.tag, self.mat6.tag, self.mat7.tag, self.mat8.tag, self.mat9.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


LehighJoint2d = LehighJoint2D


class Inno3DPnPJoint(ElementBase):
    """
    The Inno3DPnPJoint Element Class

    This command is used to construct a three-dimensional beam-column-joint element object with 32 uniaxial
    springs (Inno3DPnP joint). Requires ndm=3 and ndf=6.
    """
    op_type = 'Inno3DPnPJoint'

    def __init__(self, osi, ele_nodes, mats):
        """
        Initial method for Inno3DPnPJoint

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of five element nodes. Nodes 1, 5 and 3 and nodes 2, 5 and 4 must be colinear, node 5 must be at the
            centre of the column face and the vector 1-3 must be perpendicular to the vector 2-4.
        mats: list
            A list of 32 uniaxial material objects

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0.5], [0.5, 0, 0], [0, 0, -0.5], [-0.5, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(5)]
        >>> mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0e5) for x in range(32)]
        >>> o3.element.Inno3DPnPJoint(osi, ele_nodes, mats)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mats = mats
        if len(self.mats) != 32:
            raise ValueError(f'mats must contain 32 uniaxial materials, not {len(self.mats)}')
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, *[x.tag for x in self.mats]]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


Inno3dpnpjoint = Inno3DPnPJoint
