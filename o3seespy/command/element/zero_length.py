from o3seespy.command.element.base_element import ElementBase


class ZeroLength(ElementBase):
    """
    The ZeroLength Element Class
    
    This command is used to construct a zeroLength element object, which is defined by two nodes at the same location.
    The nodes are connected by multiple UniaxialMaterial objects to represent the force-deformation relationship for the
    element.
    """
    op_type = 'zeroLength'

    def __init__(self, osi, ele_nodes, mats: list=None, dirs: list=None, r_flag: float=None, orient: list=None):
        """
        Initial method for ZeroLength

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        mats: list, optional
            A list of objects associated with previously-defined uniaxial_materials
        dirs: list, optional
            A list of material directions: * 1,2,3 - translation along local x,y,z axes, respectively; * 4,5,6 -
            rotation about local x,y,z axes, respectively
        r_flag: float, optional
            Optional, default = 0 * ``rflag`` = 0 no rayleigh damping (default)
        orient: list, optional
            [x1, x2, x3, y1, y2, y3] to define local x and y directions.
            Note that compression is loading in the axis direction (when loading the first node).
            i.e. orient = [-1, 0, 0, 0, -1, 0] results in compression in the left and downward dirs.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> bilinear_mat = o3.uniaxial_material.Steel01(osi, fy=300., e0=200.0e3, b=0.01)
        >>> o3.element.ZeroLength(osi, ele_nodes, mats=[bilinear_mat], dirs=[o3.cc.DOF2D_X], r_flag=1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        if mats is None:
            self.mats = None
            self.mat_tags = None
        else:
            self.mats = mats
            self.mat_tags = [x.tag for x in mats]
        self.dirs = dirs
        if r_flag is None:
            self.r_flag = None
        else:
            self.r_flag = float(r_flag)
        self.orient = orient
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags]
        if getattr(self, 'mats') is not None:
            self._parameters += ['-mat', *self.mat_tags]
        if getattr(self, 'dirs') is not None:
            self._parameters += ['-dir', *self.dirs]
        if getattr(self, 'r_flag') is not None:
            self._parameters += ['-doRayleigh', int(self.r_flag)]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)


class ZeroLengthND(ElementBase):
    """
    The ZeroLengthND Element Class

    This command is used to construct a zeroLengthND element object, which is defined by two nodes at the same location.
    The nodes are connected by a single NDMaterial object to represent the force-deformation relationship for the element.
    """
    op_type = 'zeroLengthND'

    def __init__(self, osi, ele_nodes, mat, uni=None, orient: list=None):
        """
        Initial method for ZeroLengthND

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        mat: obj
            Object associated with previously-defined ndmaterial object
        uni: obj, optional
            Object associated with previously-defined uniaxial_material object which may be used to represent uncoupled
            behavior orthogonal to the plane of the ndmaterial response. see notes 2 and 3.
        orient: list, optional
            [x1, x2, x3, y1, y2, y3] to define local x and y direction (the parser requires all six values)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e6, nu=0.3)
        >>> uni = o3.uniaxial_material.Elastic(osi, e_mod=30.0e6)
        >>> o3.element.ZeroLengthND(osi, ele_nodes=ele_nodes, mat=mat, uni=uni, orient=[1, 0, 0, 0, 1, 0])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat = mat
        self.uni = uni
        self.orient = orient
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat.tag]
        if getattr(self, 'uni') is not None:
            self._parameters += [self.uni.tag]
        if getattr(self, 'orient') is not None:
            if len(self.orient) != 6:
                raise ValueError('orient must have six values: [x1, x2, x3, y1, y2, y3]')
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)


class ZeroLengthSection(ElementBase):
    """
    The ZeroLengthSection Element Class
    
    This command is used to construct a zero length element object, which is defined by two nodes at the same location.
    The nodes are connected by a single section object to represent the force-deformation relationship for the element.
    """
    op_type = 'zeroLengthSection'

    def __init__(self, osi, ele_nodes, sec, r_flag: float=None, orient: list=None):
        """
        Initial method for ZeroLengthSection

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        sec: obj
            Object associated with previously-defined section object
        r_flag: float, optional
            Optional, default = 0 * ``rflag`` = 0 no rayleigh damping (default) * ``rflag`` = 1 include rayleigh damping
        orient: list, optional
            

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
        >>> o3.element.ZeroLengthSection(osi, ele_nodes=ele_nodes, sec=sec, r_flag=1, orient=[1, 0, 0])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.sec = sec
        if r_flag is None:
            self.r_flag = None
        else:
            self.r_flag = int(r_flag)
        self.orient = orient
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.sec.tag]
        if getattr(self, 'r_flag') is not None:
            self._parameters += ['-doRayleigh', self.r_flag]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)


class CoupledZeroLength(ElementBase):
    """
    The CoupledZeroLength Element Class
    
    
    """
    op_type = 'CoupledZeroLength'

    def __init__(self, osi, ele_nodes, dirn1, dirn2, mat, r_flag=1):
        """
        Initial method for CoupledZeroLength

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        dirn1: int
            The two directions, 1 through ndof.
        dirn2: int
            The two directions, 1 through ndof.
        mat: obj
            Objects associated with previously-defined uniaxial_material
        r_flag: float, optional
            Optional, default = 0 * ``rflag`` = 0 no rayleigh damping (default) * ``rflag`` = 1 include rayleigh damping

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> mat = o3.uniaxial_material.Elastic(osi, 1.0)
        >>> o3.element.CoupledZeroLength(osi, ele_nodes=ele_nodes, dirn1=1, dirn2=1, mat=mat, r_flag=1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.dirn1 = int(dirn1)
        self.dirn2 = int(dirn2)
        self.mat = mat
        self.r_flag = int(r_flag)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.dirn1, self.dirn2, self.mat.tag, self.r_flag]
        self.to_process(osi)


class ZeroLengthContact2Dnormal(ElementBase):
    """
    The ZeroLengthContact2Dnormal Element Class

    This command is used to construct a zeroLengthContact2D element, which is Node-to-node frictional contact element
    used in two dimensional analysis and three dimensional analysis:
    """
    op_type = 'zeroLengthContact2D'

    def __init__(self, osi, ele_nodes, kn, kt, mu, nx, ny):
        """
        Initial method for ZeroLengthContact2Dnormal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of a constrained and a retained nodes
        kn: float
            Penalty in normal direction
        kt: float
            Penalty in tangential direction
        mu: float
            Friction coefficient
        nx: float
            Component in the x direction of the outward normal vector of the primary (retained) block
        ny: float
            Component in the y direction of the outward normal vector of the primary (retained) block

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.ZeroLengthContact2Dnormal(osi, ele_nodes=ele_nodes, kn=1.0e9, kt=1.0e9, mu=0.5, nx=1.0, ny=0.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.kn = float(kn)
        self.kt = float(kt)
        self.mu = float(mu)
        self.nx = float(nx)
        self.ny = float(ny)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.kn, self.kt, self.mu, '-normal', self.nx, self.ny]
        self.to_process(osi)

class ZeroLengthContact3D(ElementBase):
    """
    The ZeroLengthContact3D Element Class
    
    This command is used to construct a zeroLengthContact3D element, which is Node-to-node frictional contact element
    used in two dimensional analysis and three dimensional analysis:
    """
    op_type = 'zeroLengthContact3D'

    def __init__(self, osi, ele_nodes, kn, kt, mu, c, direction):
        """
        Initial method for ZeroLengthContact3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of a constrained and a retained nodes
        kn: float
            Penalty in normal direction
        kt: float
            Penalty in tangential direction
        mu: float
            Friction coefficient
        c: float
            Cohesion (not available in 2d)
        dir: int
            Direction flag of the contact plane (3d), it can be: * 1 out normal of the master plane pointing to +x
            direction * 2 out normal of the master plane pointing to +y direction * 3 out normal of the master plane pointing
            to +z direction

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.ZeroLengthContact3D(osi, ele_nodes=ele_nodes, kn=1.0, kt=1.0, mu=1.0, c=1.0, dir=1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.kn = float(kn)
        self.kt = float(kt)
        self.mu = float(mu)
        self.c = float(c)
        self.direction = int(direction)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.kn, self.kt, self.mu, self.c, self.direction]
        self.to_process(osi)


class ZeroLengthContactNTS2D(ElementBase):
    """
    The ZeroLengthContactNTS2D Element Class

    This command is used to construct a node-to-segment (NTS) contact element for 2D analysis (nodes with 2 dofs). The
    relation follows the Mohr-Coulomb law.
    """
    op_type = 'zeroLengthContactNTS2D'

    def __init__(self, osi, s_nd_num: int, m_nd_num: int, nodes: list, kn, kt, phi):
        """
        Initial method for ZeroLengthContactNTS2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        s_nd_num: int
            Number of slave nodes
        m_nd_num: int
            Number of master nodes
        nodes: list
            Slave and master node objects respectively (``s_nd_num`` + ``m_nd_num`` nodes)
        kn: float
            Penalty in normal direction
        kt: float
            Penalty in tangential direction
        phi: float
            Friction angle in degrees

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0.5, 0.0], [0, 0], [1.0, 0.0]]
        >>> nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
        >>> o3.element.ZeroLengthContactNTS2D(osi, s_nd_num=1, m_nd_num=2, nodes=nodes, kn=1.0e9, kt=1.0e9, phi=30.0)
        """
        self.osi = osi
        self.s_nd_num = int(s_nd_num)
        self.m_nd_num = int(m_nd_num)
        self.nodes = [x.tag for x in nodes]
        if len(self.nodes) != self.s_nd_num + self.m_nd_num:
            raise ValueError('len(nodes) must equal s_nd_num + m_nd_num')
        self.kn = float(kn)
        self.kt = float(kt)
        self.phi = float(phi)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, '-sNdNum', self.s_nd_num, '-pNdNum', self.m_nd_num, '-Nodes',
                            *self.nodes, self.kn, self.kt, self.phi]
        self.to_process(osi)


class ZeroLengthInterface2Ddof(ElementBase):
    """
    The ZeroLengthInterface2Ddof Element Class

    This command is used to construct a node-to-segment (NTS) interface element for 2D analysis. It can handle any
    number of dofs (e.g. beam-solid, solid-solid, beam-beam contact), unlike zeroLengthContactNTS2D which is for 2 dof
    nodes. The relation follows the Mohr-Coulomb law.
    """
    op_type = 'zeroLengthInterface2D'

    def __init__(self, osi, s_nd_num: int, m_nd_num: int, sdof: int, mdof: int, nodes: list, kn, kt, phi):
        """
        Initial method for ZeroLengthInterface2Ddof

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        s_nd_num: int
            Number of slave nodes
        m_nd_num: int
            Number of master nodes
        sdof: int
            Slave degree of freedom
        mdof: int
            Master degree of freedom
        nodes: list
            Slave and master node objects respectively (``s_nd_num`` + ``m_nd_num`` nodes)
        kn: float
            Penalty in normal direction
        kt: float
            Penalty in tangential direction
        phi: float
            Friction angle in degrees

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0.5, 0.0], [0, 0], [1.0, 0.0]]
        >>> nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
        >>> o3.element.ZeroLengthInterface2Ddof(osi, s_nd_num=1, m_nd_num=2, sdof=2, mdof=2, nodes=nodes, kn=1.0e9,
        >>>                                     kt=1.0e9, phi=30.0)
        """
        self.osi = osi
        self.s_nd_num = int(s_nd_num)
        self.m_nd_num = int(m_nd_num)
        self.sdof = int(sdof)
        self.mdof = int(mdof)
        self.nodes = [x.tag for x in nodes]
        if len(self.nodes) != self.s_nd_num + self.m_nd_num:
            raise ValueError('len(nodes) must equal s_nd_num + m_nd_num')
        self.kn = float(kn)
        self.kt = float(kt)
        self.phi = float(phi)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, '-sNdNum', self.s_nd_num, '-pNdNum', self.m_nd_num, '-dof',
                            self.sdof, self.mdof, '-Nodes', *self.nodes, self.kn, self.kt, self.phi]
        self.to_process(osi)


class ZeroLengthImpact3D(ElementBase):
    """
    The ZeroLengthImpact3D Element Class
    
    This command constructs a node-to-node zero-length contact element in 3D space to simulate the impact/pounding and
    friction phenomena.
    """
    op_type = 'zeroLengthImpact3D'

    def __init__(self, osi, ele_nodes, direction, init_gap, friction_ratio, kt, kn, kn2, delta_y, cohesion):
        """
        Initial method for ZeroLengthImpact3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of a constrained and a retained nodes * ``1`` if out-normal vector of master plane points to +x
            direction * ``2`` if out-normal vector of master plane points to +y direction * ``3`` if out-normal vector of
            master plane points to +z direction
        direction: None
            
        init_gap: float
            Initial gap between master plane and slave plane
        friction_ratio: float
            Friction ratio in two tangential directions (parallel to master and slave planes)
        kt: float
            Penalty in two tangential directions
        kn: float
            Penalty in normal direction (normal to master and slave planes)
        kn2: float
            Penalty in normal direction after yielding based on hertz impact model
        delta_y: float
            Yield deformation based on hertz impact model
        cohesion: float
            Cohesion, if no cohesion, it is zero

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.ZeroLengthImpact3D(osi, ele_nodes=ele_nodes, direction=1, init_gap=1.0, friction_ratio=1.0, kt=1.0, kn=1.0, kn2=1.0, delta_y=1.0, cohesion=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.direction = direction
        self.init_gap = float(init_gap)
        self.friction_ratio = float(friction_ratio)
        self.kt = float(kt)
        self.kn = float(kn)
        self.kn2 = float(kn2)
        self.delta_y = float(delta_y)
        self.cohesion = float(cohesion)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.direction, self.init_gap, self.friction_ratio, self.kt, self.kn, self.kn2, self.delta_y, self.cohesion]
        self.to_process(osi)



class ZeroLengthContactASDimplex(ElementBase):
    """
    The ZeroLengthContactASDimplex Element Class

    This command is used to construct a zeroLengthContactASDimplex element object, which is a 2-node zeroLength
    penalty-based frictional contact element following the Mohr-Coulomb criterion. It can use a standard Backward-Euler
    integration scheme or an IMPL-EX integration scheme, can be used in 2D and 3D problems and can be arbitrarily
    oriented in space using a contact vector.
    """
    op_type = 'zeroLengthContactASDimplex'

    def __init__(self, osi, ele_nodes, kn, kt, mu, orient: list=None, int_type: int=None):
        """
        Initial method for ZeroLengthContactASDimplex

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        kn: float
            Penalty stiffness for normal contact
        kt: float
            Penalty stiffness for tangential contact
        mu: float
            Friction coefficient = tan(phi) where phi is the angle of internal friction
        orient: list, optional
            The 3 components of the normal contact vector [nx, ny, nz]. Note that also for 2D problems all 3 components
            should be provided (the 3rd one must be zero). If not provided the global X axis is used
        int_type: int, optional
            The integration scheme: 0 = implicit (default), 1 = IMPL-EX

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.ZeroLengthContactASDimplex(osi, ele_nodes=ele_nodes, kn=1.0e10, kt=100.0, mu=0.5,
        >>>                                       orient=[0.0, 1.0, 0.0], int_type=0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.kn = float(kn)
        self.kt = float(kt)
        self.mu = float(mu)
        self.orient = orient
        if int_type is None:
            self.int_type = None
        else:
            self.int_type = int(int_type)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.kn, self.kt, self.mu]
        if getattr(self, 'orient') is not None:
            if len(self.orient) != 3:
                raise ValueError('orient must have three values: [nx, ny, nz]')
            self._parameters += ['-orient', *[float(x) for x in self.orient]]
        if getattr(self, 'int_type') is not None:
            self._parameters += ['-intType', self.int_type]
        self.to_process(osi)


class ZeroLengthRocking(ElementBase):
    """
    The ZeroLengthRocking Element Class

    This command is used to construct a zeroLengthRocking element object, which is defined by two nodes at the same
    location. The element models the rocking of a rigid body about its base corner, using a rotational spring before
    rocking starts and a penalty constraint on the rocking motion. It is available for 2D (ndm=2, ndf=3) and 3D
    problems.
    """
    op_type = 'zeroLengthRocking'

    def __init__(self, osi, ele_nodes, kr, radius, theta0, kappa, orient: list=None, xi: float=None,
                 d_tol: float=None, v_tol: float=None):
        """
        Initial method for ZeroLengthRocking

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        kr: float
            Rotational stiffness of the rocking spring before rocking starts
        radius: float
            Distance from the centre of the rigid body to the rocking corner
        theta0: float
            Angle of the rocking corner (radians)
        kappa: float
            Penalty stiffness of the rocking constraint
        orient: list, optional
            [x1, x2, x3, y1, y2, y3] to define local x and y direction (the parser requires all six values)
        xi: float, optional
            Rocking damping parameter (default = 1.0e-8)
        d_tol: float, optional
            Displacement tolerance (default = 1.0e-7)
        v_tol: float, optional
            Velocity tolerance (default = 1.0e-7)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.ZeroLengthRocking(osi, ele_nodes=ele_nodes, kr=1.0e6, radius=1.0, theta0=0.1, kappa=1.0e8,
        >>>                              orient=[1, 0, 0, 0, 1, 0], xi=1.0e-8, d_tol=1.0e-7, v_tol=1.0e-7)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.kr = float(kr)
        self.radius = float(radius)
        self.theta0 = float(theta0)
        self.kappa = float(kappa)
        self.orient = orient
        if xi is None:
            self.xi = None
        else:
            self.xi = float(xi)
        if d_tol is None:
            self.d_tol = None
        else:
            self.d_tol = float(d_tol)
        if v_tol is None:
            self.v_tol = None
        else:
            self.v_tol = float(v_tol)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.kr, self.radius, self.theta0, self.kappa]
        if getattr(self, 'orient') is not None:
            if len(self.orient) != 6:
                raise ValueError('orient must have six values: [x1, x2, x3, y1, y2, y3]')
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'xi') is not None:
            self._parameters += ['-xi', self.xi]
        if getattr(self, 'd_tol') is not None:
            self._parameters += ['-dTol', self.d_tol]
        if getattr(self, 'v_tol') is not None:
            self._parameters += ['-vTol', self.v_tol]
        self.to_process(osi)
