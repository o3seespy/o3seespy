from o3seespy.command.element.base_element import ElementBase


class ElasticBeamColumn2D(ElementBase):
    """
    The ElasticBeamColumn2D Element Class
    
    This command is used to construct an elasticBeamColumn element object. The arguments for the construction of an
    elastic beam-column element depend on the dimension of the problem, (ndm)

    For a two-dimensional problem
    """
    op_type = 'elasticBeamColumn'

    def __init__(self, osi, ele_nodes, area, e_mod, iz, transf, mass: float=None, c_mass=False, release_code=None):
        """
        Initial method for ElasticBeamColumn2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        iz: float
            Second moment of area about the local z-axis
        transf: obj
            Identifier for previously-defined coordinate-transformation (crdtransf) object
        mass: float, optional
            Element mass per unit length (optional, default = 0.0)
        c_mass: bool
            To form consistent mass matrix (optional, default = lumped mass matrix)
        release_code: None, optional
            

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> o3.element.ElasticBeamColumn2D(osi, ele_nodes=ele_nodes, area=1.0, e_mod=1.0, iz=1.0, transf=transf, mass=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.iz = float(iz)
        self.transf = transf
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        self.c_mass = c_mass
        self.release_code = release_code
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.iz, self.transf.tag]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'c_mass'):
            self._parameters += ['-cMass']
        if getattr(self, 'release_code') is not None:
            self._parameters += ['-release', self.release_code]
        self.to_process(osi)


class ElasticBeamColumn3D(ElementBase):
    """
    The ElasticBeamColumn3D Element Class
    
    This command is used to construct an elasticBeamColumn element object. The arguments for the construction of an
    elastic beam-column element depend on the dimension of the problem, (ndm)

    For a three-dimensional problem
    """
    op_type = 'elasticBeamColumn'

    def __init__(self, osi, ele_nodes, area, e_mod, g_mod, jxx, iy, iz, transf, mass: float=None, c_mass=False):
        """
        Initial method for ElasticBeamColumn3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        g_mod: float
            Shear modulus
        jxx: float
            Torsional moment of inertia of cross section
        iy: float
            Second moment of area about the local y-axis
        iz: float
            Second moment of area about the local z-axis
        transf: obj
            Identifier for previously-defined coordinate-transformation (crdtransf) object
        mass: float, optional
            Element mass per unit length (optional, default = 0.0)
        c_mass: bool
            To form consistent mass matrix (optional, default = lumped mass matrix)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [1, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> #transf = o3.geom_transf.Linear3D(osi, [])
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[1.0, 1.0, 0.0], d_i=[1.0, 1.0, 0.0], d_j=[1.0, 1.0, 0.5])
        >>> o3.element.ElasticBeamColumn3D(osi, ele_nodes=ele_nodes, area=1.0, e_mod=1.0, g_mod=1.0, jxx=1.0, iy=1.0, iz=1.0, transf=transf, mass=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.g_mod = float(g_mod)
        self.jxx = float(jxx)
        self.iy = float(iy)
        self.iz = float(iz)
        self.transf = transf
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        self.c_mass = c_mass
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.g_mod, self.jxx, self.iy, self.iz, self.transf.tag]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'c_mass'):
            self._parameters += ['-cMass']
        self.to_process(osi)


class ModElasticBeam2D(ElementBase):
    """
    The ModElasticBeam2D Element Class
    
    This command is used to construct a ModElasticBeam2d element object. The arguments for the construction of an
    elastic beam-column element with stiffness modifiers is applicable for 2-D problems. This element should be used
    for modelling of a structural element with an equivalent combination of one elastic element with
    stiffness-proportional damping, and two springs at its two ends with no stiffness proportional
    damping to represent a prismatic section. The modelling technique is based on a number of
    analytical studies discussed in Zareian and Medina (2010) and Zareian and Krawinkler
    (2009) and is utilized in order to solve problems related to numerical damping in
    dynamic analysis of frame structures with concentrated plasticity springs.

    
    """
    op_type = 'ModElasticBeam2d'

    def __init__(self, osi, ele_nodes, area, e_mod, iz, k11, k33, k44, transf, c_mass=False, mass: float=None):
        """
        Initial method for ModElasticBeam2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        iz: float
            Second moment of area about the local z-axis
        k11: float
            Stiffness modifier for translation
        k33: float
            Stiffness modifier for translation
        k44: float
            Stiffness modifier for rotation
        transf: obj
            Identifier for previously-defined coordinate-transformation (crdtransf) object
        c_mass: bool
            To form consistent mass matrix (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass per unit length (optional, default = 0.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.iz = float(iz)
        self.k11 = float(k11)
        self.k33 = float(k33)
        self.k44 = float(k44)
        self.transf = transf
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.iz, self.k11, self.k33, self.k44, self.transf.tag]
        if getattr(self, 'c_mass'):
            self._parameters += ['-cMass']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-rho', self.mass]
        self.to_process(osi)


class ElasticTimoshenkoBeam2D(ElementBase):
    """
    The ElasticTimoshenkoBeam2D Element Class
    
    This command is used to construct an ElasticTimoshenkoBeam element object. A Timoshenko beam is a frame member that
    accounts for shear deformations. The arguments for the construction of an elastic Timoshenko beam element depend on
    the dimension of the problem, ndm:

    For a two-dimensional problem:
    """
    op_type = 'ElasticTimoshenkoBeam'

    def __init__(self, osi, ele_nodes, e_mod, g_mod, area, iz, avy, transf, c_mass=False, mass: float=None):
        """
        Initial method for ElasticTimoshenkoBeam2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        e_mod: float
            Young's modulus
        g_mod: float
            Shear modulus
        area: float
            Cross-sectional area of element
        iz: float
            Second moment of area about the local z-axis
        avy: float
            Shear area for the local y-axis
        transf: obj
            Identifier for previously-defined coordinate-transformation (crdtransf) object
        c_mass: bool
            To form consistent mass matrix (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass per unit length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> o3.element.ElasticTimoshenkoBeam2D(osi, ele_nodes=ele_nodes, e_mod=1.0, g_mod=1.0, area=1.0, iz=1.0, avy=1.0, transf=transf, mass=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.e_mod = float(e_mod)
        self.g_mod = float(g_mod)
        self.area = float(area)
        self.iz = float(iz)
        self.avy = float(avy)
        self.transf = transf
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.e_mod, self.g_mod, self.area, self.iz, self.avy, self.transf.tag]
        if getattr(self, 'c_mass'):
            self._parameters += ['-cMass']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ElasticTimoshenkoBeam3D(ElementBase):
    """
    The ElasticTimoshenkoBeam3D Element Class

    This command is used to construct an ElasticTimoshenkoBeam element object. A Timoshenko beam is a frame member that
    accounts for shear deformations. The arguments for the construction of an elastic Timoshenko beam element depend on
    the dimension of the problem, ndm:

    For a three-dimensional problem:
    """
    op_type = 'ElasticTimoshenkoBeam'

    def __init__(self, osi, ele_nodes, e_mod, g_mod, area, jxx, iy, iz, avy, avz, transf, c_mass=False, mass: float=None):
        """
        Initial method for ElasticTimoshenkoBeam3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        e_mod: float
            Young's modulus
        g_mod: float
            Shear modulus
        area: float
            Cross-sectional area of element
        jxx: float
            Torsional moment of inertia of cross section
        iy: float
            Second moment of area about the local y-axis
        iz: float
            Second moment of area about the local z-axis
        avy: float
            Shear area for the local y-axis
        avz: float
            Shear area for the local z-axis
        transf: obj
            Identifier for previously-defined coordinate-transformation (crdtransf) object
        c_mass: bool
            To form consistent mass matrix (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass per unit length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> o3.element.ElasticTimoshenkoBeam3D(osi, ele_nodes=ele_nodes, e_mod=2.0e8, g_mod=8.0e7, area=0.01, jxx=1.6e-4, iy=8.0e-5, iz=8.0e-5, avy=0.005, avz=0.005, transf=transf, mass=0.08, c_mass=True)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.e_mod = float(e_mod)
        self.g_mod = float(g_mod)
        self.area = float(area)
        self.jxx = float(jxx)
        self.iy = float(iy)
        self.iz = float(iz)
        self.avy = float(avy)
        self.avz = float(avz)
        self.transf = transf
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.e_mod, self.g_mod, self.area, self.jxx, self.iy, self.iz, self.avy, self.avz, self.transf.tag]
        if getattr(self, 'c_mass'):
            self._parameters += ['-cMass']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)



class DispBeamColumn(ElementBase):
    """
    The DispBeamColumn Element Class
    
    Create a dispBeamColumn element.
    """
    op_type = 'dispBeamColumn'

    def __init__(self, osi, ele_nodes, transf, integration, c_mass=False, mass: float=None):
        """
        Initial method for DispBeamColumn

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            List of two node objects
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        c_mass: None
            
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed 

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 0.0, 1.0)
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.DispBeamColumn(osi, ele_nodes=[i_node, j_node], transf=transf, integration=integration, c_mass=1, mass=0.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if getattr(self, 'c_mass'):
            self._parameters += ['-cMass']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ForceBeamColumn(ElementBase):
    """
    The ForceBeamColumn Element Class
    
    Create a ForceBeamColumn element.
    """
    op_type = 'forceBeamColumn'

    def __init__(self, osi, ele_nodes, transf, integration, max_iter: int=None, tol: float=None, mass: float=None):
        """
        Initial method for ForceBeamColumn

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element compatibility 
        tol: float, optional
            Tolerance for satisfaction of element compatibility 
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed 

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 0.0, 1.0)
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.ForceBeamColumn(osi, ele_nodes=[i_node, j_node], transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class NonlinearBeamColumn(ElementBase):
    """
    The NonlinearBeamColumn Element Class
    
    Create a nonlinearBeamColumn element. This element is for backward compatability.
    """
    op_type = 'nonlinearBeamColumn'

    def __init__(self, osi, ele_nodes, num_intgr_pts, sec, transf, max_iter: int=None, tol: float=None, mass: float=None, int_type: str=None):
        """
        Initial method for NonlinearBeamColumn

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        num_intgr_pts: int
            Number of integration points.
        sec: obj
            Object of section
        transf: obj
            Object of transformation
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element compatibility 
        tol: float, optional
            Tolerance for satisfaction of element compatibility 
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed 
        int_type: str, optional
            Integration type (optional, default is ``'Lobatto'``). The parser is case sensitive and accepts
            ``'Lobatto'``, ``'Legendre'``, ``'Radau'``, ``'NewtonCotes'`` and ``'Trapezoidal'``.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 3.0, 0.0)
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> o3.element.NonlinearBeamColumn(osi, ele_nodes=[i_node, j_node], num_intgr_pts=5, sec=sec, transf=transf,
        >>>                                max_iter=10, tol=1e-12, mass=0.0, int_type="Radau")
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.num_intgr_pts = int(num_intgr_pts)
        self.sec = sec
        self.transf = transf
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        self.int_type = int_type
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.num_intgr_pts, self.sec.tag, self.transf.tag]
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'int_type') is not None:
            self._parameters += ['-integration', self.int_type]
        self.to_process(osi)


class DispBeamColumnInt(ElementBase):
    """
    The DispBeamColumnInt Element Class
    
    This command is used to construct a dispBeamColumnInt element object, which is a distributed-plasticity,
    displacement-based beam-column element which includes interaction between flexural and shear components.

    The element only accepts FiberSection2dInt sections and a LinearInt coordinate transformation (any other section or
    transformation makes OpenSees exit). openseespy has no command to create either of them, so the element cannot be
    built through openseespy.
    """
    op_type = 'dispBeamColumnInt'

    def __init__(self, osi, ele_nodes, num_intgr_pts, sec, transf, c_rot, mass: float=None):
        """
        Initial method for DispBeamColumnInt

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        num_intgr_pts: int
            Number of integration points along the element.
        sec: obj
            Identifier for previously-defined section object
        transf: obj
            Identifier for previously-defined coordinate-transformation (crdtransf) object
        c_rot: float
            Identifier for element center of rotation (or center of curvature distribution). fraction of the height
            distance from bottom to the center of rotation (0 to 1)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> # Requires FiberSection2dInt sections and a LinearInt transformation (not available in openseespy)
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> o3.element.DispBeamColumnInt(osi, ele_nodes=ele_nodes, num_intgr_pts=4, sec=sec, transf=transf, c_rot=1.0, mass=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.num_intgr_pts = int(num_intgr_pts)
        self.sec = sec
        self.transf = transf
        self.c_rot = float(c_rot)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.num_intgr_pts, self.sec.tag, self.transf.tag, self.c_rot]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class MVLEM(ElementBase):
    """
    The MVLEM Element Class
    
    | Developed and implemented by: | `Kristijan Kolozvari <mailto:kkolozvari@fullerton.edu>`_ (CSU Fullerton)| Kutay
    Orakcal (Bogazici University)| John Wallace (UCLA)The MVLEM element command is used to generate a two-dimensional
    Multiple-Vertical-Line-Element-Model (MVLEM; Vulcano et al., 1988; Orakcal et al., 2004, Kolozvari et al., 2015)
    for simulation of flexure-dominated RC wall behavior. A single model element incorporates six global degrees of
    freedom, three of each located at the center of rigid top and bottom beams, as illustrated in Figure 1a. The
    axial/flexural response of the MVLEM is simulated by a series of uniaxial elements (or macro-fibers)
    connected to the rigid beams at the top and bottom (e.g., floor) levels, whereas the shear response
    is described by a shear spring located at height ch from the bottom of the wall element (Figure
    1a). Shear and flexural responses of the model element are uncoupled. The relative rotation
    between top and bottom faces of the wall element occurs about the point located on the
    central axis of the element at height ch (Figure 1b). Rotations and resulting
    transverse displacements are calculated based on the wall curvature, derived
    from section and material properties, corresponding to the bending moment
    at height ch of each element (Figure 1b). A value of c=0.4 was
    recommended by Vulcano et al. (1988) based on comparison of the model response with experimental results.

    
    """
    op_type = 'MVLEM'

    def __init__(self, osi, dens, ele_nodes, m, c, thick: list=None, widths: list=None, rho: list=None, mat_concretes: list=None, mat_steels: list=None, mat_shear=None):
        r"""
        Initial method for MVLEM

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        dens: float
            Wall density
        ele_nodes: list
            A list of two element nodes (from bottom to top, the wall must be vertical along y)
        m: int
            Number of element macro-fibers
        c: float
            Location of center of rotation from the inode, ``c`` = 0.4 (recommended)
        thick: list, optional
            A list of ``m`` macro-fiber thicknesses
        widths: list, optional
            A list of ``m`` macro-fiber widths
        rho: list, optional
            A list of m reinforcing ratios corresponding to macro-fibers; for each fiber: :math:`rho_i =
            a_{s,i}/a_{gross,i} (1 < i < m)`
        mat_concretes: list, optional
            A list of ``m`` uniaxial_material objects for concrete
        mat_steels: list, optional
            A list of ``m`` uniaxial_material objects for steel
        mat_shear: obj, optional
            Object of uniaxial_material for shear material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 2]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> conc = o3.uniaxial_material.Concrete01(osi, fpc=-30.0e3, epsc0=-0.002, fpcu=-6.0e3, eps_u=-0.006)
        >>> steel = o3.uniaxial_material.Steel02(osi, fy=400.0e3, e0=2.0e8, b=0.01, params=[18.0, 0.925, 0.15])
        >>> mat_shear = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6)
        >>> o3.element.MVLEM(osi, dens=2.4, ele_nodes=ele_nodes, m=2, c=0.4, thick=[0.2, 0.2], widths=[0.5, 0.5],
        >>>                  rho=[0.01, 0.01], mat_concretes=[conc, conc], mat_steels=[steel, steel], mat_shear=mat_shear)
        """
        self.osi = osi
        self.dens = float(dens)
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.m = int(m)
        self.c = float(c)
        self.thick = thick
        self.widths = widths
        self.rho = rho
        if mat_concretes is None:
            self.mat_concretes = None
        else:
            self.mat_concretes = [x.tag for x in mat_concretes]
        if mat_steels is None:
            self.mat_steels = None
        else:
            self.mat_steels = [x.tag for x in mat_steels]
        self.mat_shear = mat_shear
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.dens, *self.ele_node_tags, self.m, self.c]
        if getattr(self, 'thick') is not None:
            self._parameters += ['-thick', *self.thick]
        if getattr(self, 'widths') is not None:
            self._parameters += ['-width', *self.widths]
        if getattr(self, 'rho') is not None:
            self._parameters += ['-rho', *self.rho]
        if getattr(self, 'mat_concretes') is not None:
            self._parameters += ['-matConcrete', *self.mat_concretes]
        if getattr(self, 'mat_steels') is not None:
            self._parameters += ['-matSteel', *self.mat_steels]
        if getattr(self, 'mat_shear') is not None:
            self._parameters += ['-matShear', self.mat_shear.tag]
        self.to_process(osi)


class SFIMVLEM(ElementBase):
    """
    The SFIMVLEM Element Class
    
    | Developed and implemented by: | `Kristijan Kolozvari <mailto:kkolozvari@fullerton.edu>`_ (CSU Fullerton)| Kutay
    Orakcal (Bogazici University)| Leonardo Massone (University of Chile, Santiago)| John Wallace (UCLA)The SFI_MVLEM
    command is used to construct a Shear-Flexure Interaction Multiple-Vertical-Line-Element Model (SFI-MVLEM,
    Kolozvari et al., 2018, 2015a, b, c; Kolozvari 2013), which captures interaction between axial/flexural
    and shear behavior of RC structural walls and columns under cyclic loading. The SFI_MVLEM element
    (Figure 1) incorporates 2-D RC panel behavior described by the Fixed-Strut-Angle-Model
    (nDMaterial FSAM; Ulugtekin, 2010; Orakcal et al., 2012), into a 2-D macroscopic
    fiber-based model (MVLEM). The interaction between axial and shear behavior is
    captured at each RC panel (macro-fiber) level, which further incorporates
    interaction between shear and flexural behavior at the SFI_MVLEM element level.

    
    """
    op_type = 'SFI_MVLEM'

    def __init__(self, osi, ele_nodes, m, c, thick=None, widths=None, mats: list=None, coupling: int=None):
        """
        Initial method for SFIMVLEM

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes (from bottom to top, the wall must be vertical along y)
        m: int
            Number of element macro-fibers
        c: float
            Location of center of rotation with from the inode, ``c`` = 0.4 (recommended)
        thick: None, optional
            
        widths: None, optional
            
        mats: list, optional
            A list of m macro-fiber ndmaterial1 objects
        coupling: int, optional
            Coupling flag between the axial and shear response (``-Coupling``), 0, 1 or 2 (optional, default = 0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 2]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> mats = [o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2), o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2)]
        >>> o3.element.SFIMVLEM(osi, ele_nodes=ele_nodes, m=2, c=0.4, thick=[0.2, 0.2], widths=[0.5, 0.5], mats=mats)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.m = int(m)
        self.c = float(c)
        self.thick = thick
        self.widths = widths
        if mats is None:
            self.mats = None
        else:
            self.mats = [x.tag for x in mats]
        if coupling is None:
            self.coupling = None
        else:
            self.coupling = int(coupling)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.m, self.c]
        if getattr(self, 'thick') is not None:
            self._parameters += ['-thick', *self.thick]
        if getattr(self, 'widths') is not None:
            self._parameters += ['-width', *self.widths]
        if getattr(self, 'mats') is not None:
            self._parameters += ['-mat', *self.mats]
        if getattr(self, 'coupling') is not None:
            self._parameters += ['-Coupling', self.coupling]
        self.to_process(osi)


class BeamWithHinges(ElementBase):
    """
    The BeamWithHinges Element Class
    
    Create a forceBeamColumn element with plastic hinges at both ends and an elastic interior (HingeRadau beam
    integration). The element is 2D (ndm=2, ndf=3) when ``iy``, ``g_mod`` and ``jxx`` are not given and 3D (ndm=3,
    ndf=6) when they are given.
    """
    op_type = 'beamWithHinges'

    def __init__(self, osi, ele_nodes, sec_i, lp_i, sec_j, lp_j, e_mod, area, iz, transf, iy: float=None, g_mod: float=None, jxx: float=None, max_iter: int=None, tol: float=None, num_sub: int=None, sub_fac: float=None, mass: float=None):
        """
        Initial method for BeamWithHinges

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        sec_i: obj
            Object of section for the hinge at end i
        lp_i: float
            Length of the plastic hinge at end i
        sec_j: obj
            Object of section for the hinge at end j
        lp_j: float
            Length of the plastic hinge at end j
        e_mod: float
            Young's modulus of the elastic interior
        area: float
            Cross-sectional area of the elastic interior
        iz: float
            Second moment of area about the local z-axis of the elastic interior
        transf: obj
            Object of transformation
        iy: float, optional
            Second moment of area about the local y-axis of the elastic interior (3D only, set together with ``g_mod``
            and ``jxx``)
        g_mod: float, optional
            Shear modulus of the elastic interior (3D only)
        jxx: float, optional
            Torsional moment of inertia of the elastic interior (3D only)
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element compatibility (``-iter``)
        tol: float, optional
            Tolerance for satisfaction of element compatibility (``-iter``), required if ``max_iter`` is set
        num_sub: int, optional
            Number of subdivisions of the element state determination (``-subdivide``)
        sub_fac: float, optional
            Subdivision factor (``-subdivide``), required if ``num_sub`` is set
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> o3.element.BeamWithHinges(osi,
        >>>     ele_nodes=ele_nodes, sec_i=sec, lp_i=0.3, sec_j=sec, lp_j=0.3, e_mod=2.0e8, area=0.01, iz=8.0e-5,
        >>>     transf=transf, max_iter=10, tol=1e-12, num_sub=4, sub_fac=10.0, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.sec_i = sec_i
        self.lp_i = float(lp_i)
        self.sec_j = sec_j
        self.lp_j = float(lp_j)
        self.e_mod = float(e_mod)
        self.area = float(area)
        self.iz = float(iz)
        self.transf = transf
        if iy is None:
            self.iy = None
        else:
            self.iy = float(iy)
        if g_mod is None:
            self.g_mod = None
        else:
            self.g_mod = float(g_mod)
        if jxx is None:
            self.jxx = None
        else:
            self.jxx = float(jxx)
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        if num_sub is None:
            self.num_sub = None
        else:
            self.num_sub = int(num_sub)
        if sub_fac is None:
            self.sub_fac = None
        else:
            self.sub_fac = float(sub_fac)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.sec_i.tag, self.lp_i, self.sec_j.tag, self.lp_j,
                            self.e_mod, self.area, self.iz]
        if self.iy is not None or self.g_mod is not None or self.jxx is not None:
            if self.iy is None or self.g_mod is None or self.jxx is None:
                raise ValueError('iy, g_mod and jxx must all be set (3D) or all be None (2D)')
            self._parameters += [self.iy, self.g_mod, self.jxx]
        self._parameters += [self.transf.tag]
        if self.max_iter is not None:
            if self.tol is None:
                raise ValueError('Cannot set: max_iter and not: tol')
            self._parameters += ['-iter', self.max_iter, self.tol]
        elif self.tol is not None:
            raise ValueError('Cannot set: tol and not: max_iter')
        if self.num_sub is not None:
            if self.sub_fac is None:
                raise ValueError('Cannot set: num_sub and not: sub_fac')
            self._parameters += ['-subdivide', self.num_sub, self.sub_fac]
        elif self.sub_fac is not None:
            raise ValueError('Cannot set: sub_fac and not: num_sub')
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class BeamGT(ElementBase):
    """
    The BeamGT Element Class
    
    Beam with flexure and shear hinges for masonry (Torrisi, UNCuyo). Only in the X-Y plane (ndm=2, ndf=3).
    """
    op_type = 'BeamGT'

    def __init__(self, osi, ele_nodes, mat_flex, mat_shear, mat_axial, lp1, lp2, lr, fc):
        """
        Initial method for BeamGT

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        mat_flex: obj
            Object of uniaxial_material for the flexural hinges (moment-rotation, both ends)
        mat_shear: obj
            Object of uniaxial_material for the shear hinges
        mat_axial: obj
            Object of uniaxial_material for the axial behaviour (its initial tangent is EA)
        lp1: float
            Plastic hinge length at end 1
        lp2: float
            Plastic hinge length at end 2
        lr: float
            Length subjected to shear
        fc: float
            Factor for shear correction

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> mat_flex = o3.uniaxial_material.Elastic(osi, 5.0e4)
        >>> mat_shear = o3.uniaxial_material.Elastic(osi, 2.0e5)
        >>> mat_axial = o3.uniaxial_material.Elastic(osi, 3.0e6)
        >>> o3.element.BeamGT(osi,
        >>>     ele_nodes=ele_nodes, mat_flex=mat_flex, mat_shear=mat_shear, mat_axial=mat_axial, lp1=0.2, lp2=0.2,
        >>>     lr=0.5, fc=1.2)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat_flex = mat_flex
        self.mat_shear = mat_shear
        self.mat_axial = mat_axial
        self.lp1 = float(lp1)
        self.lp2 = float(lp2)
        self.lr = float(lr)
        self.fc = float(fc)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat_flex.tag, self.mat_shear.tag,
                            self.mat_axial.tag, self.lp1, self.lp2, self.lr, self.fc]
        self.to_process(osi)


class DispBeamColumn3dID(ElementBase):
    """
    The DispBeamColumn3dID Element Class
    
    Create a displacement-based beam-column element for 3D problems (ndm=3, ndf=6) that is identical to dispBeamColumn
    but uses the dispBeamColumn3dID element implementation. There is no 2D version.
    """
    op_type = 'dispBeamColumn3dID'

    def __init__(self, osi, ele_nodes, transf, integration, c_mass=False, mass: float=None):
        """
        Initial method for DispBeamColumn3dID

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        c_mass: bool
            Use a consistent mass matrix (``-cMass``) (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.DispBeamColumn3dID(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.c_mass:
            self._parameters += ['-cMass']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class DispBeamColumnAsym(ElementBase):
    """
    The DispBeamColumnAsym Element Class
    
    Create a displacement-based beam-column element for 3D problems (ndm=3, ndf=6) with an optional offset of the shear
    center from the centroid of the section (asymmetric sections).
    """
    op_type = 'dispBeamColumnAsym'

    def __init__(self, osi, ele_nodes, transf, integration, c_mass=False, mass: float=None, shear_center: list=None):
        """
        Initial method for DispBeamColumnAsym

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        c_mass: bool
            Use a consistent mass matrix (``-cMass``) (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)
        shear_center: list, optional
            Coordinates ``[ys, zs]`` of the shear center with respect to the centroid (``-shearCenter``) (optional,
            default = [0.0, 0.0])

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.DispBeamColumnAsym(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08,
        >>>     shear_center=[0.02, 0.01])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        self.shear_center = shear_center
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.c_mass:
            self._parameters += ['-cMass']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        if self.shear_center is not None:
            self._parameters += ['-shearCenter', *self.shear_center]
        self.to_process(osi)


class DispBeamColumnNL(ElementBase):
    """
    The DispBeamColumnNL Element Class
    
    Create a displacement-based beam-column element that includes geometric nonlinearity (2D with ndm=2, ndf=3, or 3D
    with ndm=3, ndf=6, chosen by the model dimension).
    """
    op_type = 'dispBeamColumnNL'

    def __init__(self, osi, ele_nodes, transf, integration, c_mass=False, mass: float=None):
        """
        Initial method for DispBeamColumnNL

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        c_mass: bool
            Use a consistent mass matrix (``-cMass``) (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.DispBeamColumnNL(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.c_mass:
            self._parameters += ['-cMass']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class DispBeamColumnThermal(ElementBase):
    """
    The DispBeamColumnThermal Element Class
    
    Create a displacement-based beam-column element for thermal (fire) analysis, to be used with thermal sections and
    thermal load patterns. Both 2D and 3D models are chosen by the model dimension; only ``-mass`` is read by the
    parser.
    """
    op_type = 'dispBeamColumnThermal'

    def __init__(self, osi, ele_nodes, transf, integration, mass: float=None):
        """
        Initial method for DispBeamColumnThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.DispBeamColumnThermal(osi, ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class DispBeamColumnWarping(ElementBase):
    """
    The DispBeamColumnWarping Element Class
    
    Create a displacement-based beam-column element for 3D problems with warping degrees of freedom (ndm=3, ndf=7,
    requires a Corotational transformation).
    """
    op_type = 'dispBeamColumnWarping'

    def __init__(self, osi, ele_nodes, transf, integration, c_mass=False, mass: float=None):
        """
        Initial method for DispBeamColumnWarping

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        c_mass: bool
            Use a consistent mass matrix (``-cMass``) (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> osi.to_process('model', ['BasicBuilder', '-ndm', 3, '-ndf', 7])
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Corotational3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.DispBeamColumnWarping(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.c_mass:
            self._parameters += ['-cMass']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class DispBeamColumnWithSensitivity(ElementBase):
    """
    The DispBeamColumnWithSensitivity Element Class
    
    Create a displacement-based beam-column element that supports sensitivity analysis (2D or 3D chosen by the model
    dimension); only ``-mass`` is read by the parser.
    """
    op_type = 'dispBeamColumnWithSensitivity'

    def __init__(self, osi, ele_nodes, transf, integration, mass: float=None):
        """
        Initial method for DispBeamColumnWithSensitivity

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.DispBeamColumnWithSensitivity(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class TimoshenkoBeamColumn(ElementBase):
    """
    The TimoshenkoBeamColumn Element Class
    
    Create a distributed-plasticity, displacement-based Timoshenko beam-column element (2D with ndm=2, ndf=3, or 3D with
    ndm=3, ndf=6, chosen by the model dimension). The sections must include shear deformations.
    """
    op_type = 'timoshenkoBeamColumn'

    def __init__(self, osi, ele_nodes, transf, integration, c_mass=False, mass: float=None):
        """
        Initial method for TimoshenkoBeamColumn

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        c_mass: bool
            Use a consistent mass matrix (``-cMass``) (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5, g_mod=8.0e7, alpha_y=0.833)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.TimoshenkoBeamColumn(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.c_mass:
            self._parameters += ['-cMass']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ForceBeamColumnCBDI(ElementBase):
    """
    The ForceBeamColumnCBDI Element Class
    
    Create a force-based beam-column element that uses the curvature-based displacement interpolation (CBDI) to compute
    the displacements along the element (2D with ndm=2, ndf=3, or 3D with ndm=3, ndf=6).
    """
    op_type = 'forceBeamColumnCBDI'

    def __init__(self, osi, ele_nodes, transf, integration, max_iter: int=None, tol: float=None, shear=False, mass: float=None):
        """
        Initial method for ForceBeamColumnCBDI

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element compatibility (``-iter``)
        tol: float, optional
            Tolerance for satisfaction of element compatibility (``-iter``), required if ``max_iter`` is set
        shear: bool
            Include shear deformations (``-shear``) (optional, default = False)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.ForceBeamColumnCBDI(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, shear=True,
        >>>     mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.shear = shear
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.max_iter is not None:
            if self.tol is None:
                raise ValueError('Cannot set: max_iter and not: tol')
            self._parameters += ['-iter', self.max_iter, self.tol]
        elif self.tol is not None:
            raise ValueError('Cannot set: tol and not: max_iter')
        if self.shear:
            self._parameters += ['-shear']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ForceBeamColumnCSBDI(ElementBase):
    """
    The ForceBeamColumnCSBDI Element Class
    
    Create a force-based beam-column element that uses the curvature-shear based displacement interpolation (CSBDI),
    which always includes shear deformations (2D with ndm=2, ndf=3, or 3D with ndm=3, ndf=6).
    """
    op_type = 'forceBeamColumnCSBDI'

    def __init__(self, osi, ele_nodes, transf, integration, max_iter: int=None, tol: float=None, mass: float=None):
        """
        Initial method for ForceBeamColumnCSBDI

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element compatibility (``-iter``)
        tol: float, optional
            Tolerance for satisfaction of element compatibility (``-iter``), required if ``max_iter`` is set
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.ForceBeamColumnCSBDI(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.max_iter is not None:
            if self.tol is None:
                raise ValueError('Cannot set: max_iter and not: tol')
            self._parameters += ['-iter', self.max_iter, self.tol]
        elif self.tol is not None:
            raise ValueError('Cannot set: tol and not: max_iter')
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ForceBeamColumnThermal(ElementBase):
    """
    The ForceBeamColumnThermal Element Class
    
    Create a force-based beam-column element for thermal (fire) analysis (2D with ndm=2, ndf=3, or 3D with ndm=3,
    ndf=6). Only the 3D parser reads ``-iter`` (and ``-subdivide``); the 2D parser reads only ``-mass``.
    """
    op_type = 'forceBeamColumnThermal'

    def __init__(self, osi, ele_nodes, transf, integration, max_iter: int=None, tol: float=None, mass: float=None):
        """
        Initial method for ForceBeamColumnThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element compatibility (``-iter``)
        tol: float, optional
            Tolerance for satisfaction of element compatibility (``-iter``), required if ``max_iter`` is set
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.ForceBeamColumnThermal(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.max_iter is not None:
            if self.tol is None:
                raise ValueError('Cannot set: max_iter and not: tol')
            self._parameters += ['-iter', self.max_iter, self.tol]
        elif self.tol is not None:
            raise ValueError('Cannot set: tol and not: max_iter')
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ForceBeamColumnWarping(ElementBase):
    """
    The ForceBeamColumnWarping Element Class
    
    Create a force-based beam-column element with a warping degree of freedom (ndm=2, ndf=4, requires a Corotational
    transformation).
    """
    op_type = 'forceBeamColumnWarping'

    def __init__(self, osi, ele_nodes, transf, integration, max_iter: int=None, tol: float=None, mass: float=None):
        """
        Initial method for ForceBeamColumnWarping

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element compatibility (``-iter``)
        tol: float, optional
            Tolerance for satisfaction of element compatibility (``-iter``), required if ``max_iter`` is set
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=4)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Corotational2D(osi)
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.ForceBeamColumnWarping(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.max_iter is not None:
            if self.tol is None:
                raise ValueError('Cannot set: max_iter and not: tol')
            self._parameters += ['-iter', self.max_iter, self.tol]
        elif self.tol is not None:
            raise ValueError('Cannot set: tol and not: max_iter')
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ElasticForceBeamColumn(ElementBase):
    """
    The ElasticForceBeamColumn Element Class
    
    Create a force-based beam-column element with elastic response of the sections (2D with ndm=2, ndf=3, or 3D with
    ndm=3, ndf=6, chosen by the model dimension); only ``-mass`` is read by the parser.
    """
    op_type = 'elasticForceBeamColumn'

    def __init__(self, osi, ele_nodes, transf, integration, mass: float=None):
        """
        Initial method for ElasticForceBeamColumn

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.ElasticForceBeamColumn(osi, ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ElasticForceBeamColumnWarping(ElementBase):
    """
    The ElasticForceBeamColumnWarping Element Class
    
    Create an elastic force-based beam-column element with warping (ndm=2, and ndf=3 as required by the parser); only
    ``-mass`` is read by the parser.
    """
    op_type = 'elasticForceBeamColumnWarping'

    def __init__(self, osi, ele_nodes, transf, integration, mass: float=None):
        """
        Initial method for ElasticForceBeamColumnWarping

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.ElasticForceBeamColumnWarping(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class GradientInelasticBeamColumn(ElementBase):
    """
    The GradientInelasticBeamColumn Element Class
    
    Create a gradient inelastic force-based beam-column element (Sideris and Salehi, 2016) that regularizes softening
    response through a characteristic length (2D with ndm=2, ndf=3, or 3D with ndm=3, ndf=6).
    """
    op_type = 'gradientInelasticBeamColumn'

    def __init__(self, osi, ele_nodes, transf, integration, lc, const_h=False, max_iter: int=None, min_tol: float=None, max_tol: float=None, cor_control: list=None):
        """
        Initial method for GradientInelasticBeamColumn

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration` (its first, second and last sections are used for the end and interior
            sections, so the interior sections must all be the same)
        lc: float
            Characteristic length of the gradient inelastic formulation
        const_h: bool
            Use a constant (not variable) ``h`` in the gradient formulation (``-constH``)
        max_iter: int, optional
            Maximum number of iterations (``-iter``, default 50), set together with ``min_tol`` and ``max_tol``
        min_tol: float, optional
            Minimum tolerance (``-iter``, default 1e-10)
        max_tol: float, optional
            Maximum tolerance (``-iter``, default 1e-8)
        cor_control: list, optional
            List ``[max_eps_inc, max_phi_inc]`` of the maximum axial strain and curvature increments for the correction
            control (``-corControl``)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.GradientInelasticBeamColumn(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, lc=0.5, const_h=True, max_iter=50,
        >>>     min_tol=1e-10, max_tol=1e-8, cor_control=[0.01, 0.02])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.lc = float(lc)
        self.const_h = const_h
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if min_tol is None:
            self.min_tol = None
        else:
            self.min_tol = float(min_tol)
        if max_tol is None:
            self.max_tol = None
        else:
            self.max_tol = float(max_tol)
        self.cor_control = cor_control
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        self._parameters += [self.lc]
        if self.const_h:
            self._parameters += ['-constH']
        if self.max_iter is not None or self.min_tol is not None or self.max_tol is not None:
            if self.max_iter is None or self.min_tol is None or self.max_tol is None:
                raise ValueError('max_iter, min_tol and max_tol must all be set')
            self._parameters += ['-iter', self.max_iter, self.min_tol, self.max_tol]
        if self.cor_control is not None:
            self._parameters += ['-corControl', *self.cor_control]
        self.to_process(osi)


class MixedBeamColumn(ElementBase):
    """
    The MixedBeamColumn Element Class
    
    Create a mixed (three-field) force-displacement beam-column element (Alemdar and White, Scott) (2D with ndm=2,
    ndf=3, or 3D with ndm=3, ndf=6, chosen by the model dimension).
    """
    op_type = 'mixedBeamColumn'

    def __init__(self, osi, ele_nodes, transf, integration, mass: float=None, do_rayleigh: int=None, geom_nonlinear=False):
        """
        Initial method for MixedBeamColumn

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)
        do_rayleigh: int, optional
            Flag to include Rayleigh damping (``-doRayleigh``) (optional, default = 1)
        geom_nonlinear: bool
            Use geometric nonlinearity (``-geomNonlinear``) (optional, default = linear geometry)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.MixedBeamColumn(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08, do_rayleigh=1,
        >>>     geom_nonlinear=True)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if do_rayleigh is None:
            self.do_rayleigh = None
        else:
            self.do_rayleigh = int(do_rayleigh)
        self.geom_nonlinear = geom_nonlinear
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        if self.do_rayleigh is not None:
            self._parameters += ['-doRayleigh', self.do_rayleigh]
        if self.geom_nonlinear:
            self._parameters += ['-geomNonlinear']
        self.to_process(osi)


class MixedBeamColumnAsym(ElementBase):
    """
    The MixedBeamColumnAsym Element Class
    
    Create a mixed (three-field) beam-column element for 3D problems (ndm=3, ndf=6) with an optional offset of the shear
    center from the centroid (asymmetric sections).
    """
    op_type = 'mixedBeamColumnAsym'

    def __init__(self, osi, ele_nodes, transf, integration, c_mass=False, mass: float=None, shear_center: list=None, do_rayleigh: int=None, geom_linear=False):
        """
        Initial method for MixedBeamColumnAsym

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        transf: obj
            Object of transformation
        integration: obj
            Object of :func:`beamintegration`
        c_mass: bool
            Use a consistent mass matrix (``-cMass``) (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass density (per unit length), from which a lumped-mass matrix is formed (optional, default=0.0)
        shear_center: list, optional
            Coordinates ``[ys, zs]`` of the shear center with respect to the centroid (``-shearCenter``) (optional,
            default = [0.0, 0.0])
        do_rayleigh: int, optional
            Flag to include Rayleigh damping (``-doRayleigh``) (optional, default = 1)
        geom_linear: bool
            Use linear geometry (``-geomLinear``) (optional, default = geometric nonlinearity)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
        >>> integration = o3.beam_integration.Lobatto(osi, sec, 5)
        >>> o3.element.MixedBeamColumnAsym(osi,
        >>>     ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08,
        >>>     shear_center=[0.02, 0.01], do_rayleigh=1, geom_linear=True)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.transf = transf
        self.integration = integration
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        self.shear_center = shear_center
        if do_rayleigh is None:
            self.do_rayleigh = None
        else:
            self.do_rayleigh = int(do_rayleigh)
        self.geom_linear = geom_linear
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.transf.tag, self.integration.tag]
        if self.c_mass:
            self._parameters += ['-cMass']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        if self.shear_center is not None:
            self._parameters += ['-shearCenter', *self.shear_center]
        if self.do_rayleigh is not None:
            self._parameters += ['-doRayleigh', self.do_rayleigh]
        if self.geom_linear:
            self._parameters += ['-geomLinear']
        self.to_process(osi)


class ElasticBeamColumnWarping(ElementBase):
    """
    The ElasticBeamColumnWarping Element Class
    
    Create an elastic beam-column element with warping for 3D problems (ndm=3, ndf=7).
    """
    op_type = 'elasticBeamColumnWarping'

    def __init__(self, osi, ele_nodes, area, e_mod, g_mod, jxx, iy, iz, transf, cw, mass: float=None):
        """
        Initial method for ElasticBeamColumnWarping

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        g_mod: float
            Shear modulus
        jxx: float
            Torsional moment of inertia of cross section
        iy: float
            Second moment of area about the local y-axis
        iz: float
            Second moment of area about the local z-axis
        transf: obj
            Object of transformation (a Corotational transformation for ndf=7)
        cw: float
            Warping constant of the cross section
        mass: float, optional
            Element mass per unit length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> osi.to_process('model', ['BasicBuilder', '-ndm', 3, '-ndf', 7])
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Corotational3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> o3.element.ElasticBeamColumnWarping(osi,
        >>>     ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, g_mod=8.0e7, jxx=1.6e-4, iy=8.0e-5, iz=8.0e-5,
        >>>     transf=transf, cw=1.0e-7, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.g_mod = float(g_mod)
        self.jxx = float(jxx)
        self.iy = float(iy)
        self.iz = float(iz)
        self.transf = transf
        self.cw = float(cw)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.g_mod, self.jxx,
                            self.iy, self.iz, self.transf.tag, self.cw]
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class Elastic2dGNL(ElementBase):
    """
    The Elastic2dGNL Element Class
    
    Create a 2D (ndm=2, ndf=3) elastic beam-column element with geometric nonlinearity (updated Lagrangian formulation).
    The same parser is also registered as ``element2dGNL``.
    """
    op_type = 'elastic2dGNL'

    def __init__(self, osi, ele_nodes, area, e_mod, iz, linear):
        """
        Initial method for Elastic2dGNL

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        iz: float
            Second moment of area about the local z-axis
        linear: bool, optional
            Use a linear geometric formulation if True (optional, default = False, nonlinear geometry)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.Elastic2dGNL(osi, ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, linear=False)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.iz = float(iz)
        self.linear = linear
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.iz]
        if self.linear is not None:
            self._parameters += [int(self.linear)]
        self.to_process(osi)


class ModElasticBeam3D(ElementBase):
    """
    The ModElasticBeam3D Element Class
    
    Create a ModElasticBeam3d element: an elastic beam-column element with stiffness modifiers for 3D problems (ndm=3,
    ndf=6), the 3D counterpart of ModElasticBeam2D. It models an elastic element with stiffness-proportional damping and
    two end springs without stiffness-proportional damping (Zareian and Medina, 2010). The same parser is also
    registered as ``modElasticBeam3d``. In 2D the ``ModElasticBeam`` / ``modElasticBeam`` names dispatch to the parser
    of ModElasticBeam2D.
    """
    op_type = 'ModElasticBeam3d'

    def __init__(self, osi, ele_nodes, area, e_mod, g_mod, jxx, iy, iz, k11y, k33y, k44y, k11z, k33z, k44z, transf, c_mass=False, mass: float=None):
        """
        Initial method for ModElasticBeam3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        g_mod: float
            Shear modulus
        jxx: float
            Torsional moment of inertia of cross section
        iy: float
            Second moment of area about the local y-axis
        iz: float
            Second moment of area about the local z-axis
        k11y: float
            Stiffness modifier k11 for bending about the local y-axis
        k33y: float
            Stiffness modifier k33 for bending about the local y-axis
        k44y: float
            Stiffness modifier k44 for bending about the local y-axis
        k11z: float
            Stiffness modifier k11 for bending about the local z-axis
        k33z: float
            Stiffness modifier k33 for bending about the local z-axis
        k44z: float
            Stiffness modifier k44 for bending about the local z-axis
        transf: obj
            Object of transformation
        c_mass: bool
            To form consistent mass matrix (optional, default = lumped mass matrix)
        mass: float, optional
            Element mass per unit length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> o3.element.ModElasticBeam3D(osi,
        >>>     ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, g_mod=8.0e7, jxx=1.6e-4, iy=8.0e-5, iz=8.0e-5,
        >>>     k11y=1.1, k33y=1.1, k44y=1.1, k11z=1.1, k33z=1.1, k44z=1.1, transf=transf, c_mass=True, mass=0.08)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.g_mod = float(g_mod)
        self.jxx = float(jxx)
        self.iy = float(iy)
        self.iz = float(iz)
        self.k11y = float(k11y)
        self.k33y = float(k33y)
        self.k44y = float(k44y)
        self.k11z = float(k11z)
        self.k33z = float(k33z)
        self.k44z = float(k44z)
        self.transf = transf
        self.c_mass = c_mass
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.g_mod, self.jxx,
                            self.iy, self.iz, self.k11y, self.k33y, self.k44y, self.k11z, self.k33z, self.k44z,
                            self.transf.tag]
        if self.c_mass:
            self._parameters += ['-cMass']
        if self.mass is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ComponentElement(ElementBase):
    """
    The ComponentElement Element Class
    
    Create an elastic beam-column element with rotational springs (components) at its ends (2D with ndm=2, ndf=3, or 3D
    with ndm=3, ndf=6, chosen by the model dimension). The same parser is also registered as ``componentElement2d``.
    """
    op_type = 'componentElement'

    def __init__(self, osi, ele_nodes, area, e_mod, iz, transf, g_mod: float=None, jxx: float=None, iy: float=None, stiffness: list=None, hinges: list=None, rho: float=None, c_mass=False):
        """
        Initial method for ComponentElement

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        iz: float
            Second moment of area about the local z-axis
        transf: obj
            Object of transformation
        g_mod: float, optional
            Shear modulus (3D only, set together with ``jxx`` and ``iy``)
        jxx: float, optional
            Torsional moment of inertia of cross section (3D only)
        iy: float, optional
            Second moment of area about the local y-axis (3D only)
        stiffness: list, optional
            Rotational stiffnesses of the end springs (``-stiffness``): ``[k_i, k_j]`` in 2D or ``[kz_i, kz_j, ky_i,
            ky_j]`` in 3D. Either ``stiffness`` or ``hinges`` is required
        hinges: list, optional
            Uniaxial_material objects of the end springs: ``[mat_i, mat_j]`` in 2D or ``[mat_z_i, mat_z_j, mat_y_i,
            mat_y_j]`` in 3D. Either ``stiffness`` or ``hinges`` is required
        rho: float, optional
            Element mass per unit length (``-rho``) (optional, default = 0.0)
        c_mass: bool
            To form consistent mass matrix (``-cMass``) (optional, default = lumped mass matrix)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> transf = o3.geom_transf.Linear2D(osi, [])
        >>> mat = o3.uniaxial_material.Elastic(osi, 5.0e4)
        >>> o3.element.ComponentElement(osi,
        >>>     ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, transf=transf, hinges=[mat, mat], rho=0.08,
        >>>     c_mass=True)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.iz = float(iz)
        self.transf = transf
        if g_mod is None:
            self.g_mod = None
        else:
            self.g_mod = float(g_mod)
        if jxx is None:
            self.jxx = None
        else:
            self.jxx = float(jxx)
        if iy is None:
            self.iy = None
        else:
            self.iy = float(iy)
        self.stiffness = stiffness
        self.hinges = hinges
        if rho is None:
            self.rho = None
        else:
            self.rho = float(rho)
        self.c_mass = c_mass
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod]
        if self.g_mod is not None or self.jxx is not None or self.iy is not None:
            if self.g_mod is None or self.jxx is None or self.iy is None:
                raise ValueError('g_mod, jxx and iy must all be set (3D) or all be None (2D)')
            self._parameters += [self.g_mod, self.jxx, self.iy]
        self._parameters += [self.iz, self.transf.tag]
        if self.stiffness is not None:
            self._parameters += ['-stiffness', *self.stiffness]
        elif self.hinges is not None:
            self._parameters += [x.tag for x in self.hinges]
        else:
            raise ValueError('Either stiffness or hinges must be set')
        if self.rho is not None:
            self._parameters += ['-rho', self.rho]
        if self.c_mass:
            self._parameters += ['-cMass']
        self.to_process(osi)


class Pipe(ElementBase):
    """
    The Pipe Element Class
    
    Create a straight 3D (ndm=3, ndf=6) pipe element with temperature-dependent material properties, internal pressure
    and thermal loading. The same parser is also registered as ``pipe``. The material must be a 'Pipe' uniaxial_material
    and the section a 'Pipe' section.
    """
    op_type = 'Pipe'

    def __init__(self, osi, ele_nodes, pipe_mat, pipe_sec, t0: float=None, pressure: float=None, no_thermal_load=False, no_pressure_load=False):
        """
        Initial method for Pipe

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        pipe_mat: obj
            Object of the temperature-dependent 'Pipe' uniaxial_material
        pipe_sec: obj
            Object of the 'Pipe' section
        t0: float, optional
            Reference (stress-free) temperature (``-T0``) (optional, default = 0.0)
        pressure: float, optional
            Internal pressure (``-p``) (optional, default = 0.0)
        no_thermal_load: bool
            Ignore thermal loads (``-noThermalLoad``)
        no_pressure_load: bool
            Ignore pressure loads (``-noPressureLoad``)

        Examples
        --------
        >>> import o3seespy as o3
        >>> from types import SimpleNamespace
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [3, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> # no o3seespy wrapper for the Pipe section: create it with openseespy and wrap its tag
        >>> osi.n_mat += 1
        >>> pipe_mat = SimpleNamespace(tag=osi.n_mat)
        >>> osi.to_process('uniaxialMaterial', ['Pipe', pipe_mat.tag, 2, 20.0, 2.0e8, 0.3, 1.2e-5, 200.0, 1.9e8, 0.3, 1.3e-5])
        >>> osi.n_sect += 1
        >>> pipe_sec = SimpleNamespace(tag=osi.n_sect)
        >>> osi.to_process('section', ['Pipe', pipe_sec.tag, 0.1683, 0.0071])
        >>> o3.element.Pipe(osi,
        >>>     ele_nodes=ele_nodes, pipe_mat=pipe_mat, pipe_sec=pipe_sec, t0=20.0, pressure=1.0e3,
        >>>     no_thermal_load=False, no_pressure_load=False)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.pipe_mat = pipe_mat
        self.pipe_sec = pipe_sec
        if t0 is None:
            self.t0 = None
        else:
            self.t0 = float(t0)
        if pressure is None:
            self.pressure = None
        else:
            self.pressure = float(pressure)
        self.no_thermal_load = no_thermal_load
        self.no_pressure_load = no_pressure_load
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.pipe_mat.tag, self.pipe_sec.tag]
        if self.t0 is not None:
            self._parameters += ['-T0', self.t0]
        if self.pressure is not None:
            self._parameters += ['-p', self.pressure]
        if self.no_thermal_load:
            self._parameters += ['-noThermalLoad']
        if self.no_pressure_load:
            self._parameters += ['-noPressureLoad']
        self.to_process(osi)


class CurvedPipe(ElementBase):
    """
    The CurvedPipe Element Class
    
    Create a curved 3D (ndm=3, ndf=6) pipe element (circular arc about a given center of curvature) with temperature-
    dependent material properties, internal pressure and thermal loading. The material must be a 'Pipe'
    uniaxial_material and the section a 'Pipe' section.
    """
    op_type = 'CurvedPipe'

    def __init__(self, osi, ele_nodes, pipe_mat, pipe_sec, center, t0: float=None, pressure: float=None, tol_wall: float=None, ti=False, no_thermal_load=False, no_pressure_load=False):
        """
        Initial method for CurvedPipe

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        pipe_mat: obj
            Object of the temperature-dependent 'Pipe' uniaxial_material
        pipe_sec: obj
            Object of the 'Pipe' section
        center: list
            Coordinates ``[xc, yc, zc]`` of the center of curvature of the pipe axis
        t0: float, optional
            Reference (stress-free) temperature (``-T0``) (optional, default = 0.0)
        pressure: float, optional
            Internal pressure (``-p``) (optional, default = 0.0)
        tol_wall: float, optional
            Tolerance on the wall thickness for dimensional checks, between 0 and 1 (``-tolWall``) (optional, default =
            0.1)
        ti: bool
            Use the interior (``-TI``) option
        no_thermal_load: bool
            Ignore thermal loads (``-noThermalLoad``)
        no_pressure_load: bool
            Ignore pressure loads (``-noPressureLoad``)

        Examples
        --------
        >>> import o3seespy as o3
        >>> from types import SimpleNamespace
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[1, 0, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> # no o3seespy wrapper for the Pipe section: create it with openseespy and wrap its tag
        >>> osi.n_mat += 1
        >>> pipe_mat = SimpleNamespace(tag=osi.n_mat)
        >>> osi.to_process('uniaxialMaterial', ['Pipe', pipe_mat.tag, 2, 20.0, 2.0e8, 0.3, 1.2e-5, 200.0, 1.9e8, 0.3, 1.3e-5])
        >>> osi.n_sect += 1
        >>> pipe_sec = SimpleNamespace(tag=osi.n_sect)
        >>> osi.to_process('section', ['Pipe', pipe_sec.tag, 0.1683, 0.0071])
        >>> o3.element.CurvedPipe(osi,
        >>>     ele_nodes=ele_nodes, pipe_mat=pipe_mat, pipe_sec=pipe_sec, center=[0.0, 0.0, 0.0], t0=20.0,
        >>>     pressure=1.0e3, tol_wall=0.1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.pipe_mat = pipe_mat
        self.pipe_sec = pipe_sec
        self.center = center
        if t0 is None:
            self.t0 = None
        else:
            self.t0 = float(t0)
        if pressure is None:
            self.pressure = None
        else:
            self.pressure = float(pressure)
        if tol_wall is None:
            self.tol_wall = None
        else:
            self.tol_wall = float(tol_wall)
        self.ti = ti
        self.no_thermal_load = no_thermal_load
        self.no_pressure_load = no_pressure_load
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.pipe_mat.tag, self.pipe_sec.tag,
                            *self.center]
        if self.t0 is not None:
            self._parameters += ['-T0', self.t0]
        if self.pressure is not None:
            self._parameters += ['-p', self.pressure]
        if self.tol_wall is not None:
            self._parameters += ['-tolWall', self.tol_wall]
        if self.ti:
            self._parameters += ['-TI']
        if self.no_thermal_load:
            self._parameters += ['-noThermalLoad']
        if self.no_pressure_load:
            self._parameters += ['-noPressureLoad']
        self.to_process(osi)


class Inelastic2dYS01(ElementBase):
    """
    The Inelastic2dYS01 Element Class
    
    Create a 2D (ndm=2, ndf=3) updated-Lagrangian inelastic beam-column element with yield surfaces at both ends (yield-
    surface plasticity).
    """
    op_type = 'inelastic2dYS01'

    def __init__(self, osi, ele_nodes, area, e_mod, iz, ys1, ys2, rf_algo):
        """
        Initial method for Inelastic2dYS01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        iz: float
            Second moment of area about the local z-axis
        ys1: obj
            Object of the yield surface at end i (yieldSurface_BC)
        ys2: obj
            Object of the yield surface at end j (yieldSurface_BC)
        rf_algo: int
            Return-mapping (restoring force) algorithm flag, -1 for the default

        Examples
        --------
        >>> import o3seespy as o3
        >>> from types import SimpleNamespace
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> # no o3seespy wrapper or openseespy command exists for a yield surface: stand-in with a tag only
        >>> ys = SimpleNamespace(tag=1)
        >>> o3.element.Inelastic2dYS01(osi,
        >>>     ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, ys1=ys, ys2=ys, rf_algo=-1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.iz = float(iz)
        self.ys1 = ys1
        self.ys2 = ys2
        self.rf_algo = int(rf_algo)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.iz,
                            self.ys1.tag, self.ys2.tag, self.rf_algo]
        self.to_process(osi)


class Inelastic2dYS02(ElementBase):
    """
    The Inelastic2dYS02 Element Class
    
    Create a 2D (ndm=2, ndf=3) updated-Lagrangian inelastic beam-column element with yield surfaces and a cyclic model
    at both ends.
    """
    op_type = 'inelastic2dYS02'

    def __init__(self, osi, ele_nodes, area, e_mod, iz, ys1, ys2, cyc_type, delp_max, alfa, beta):
        """
        Initial method for Inelastic2dYS02

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        area: float
            Cross-sectional area of element
        e_mod: float
            Young's modulus
        iz: float
            Second moment of area about the local z-axis
        ys1: obj
            Object of the yield surface at end i (yieldSurface_BC)
        ys2: obj
            Object of the yield surface at end j (yieldSurface_BC)
        cyc_type: int
            Tag of the cyclic model (ysEvolutionModel / cyclic model) object
        delp_max: float
            Maximum plastic displacement increment
        alfa: float
            Plastic modulus parameter alfa
        beta: float
            Plastic modulus parameter beta

        Examples
        --------
        >>> import o3seespy as o3
        >>> from types import SimpleNamespace
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> # no o3seespy wrapper or openseespy command exists for a yield surface: stand-in with a tag only
        >>> ys = SimpleNamespace(tag=1)
        >>> o3.element.Inelastic2dYS02(osi,
        >>>     ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, ys1=ys, ys2=ys, cyc_type=1, delp_max=0.01,
        >>>     alfa=0.1, beta=0.1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.area = float(area)
        self.e_mod = float(e_mod)
        self.iz = float(iz)
        self.ys1 = ys1
        self.ys2 = ys2
        self.cyc_type = int(cyc_type)
        self.delp_max = float(delp_max)
        self.alfa = float(alfa)
        self.beta = float(beta)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.area, self.e_mod, self.iz,
                            self.ys1.tag, self.ys2.tag, self.cyc_type, self.delp_max, self.alfa, self.beta]
        self.to_process(osi)


class Inelastic2dYS03(ElementBase):
    """
    The Inelastic2dYS03 Element Class
    
    Create a 2D (ndm=2, ndf=3) updated-Lagrangian inelastic beam-column element with yield surfaces at both ends and
    different areas and moments of inertia for the two loading directions.
    """
    op_type = 'inelastic2dYS03'

    def __init__(self, osi, ele_nodes, a_tens, a_comp, e_mod, i_pos, i_neg, ys1, ys2, rf_algo):
        """
        Initial method for Inelastic2dYS03

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        a_tens: float
            Cross-sectional area in tension
        a_comp: float
            Cross-sectional area in compression
        e_mod: float
            Young's modulus
        i_pos: float
            Second moment of area for positive curvature
        i_neg: float
            Second moment of area for negative curvature
        ys1: obj
            Object of the yield surface at end i (yieldSurface_BC)
        ys2: obj
            Object of the yield surface at end j (yieldSurface_BC)
        rf_algo: int
            Return-mapping (restoring force) algorithm flag, -1 for the default

        Examples
        --------
        >>> import o3seespy as o3
        >>> from types import SimpleNamespace
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [3, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> # no o3seespy wrapper or openseespy command exists for a yield surface: stand-in with a tag only
        >>> ys = SimpleNamespace(tag=1)
        >>> o3.element.Inelastic2dYS03(osi,
        >>>     ele_nodes=ele_nodes, a_tens=0.01, a_comp=0.01, e_mod=2.0e8, i_pos=8.0e-5, i_neg=8.0e-5, ys1=ys,
        >>>     ys2=ys, rf_algo=-1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.a_tens = float(a_tens)
        self.a_comp = float(a_comp)
        self.e_mod = float(e_mod)
        self.i_pos = float(i_pos)
        self.i_neg = float(i_neg)
        self.ys1 = ys1
        self.ys2 = ys2
        self.rf_algo = int(rf_algo)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.a_tens, self.a_comp, self.e_mod,
                            self.i_pos, self.i_neg, self.ys1.tag, self.ys2.tag, self.rf_algo]
        self.to_process(osi)


class MEFI(ElementBase):
    """
    The MEFI Element Class
    
    Create a 2D (ndm=2, ndf=3) Membrane Element with Fiber Interaction (MEFI) for modelling RC walls, a four-node
    element with ``m`` fibers across the wall length.
    """
    op_type = 'MEFI'

    def __init__(self, osi, ele_nodes, m, widths, secs):
        """
        Initial method for MEFI

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of four element nodes: bottom-left, bottom-right, top-right, top-left
        m: int
            Number of fibers (macro-fibers)
        widths: list
            A list of ``m`` fiber widths (their sum must equal the element width)
        secs: list
            A list of ``m`` section objects (section force-deformation) of the fibers

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 2], [0, 2]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> sec = o3.section.Elastic2D(osi, 3.0e7, 0.2, 1.0e-3, g_mod=1.25e7, alpha_y=0.833)
        >>> o3.element.MEFI(osi, ele_nodes=ele_nodes, m=2, widths=[0.5, 0.5], secs=[sec, sec])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.m = int(m)
        self.widths = widths
        self.secs = secs
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.m, '-width', *self.widths,
                            '-sec', *[x.tag for x in self.secs]]
        self.to_process(osi)


class ESFI(ElementBase):
    """
    The ESFI Element Class
    
    Create a 2D (ndm=2, ndf=3) Efficient Shear-Flexure Interaction Multiple-Vertical-Line-Element Model (E-SFI-MVLEM,
    Kolozvari et al.) for RC walls. In 2D the names ``E_SFI`` and ``E_SFI_MVLEM`` use this parser; in 3D ``E_SFI_MVLEM``
    and ``E_SFI_MVLEM_3D`` use a different parser (see ESFIMVLEM3D), so they are not the same.
    """
    op_type = 'E_SFI'

    def __init__(self, osi, ele_nodes, m, c, thick, widths, mats):
        """
        Initial method for ESFI

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes (from bottom to top, the wall must be vertical along y)
        m: int
            Number of element macro-fibers
        c: float
            Location of center of rotation from the inode, ``c`` = 0.4 (recommended)
        thick: list
            A list of ``m`` macro-fiber thicknesses
        widths: list
            A list of ``m`` macro-fiber widths
        mats: list
            A list of ``m`` nd_material objects of the macro-fibers (plane stress)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 2]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> mats = [o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2), o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2)]
        >>> o3.element.ESFI(osi, ele_nodes=ele_nodes, m=2, c=0.4, thick=[0.2, 0.2], widths=[0.5, 0.5], mats=mats)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.m = int(m)
        self.c = float(c)
        self.thick = thick
        self.widths = widths
        self.mats = mats
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.m, self.c, '-thick', *self.thick,
                            '-width', *self.widths, '-mat', *[x.tag for x in self.mats]]
        self.to_process(osi)


class ESFIMVLEM3D(ElementBase):
    """
    The ESFIMVLEM3D Element Class
    
    Create a 3D (ndm=3, ndf=6) four-node Efficient Shear-Flexure Interaction MVLEM element (E-SFI-MVLEM-3D, Kolozvari et
    al.) for RC walls. The same parser is registered as ``E_SFI_MVLEM`` when ndm=3 (in 2D that name uses the ESFI
    parser).
    """
    op_type = 'E_SFI_MVLEM_3D'

    def __init__(self, osi, ele_nodes, m, thick, widths, mats, c: float=None, thick_mod: float=None, poisson: float=None, density: float=None, eave: float=None):
        """
        Initial method for ESFIMVLEM3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of four element nodes: bottom-left, bottom-right, top-left, top-right
        m: int
            Number of element macro-fibers
        thick: list
            A list of ``m`` macro-fiber thicknesses
        widths: list
            A list of ``m`` macro-fiber widths
        mats: list
            A list of ``m`` nd_material objects of the macro-fibers (plane stress)
        c: float, optional
            Location of center of rotation (``-CoR``) (optional, default = 0.4)
        thick_mod: float, optional
            Out-of-plane thickness modification factor (``-ThickMod``) (optional, default = 0.63)
        poisson: float, optional
            Poisson's ratio of the concrete for the out-of-plane behaviour (``-Poisson``) (optional, default = 0.25)
        density: float, optional
            Wall density (``-Density``) (optional, default = 0.0)
        eave: float, optional
            Average Young's modulus for the out-of-plane behaviour (``-Eave``). If not given, it is taken from the
            (FSAM) materials

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> coords = [[0, 0, 0], [1, 0, 0], [0, 2, 0], [1, 2, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> mats = [o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2), o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2)]
        >>> o3.element.ESFIMVLEM3D(osi,
        >>>     ele_nodes=ele_nodes, m=2, thick=[0.2, 0.2], widths=[0.5, 0.5], mats=mats, c=0.4, thick_mod=0.63,
        >>>     poisson=0.25, density=2.4, eave=3.0e7)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.m = int(m)
        self.thick = thick
        self.widths = widths
        self.mats = mats
        if c is None:
            self.c = None
        else:
            self.c = float(c)
        if thick_mod is None:
            self.thick_mod = None
        else:
            self.thick_mod = float(thick_mod)
        if poisson is None:
            self.poisson = None
        else:
            self.poisson = float(poisson)
        if density is None:
            self.density = None
        else:
            self.density = float(density)
        if eave is None:
            self.eave = None
        else:
            self.eave = float(eave)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.m, '-thick', *self.thick,
                            '-width', *self.widths, '-mat', *[x.tag for x in self.mats]]
        if self.c is not None:
            self._parameters += ['-CoR', self.c]
        if self.thick_mod is not None:
            self._parameters += ['-ThickMod', self.thick_mod]
        if self.poisson is not None:
            self._parameters += ['-Poisson', self.poisson]
        if self.density is not None:
            self._parameters += ['-Density', self.density]
        if self.eave is not None:
            self._parameters += ['-Eave', self.eave]
        self.to_process(osi)
