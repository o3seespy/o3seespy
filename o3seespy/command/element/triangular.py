from o3seespy.command.element.base_element import ElementBase


class Tri31(ElementBase):
    """
    The Tri31 Element Class
    
    This command is used to construct a constant strain triangular element (Tri31) which uses three nodes and one
    integration points.

    
    """
    op_type = 'Tri31'

    def __init__(self, osi, ele_nodes, thick, otype, mat, pressure, rho, b1, b2):
        """
        Initial method for Tri31

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of three element nodes in counter-clockwise order
        thick: float
            Element thickness
        otype: str
            String representing material behavior. the type parameter can be either ``'planestrain'`` or
            ``'planestress'``
        mat: obj
            Object of ndmaterial
        pressure: float
            Surface pressure (optional, default = 0.0)
        rho: float
            Element mass density (per unit volume) from which a lumped element mass matrix is computed (optional,
            default=0.0)
        b1: float
            Constant body forces defined in the domain (optional, default=0.0)
        b2: float
            Constant body forces defined in the domain (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
        >>> mat = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
        >>> o3.element.Tri31(osi, ele_nodes=ele_nodes, thick=1.0, otype=o3.cc.PLANE_STRAIN, mat=mat, pressure=1.0, rho=1.0, b1=1.0, b2=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.thick = float(thick)
        self.otype = otype
        self.mat = mat
        self.pressure = float(pressure)
        self.rho = float(rho)
        self.b1 = float(b1)
        self.b2 = float(b2)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.thick, self.otype, self.mat.tag, self.pressure, self.rho, self.b1, self.b2]
        self.to_process(osi)


class ASDShellT3(ElementBase):
    """
    The ASDShellT3 Element Class

    This command is used to construct an ASDShellT3 element object, a three-node general-purpose triangular shell
    element with six degrees of freedom per node. Optionally the element can use a corotational formulation for
    large displacements.

    """
    op_type = 'ASDShellT3'

    def __init__(self, osi, ele_nodes, sec, corotational=False, reduced_integration=False, drilling_nl=False, local_x=None):
        """
        Initial method for ASDShellT3

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of three element nodes in counter-clockwise order
        sec: obj
            Object of a previously-defined section (e.g. ElasticMembranePlateSection, PlateFiber or
            LayeredShell)
        corotational: bool, optional
            If True use the corotational formulation (flag ``-corotational``)
        reduced_integration: bool, optional
            If True use reduced integration (flag ``-reducedIntegration``)
        drilling_nl: bool, optional
            If True use the non-linear drilling DOF formulation (flag ``-drillingNL``), only used with
            reduced_integration
        local_x: list, optional
            Components of the vector defining the local x axis (flag ``-local``)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
        >>> o3.element.ASDShellT3(osi, ele_nodes=ele_nodes, sec=sec)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.sec = sec
        self.corotational = corotational
        self.reduced_integration = reduced_integration
        self.drilling_nl = drilling_nl
        self.local_x = None if local_x is None else [float(x) for x in local_x]
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.sec.tag]
        if self.corotational:
            self._parameters.append('-corotational')
        if self.reduced_integration:
            self._parameters.append('-reducedIntegration')
        if self.drilling_nl:
            self._parameters.append('-drillingNL')
        if self.local_x is not None:
            self._parameters += ['-local', *self.local_x]
        self.to_process(osi)

class ShellNLDKGTThermal(ElementBase):
    """
    The ShellNLDKGTThermal Element Class

    This command is used to construct a ShellNLDKGTThermal element object, a three-node geometrically non-linear
    triangular shell element based on the DKGT formulation that can carry thermal actions.

    """
    op_type = 'ShellNLDKGTThermal'

    def __init__(self, osi, ele_nodes, sec):
        """
        Initial method for ShellNLDKGTThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of three element nodes in counter-clockwise order
        sec: obj
            Object of a previously-defined section (e.g. ElasticMembranePlateSection or a layered shell section)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
        >>> o3.element.ShellNLDKGTThermal(osi, ele_nodes=ele_nodes, sec=sec)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.sec = sec
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.sec.tag]
        self.to_process(osi)

class Tri6n(ElementBase):
    """
    The Tri6n Element Class

    This command is used to construct a six-node triangular (SixNodeTri) element object with a quadratic
    isoparametric formulation.

    """
    op_type = 'tri6n'

    def __init__(self, osi, ele_nodes, thick, otype, mat, pressure=0.0, rho=0.0, b1=0.0, b2=0.0):
        """
        Initial method for Tri6n

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of six element nodes: three corner nodes in counter-clockwise order followed by the three
            mid-side nodes (node 4 between nodes 1-2, node 5 between 2-3 and node 6 between 3-1)
        thick: float
            Element thickness
        otype: str
            String representing material behavior. The type parameter can be either ``'PlaneStrain'`` or
            ``'PlaneStress'``
        mat: obj
            Object of ndmaterial
        pressure: float, optional
            Surface pressure (optional, default = 0.0)
        rho: float, optional
            Element mass density (per unit volume) from which a lumped element mass matrix is computed
            (optional, default=0.0)
        b1: float, optional
            Constant body forces defined in the domain (optional, default=0.0)
        b2: float, optional
            Constant body forces defined in the domain (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
        >>> coords = [[0, 0], [1, 0], [0, 1], [0.5, 0], [0.5, 0.5], [0, 0.5]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.Tri6n(osi, ele_nodes=ele_nodes, thick=1.0, otype='PlaneStrain', mat=mat)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.thick = float(thick)
        self.otype = otype
        self.mat = mat
        self.pressure = float(pressure)
        self.rho = float(rho)
        self.b1 = float(b1)
        self.b2 = float(b2)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.thick, self.otype, self.mat.tag, self.pressure, self.rho, self.b1, self.b2]
        self.to_process(osi)

class TriSurfaceLoad(ElementBase):
    """
    The TriSurfaceLoad Element Class

    This command is used to construct a TriSurfaceLoad element object, a three-node triangular surface element that
    applies a uniform pressure normal to its surface (written by J. A. Abell, UANDES).

    """
    op_type = 'TriSurfaceLoad'

    def __init__(self, osi, ele_nodes, pressure, rho_h=None):
        """
        Initial method for TriSurfaceLoad

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of three element nodes in counter-clockwise order
        pressure: float
            Surface pressure
        rho_h: float, optional
            Mass per unit area (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.TriSurfaceLoad(osi, ele_nodes=ele_nodes, pressure=10.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.pressure = float(pressure)
        self.rho_h = None if rho_h is None else float(rho_h)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.pressure]
        if self.rho_h is not None:
            self._parameters.append(self.rho_h)
        self.to_process(osi)

class MINI(ElementBase):
    """
    The MINI Element Class

    This command is used to construct a MINI element object, a two-dimensional PFEM triangle for incompressible
    fluid (OpenSees parses ``MINI`` with ``PFEMElement2Dmini``). It has three velocity nodes and an internal bubble
    node that the element creates itself; each velocity node needs a pressure node (``pressureConstraint``).

    """
    op_type = 'MINI'

    def __init__(self, osi, ele_nodes, rho, mu, b1, b2, thickness=None, kappa=None):
        """
        Initial method for MINI

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The three velocity nodes of the triangle, then the bubble node: an object with the ``tag`` of a node
            that does not exist yet (the element creates it)
        rho: float
            Fluid density
        mu: float
            Fluid viscosity
        b1: float
            Body force in x direction
        b2: float
            Body force in y direction
        thickness: float, optional
            Element thickness (OpenSees default 1.0)
        kappa: float, optional
            Bulk modulus of the fluid, requires ``thickness`` (OpenSees default -1, incompressible)

        Examples
        --------
        >>> import o3seespy as o3
        >>> from types import SimpleNamespace
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> for node in ele_nodes:
        >>>     osi.to_process('pressureConstraint', [node.tag, node.tag + 100])
        >>> ele_nodes.append(SimpleNamespace(tag=200))
        >>> o3.element.MINI(osi, ele_nodes=ele_nodes, rho=1000.0, mu=1.0e-3, b1=0.0, b2=-9.81, thickness=1.0, kappa=2.0e9)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.rho = float(rho)
        self.mu = float(mu)
        self.b1 = float(b1)
        self.b2 = float(b2)
        self.thickness = None if thickness is None else float(thickness)
        self.kappa = None if kappa is None else float(kappa)
        if self.kappa is not None and self.thickness is None:
            raise ValueError('kappa requires thickness')
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.rho, self.mu, self.b1, self.b2]
        if self.thickness is not None:
            self._parameters.append(self.thickness)
        if self.kappa is not None:
            self._parameters.append(self.kappa)
        self.to_process(osi)
