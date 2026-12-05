from o3seespy.command.element.base_element import ElementBase


def _flatten(vals):
    """Flatten a (nested) list of numbers, e.g. a matrix, into a flat list of floats"""
    out = []
    for v in vals:
        if hasattr(v, '__iter__'):
            out += _flatten(v)
        else:
            out.append(float(v))
    return out


class TwoNodeLink(ElementBase):
    """
    The TwoNodeLink Element Class
    
    This command is used to construct a twoNodeLink element object, which is defined by two nodes. The element can have
    zero or non-zero length. This element can have 1 to 6 degrees of freedom, where only the transverse and rotational
    degrees of freedom are coupled as long as the element has non-zero length. In addition, if the element length is
    larger than zero, the user can optionally specify how the P-Delta moments around the local x- and y-axis are
    distributed among a moment at node i, a moment at node j, and a shear couple. The sum of these three ratios
    is always equal to 1. In addition the shear center can be specified as a fraction of the element length
    from the iNode. The element does not contribute to the Rayleigh damping by default. If the element has
    non-zero length, the local x-axis is determined from the nodal geometry unless the optional x-axis
    vector is specified in which case the nodal geometry is ignored and the user-defined orientation
    is utilized. It is important to recognize that if this element has zero length, it does not
    consider the geometry as given by the nodal coordinates, but utilizes the user-defined
    orientation vectors to determine the directions of the springs.

    
    """
    op_type = 'twoNodeLink'

    def __init__(self, osi, ele_nodes, mats: list=None, dirs: list=None, p_delta_vals: list=None, shear_dist=None, do_rayleigh=False, orient: list=None, mass: float=None):
        """
        Initial method for TwoNodeLink

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        mats: list, optional
            A list of objects associated with previously-defined uniaxial_material objects
        dirs: list, optional
            A list material directions: * 2d-case: ``1`` , ``2`` - translations along local x,y axes; ``3`` - rotation
            about local z axis * 3d-case: ``1``, ``2``, ``3`` - translations along local x,y,z axes; ``4``, ``5``, ``6`` -
            rotations about local x,y,z axes
        p_delta_vals: list, optional
            P-delta moment contribution ratios, size of ratio vector is 2 for 2d-case and 4 for 3d-case (entries:
            ``[my_inode, my_jnode, mz_inode, mz_jnode]``) ``my_inode`` + ``my_jnode`` <= 1.0, ``mz_inode`` + ``mz_jnode`` <=
            1.0. remaining p-delta moments are resisted by shear couples. 
        shear_dist: None, optional
            
        do_rayleigh: bool
            To include rayleigh damping from the element (optional, default = no rayleigh damping contribution)
        orient: list, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> mats = [o3.uniaxial_material.Elastic(osi, 1.0),
        >>>         o3.uniaxial_material.Elastic(osi, 1.0)]
        >>> p_delta_vals = [0.5, 0.5]
        >>> o3.element.TwoNodeLink(osi, ele_nodes=ele_nodes, mats=mats, dirs=[1, 2], p_delta_vals=p_delta_vals)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        if mats is None:
            self.mats = None
        else:
            self.mats = [x.tag for x in mats]
        self.dirs = dirs
        self.p_delta_vals = p_delta_vals
        self.shear_dist = shear_dist
        self.do_rayleigh = do_rayleigh
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags]
        if getattr(self, 'mats') is not None:
            self._parameters += ['-mat', *self.mats]
        if getattr(self, 'dirs') is not None:
            self._parameters += ['-dir', *self.dirs]
        if getattr(self, 'p_delta_vals') is not None:
            self._parameters += ['-pDelta', *self.p_delta_vals]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', *self.shear_dist]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class TwoNodeLinkSection(ElementBase):
    """
    The TwoNodeLinkSection Element Class

    This command is used to construct a twoNodeLinkSection element object, which is defined by two nodes. The element
    can have zero or non-zero length. The element response is defined by a section object, where the section
    components (e.g. axial force, bending moment) are mapped to the element degrees of freedom. As for the
    TwoNodeLink element, the user can optionally specify the P-Delta moment contribution ratios, the shear
    center and the orientation of the element.
    """
    op_type = 'twoNodeLinkSection'

    def __init__(self, osi, ele_nodes, sec, orient: list=None, p_delta_vals: list=None, shear_dist: list=None, do_rayleigh=False, mass: float=None):
        """
        Initial method for TwoNodeLinkSection

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        sec: obj
            Object associated with previously-defined section
        orient: list, optional
            Orientation vectors, either ``[x1, x2, x3, y1, y2, y3]`` or only one vector of three values
        p_delta_vals: list, optional
            P-delta moment contribution ratios, size of ratio vector is 2 for 2d-case and 4 for 3d-case (entries:
            ``[my_inode, my_jnode, mz_inode, mz_jnode]``) ``my_inode`` + ``my_jnode`` <= 1.0, ``mz_inode`` + ``mz_jnode`` <=
            1.0. remaining p-delta moments are resisted by shear couples.
        shear_dist: list, optional
            Shear distances from node i as a fraction of the element length, size of vector is 1 for 2d-case and 2 for
            3d-case (default = 0.5)
        do_rayleigh: bool
            To include rayleigh damping from the element (optional, default = no rayleigh damping contribution)
        mass: float, optional
            Element mass (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> sec = o3.section.Elastic2D(osi, e_mod=1000.0, area=1.0, iz=1.0)
        >>> o3.element.TwoNodeLinkSection(osi, ele_nodes=ele_nodes, sec=sec, p_delta_vals=[0.5, 0.5], mass=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.sec = sec
        self.orient = orient
        self.p_delta_vals = p_delta_vals
        self.shear_dist = shear_dist
        self.do_rayleigh = do_rayleigh
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.sec.tag]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'p_delta_vals') is not None:
            self._parameters += ['-pDelta', *self.p_delta_vals]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', *self.shear_dist]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class LinearElasticSpring(ElementBase):
    """
    The LinearElasticSpring Element Class

    This command is used to construct a linearElasticSpring element object, which is defined by two nodes. The element
    can have zero or non-zero length. The response is defined by a (full) linear elastic stiffness matrix and an
    optional damping matrix, for the selected directions. The element does not contribute to the Rayleigh damping
    by default.
    """
    op_type = 'linearElasticSpring'

    def __init__(self, osi, ele_nodes, dirs: list, stif: list, orient: list=None, p_delta_vals: list=None, do_rayleigh=False, damp: list=None):
        """
        Initial method for LinearElasticSpring

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        dirs: list
            A list of directions: * 2d-case: ``1`` , ``2`` - translations along local x,y axes; ``3`` - rotation
            about local z axis * 3d-case: ``1``, ``2``, ``3`` - translations along local x,y,z axes; ``4``, ``5``, ``6`` -
            rotations about local x,y,z axes
        stif: list
            Stiffness matrix (n_dirs by n_dirs) as a list of rows, or as a flat list in row order
        orient: list, optional
            Orientation vectors, either ``[x1, x2, x3, y1, y2, y3]`` or only one vector of three values
        p_delta_vals: list, optional
            P-delta moment contribution ratios, size of ratio vector is 2 for 2d-case and 4 for 3d-case
        do_rayleigh: bool
            To include rayleigh damping from the element (optional, default = no rayleigh damping contribution)
        damp: list, optional
            Damping matrix (n_dirs by n_dirs) as a list of rows, or as a flat list in row order

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.LinearElasticSpring(osi, ele_nodes=ele_nodes, dirs=[1, 2], stif=[[1000.0, 0.0], [0.0, 500.0]])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.dirs = [int(x) for x in dirs]
        self.stif = _flatten(stif)
        self.orient = orient
        self.p_delta_vals = p_delta_vals
        self.do_rayleigh = do_rayleigh
        if damp is None:
            self.damp = None
        else:
            self.damp = _flatten(damp)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, '-dir', *self.dirs, '-stif', *self.stif]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'p_delta_vals') is not None:
            self._parameters += ['-pDelta', *self.p_delta_vals]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'damp') is not None:
            self._parameters += ['-damp', *self.damp]
        self.to_process(osi)


class Inerter(ElementBase):
    """
    The Inerter Element Class

    This command is used to construct an inerter element object, which is defined by two nodes. The element can have
    zero or non-zero length. The response is defined by an inertance matrix (force proportional to the relative
    acceleration of the two nodes) and an optional damping matrix, for the selected directions. The element does
    not contribute to the Rayleigh damping by default.
    """
    op_type = 'inerter'

    def __init__(self, osi, ele_nodes, dirs: list, inertance: list, orient: list=None, p_delta_vals: list=None, do_rayleigh=False, damp: list=None, mass: float=None):
        """
        Initial method for Inerter

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        dirs: list
            A list of directions: * 2d-case: ``1`` , ``2`` - translations along local x,y axes; ``3`` - rotation
            about local z axis * 3d-case: ``1``, ``2``, ``3`` - translations along local x,y,z axes; ``4``, ``5``, ``6`` -
            rotations about local x,y,z axes
        inertance: list
            Inertance matrix (n_dirs by n_dirs) as a list of rows, or as a flat list in row order
        orient: list, optional
            Orientation vectors, either ``[x1, x2, x3, y1, y2, y3]`` or only one vector of three values
        p_delta_vals: list, optional
            P-delta moment contribution ratios, size of ratio vector is 2 for 2d-case and 4 for 3d-case
        do_rayleigh: bool
            To include rayleigh damping from the element (optional, default = no rayleigh damping contribution)
        damp: list, optional
            Damping matrix (n_dirs by n_dirs) as a list of rows, or as a flat list in row order
        mass: float, optional
            Element mass (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.Inerter(osi, ele_nodes=ele_nodes, dirs=[1, 2], inertance=[[10.0, 0.0], [0.0, 10.0]])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.dirs = [int(x) for x in dirs]
        self.inertance = _flatten(inertance)
        self.orient = orient
        self.p_delta_vals = p_delta_vals
        self.do_rayleigh = do_rayleigh
        if damp is None:
            self.damp = None
        else:
            self.damp = _flatten(damp)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, '-dir', *self.dirs, '-inertance', *self.inertance]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'p_delta_vals') is not None:
            self._parameters += ['-pDelta', *self.p_delta_vals]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'damp') is not None:
            self._parameters += ['-damp', *self.damp]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class Actuator(ElementBase):
    """
    The Actuator Element Class

    This command is used to construct an actuator element object, a two-node truss-like element whose axial force is
    obtained from an experimental control system connected through a TCP (or UDP) socket. The connection is only
    established when the analysis starts.
    """
    op_type = 'actuator'

    def __init__(self, osi, ele_nodes, ea: float, ip_port: int, ssl=False, udp=False, do_rayleigh=False, rho: float=None):
        """
        Initial method for Actuator

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        ea: float
            Axial stiffness of the element
        ip_port: int
            IP port at which the server listens for the control system
        ssl: bool
            Use a secure socket (SSL), cannot be combined with ``udp``
        udp: bool
            Use a UDP socket instead of TCP, cannot be combined with ``ssl``
        do_rayleigh: bool
            To include rayleigh damping from the element (optional, default = no rayleigh damping contribution)
        rho: float, optional
            Mass per unit length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.Actuator(osi, ele_nodes=ele_nodes, ea=1000.0, ip_port=8090)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.ea = float(ea)
        self.ip_port = int(ip_port)
        self.ssl = ssl
        self.udp = udp
        self.do_rayleigh = do_rayleigh
        if rho is None:
            self.rho = None
        else:
            self.rho = float(rho)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.ea, self.ip_port]
        if getattr(self, 'ssl'):
            self._parameters += ['-ssl']
        if getattr(self, 'udp'):
            self._parameters += ['-udp']
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'rho') is not None:
            self._parameters += ['-rho', self.rho]
        self.to_process(osi)


class CorotActuator(ElementBase):
    """
    The CorotActuator Element Class

    This command is used to construct a corotational actuator element object, a two-node truss-like element whose
    axial force is obtained from an experimental control system connected through a TCP (or UDP) socket. The
    connection is only established when the analysis starts.
    """
    op_type = 'corotActuator'

    def __init__(self, osi, ele_nodes, ea: float, ip_port: int, ssl=False, udp=False, do_rayleigh=False, rho: float=None):
        """
        Initial method for CorotActuator

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        ea: float
            Axial stiffness of the element
        ip_port: int
            IP port at which the server listens for the control system
        ssl: bool
            Use a secure socket (SSL), cannot be combined with ``udp``
        udp: bool
            Use a UDP socket instead of TCP, cannot be combined with ``ssl``
        do_rayleigh: bool
            To include rayleigh damping from the element (optional, default = no rayleigh damping contribution)
        rho: float, optional
            Mass per unit length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.CorotActuator(osi, ele_nodes=ele_nodes, ea=1000.0, ip_port=8090)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.ea = float(ea)
        self.ip_port = int(ip_port)
        self.ssl = ssl
        self.udp = udp
        self.do_rayleigh = do_rayleigh
        if rho is None:
            self.rho = None
        else:
            self.rho = float(rho)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.ea, self.ip_port]
        if getattr(self, 'ssl'):
            self._parameters += ['-ssl']
        if getattr(self, 'udp'):
            self._parameters += ['-udp']
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'rho') is not None:
            self._parameters += ['-rho', self.rho]
        self.to_process(osi)


class Adapter(ElementBase):
    """
    The Adapter Element Class

    This command is used to construct an adapter element object, which is defined by an arbitrary number of nodes and
    a linear elastic stiffness matrix. The element exchanges displacements and forces with an experimental
    control system through a TCP (or UDP) socket (it opens a network connection).
    """
    op_type = 'adapter'

    def __init__(self, osi, ele_nodes, dofs: list, stif: list, ip_port: int, ssl=False, udp=False, do_rayleigh=False, mass: list=None):
        """
        Initial method for Adapter

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of element nodes
        dofs: list
            A list (one entry per node) of lists of the degrees of freedom of the node that are connected to the
            element (e.g. ``[[1, 2], [1, 2]]``)
        stif: list
            Initial stiffness matrix (n_dofs by n_dofs, where n_dofs is the total number of dofs) as a list of rows,
            or as a flat list in row order
        ip_port: int
            IP port at which the server listens for the control system
        ssl: bool
            Use a secure socket (SSL), cannot be combined with ``udp``
        udp: bool
            Use a UDP socket instead of TCP, cannot be combined with ``ssl``
        do_rayleigh: bool
            To include rayleigh damping from the element (optional, default = no rayleigh damping contribution)
        mass: list, optional
            Mass matrix (n_dofs by n_dofs) as a list of rows, or as a flat list in row order

        Examples
        --------
        >>> import o3seespy as o3
        >>> # Example is not run since the element opens a network connection
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> stif = [[1000.0, -1000.0], [-1000.0, 1000.0]]
        >>> o3.element.Adapter(osi, ele_nodes=ele_nodes, dofs=[[1], [1]], stif=stif, ip_port=8090)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.dofs = [[int(d) for d in x] for x in dofs]
        self.stif = _flatten(stif)
        self.ip_port = int(ip_port)
        self.ssl = ssl
        self.udp = udp
        self.do_rayleigh = do_rayleigh
        if mass is None:
            self.mass = None
        else:
            self.mass = _flatten(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, '-node', *self.ele_node_tags]
        for dofs_i in self.dofs:
            self._parameters += ['-dof', *dofs_i]
        self._parameters += ['-stif', *self.stif, self.ip_port]
        if getattr(self, 'ssl'):
            self._parameters += ['-ssl']
        if getattr(self, 'udp'):
            self._parameters += ['-udp']
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', *self.mass]
        self.to_process(osi)


class GenericClient(ElementBase):
    """
    The GenericClient Element Class

    This command is used to construct a generic client element object, which is defined by an arbitrary number of
    nodes. The element exchanges displacements and forces with an experimental control system (the server) through
    a TCP (or UDP) socket (it opens a network connection).
    """
    op_type = 'genericClient'

    def __init__(self, osi, ele_nodes, dofs: list, ip_port: int, ip_addr: str=None, ssl=False, udp=False, data_size: int=None, do_rayleigh: bool=None):
        """
        Initial method for GenericClient

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of element nodes
        dofs: list
            A list (one entry per node) of lists of the degrees of freedom of the node that are connected to the
            element (e.g. ``[[1, 2], [1, 2]]``)
        ip_port: int
            IP port of the server
        ip_addr: str, optional
            IP address of the server (optional, default = '127.0.0.1')
        ssl: bool
            Use a secure socket (SSL), cannot be combined with ``udp``
        udp: bool
            Use a UDP socket instead of TCP, cannot be combined with ``ssl``
        data_size: int, optional
            Size of the data exchanged with the server (optional, default = 256)
        do_rayleigh: bool, optional
            Include (True) or exclude (False) rayleigh damping from the element (optional, default = OpenSees default,
            which includes rayleigh damping)

        Examples
        --------
        >>> import o3seespy as o3
        >>> # Example is not run since the element opens a network connection
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.GenericClient(osi, ele_nodes=ele_nodes, dofs=[[1], [1]], ip_port=8090)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.dofs = [[int(d) for d in x] for x in dofs]
        self.ip_port = int(ip_port)
        self.ip_addr = ip_addr
        self.ssl = ssl
        self.udp = udp
        if data_size is None:
            self.data_size = None
        else:
            self.data_size = int(data_size)
        self.do_rayleigh = do_rayleigh
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, '-node', *self.ele_node_tags]
        for dofs_i in self.dofs:
            self._parameters += ['-dof', *dofs_i]
        self._parameters += ['-server', self.ip_port]
        if getattr(self, 'ip_addr') is not None:
            self._parameters += [self.ip_addr]
        if getattr(self, 'ssl'):
            self._parameters += ['-ssl']
        if getattr(self, 'udp'):
            self._parameters += ['-udp']
        if getattr(self, 'data_size') is not None:
            self._parameters += ['-dataSize', self.data_size]
        if getattr(self, 'do_rayleigh') is not None:
            self._parameters += ['-doRayleigh' if self.do_rayleigh else '-noRayleigh']
        self.to_process(osi)


class GenericCopy(ElementBase):
    """
    The GenericCopy Element Class

    This command is used to construct a generic copy element object, which is defined by an arbitrary number of nodes
    and a source element (typically a genericClient element). The copy element takes its response from the
    source element, such that the same experimental element can be connected to additional nodes.
    The number of nodes and degrees of freedom must match those of the source element.
    """
    op_type = 'genericCopy'

    def __init__(self, osi, ele_nodes, src_ele):
        """
        Initial method for GenericCopy

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of element nodes
        src_ele: obj
            Object associated with the previously-defined source element

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> mat = o3.uniaxial_material.Elastic(osi, 1000.0)
        >>> src_ele = o3.element.Truss(osi, ele_nodes=ele_nodes, big_a=1.0, mat=mat)
        >>> o3.element.GenericCopy(osi, ele_nodes=ele_nodes, src_ele=src_ele)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.src_ele = src_ele
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, '-node', *self.ele_node_tags, '-src', self.src_ele.tag]
        self.to_process(osi)
