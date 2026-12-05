from o3seespy.command.element.base_element import ElementBase


class SimpleContact2D(ElementBase):
    """
    The SimpleContact2D Element Class
    
    This command is used to construct a SimpleContact2D element object.

    
    """
    op_type = 'SimpleContact2D'

    def __init__(self, osi, i_node, j_node, c_node, l_node, mat, g_tol, f_tol):
        """
        Initial method for SimpleContact2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Retained nodes (-ndm 2 -ndf 2)
        j_node: obj
            Retained nodes (-ndm 2 -ndf 2)
        c_node: obj
            Constrained node (-ndm 2 -ndf 2)
        l_node: obj
            Lagrange multiplier node (-ndm 2 -ndf 2)
        mat: obj
            Unique integer object associated with previously-defined ndmaterial object
        g_tol: float
            Gap tolerance
        f_tol: float
            Force tolerance

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 0.0, 1.0)
        >>> c_node = o3.node.Node(osi, 0.0, 0.0)
        >>> l_node = o3.node.Node(osi, 0.0, 1.0)
        >>> mat = o3.nd_material.ContactMaterial2D(osi, mu=1.0, g_mod=1.0, c=1.0, t=1.0)
        >>> o3.element.SimpleContact2D(osi, i_node=i_node, j_node=j_node, c_node=c_node, l_node=l_node, mat=mat,
        >>>                            g_tol=1.0, f_tol=1.0)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.c_node = c_node
        self.l_node = l_node
        self.mat = mat
        self.g_tol = float(g_tol)
        self.f_tol = float(f_tol)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.c_node.tag, self.l_node.tag, self.mat.tag, self.g_tol, self.f_tol]
        self.to_process(osi)


class SimpleContact3D(ElementBase):
    """
    The SimpleContact3D Element Class
    
    This command is used to construct a SimpleContact3D element object.

    
    """
    op_type = 'SimpleContact3D'

    def __init__(self, osi, i_node, j_node, k_node, l_node, c_node, lagr_node, mat, g_tol, f_tol):
        """
        Initial method for SimpleContact3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Master nodes (-ndm 3 -ndf 3)
        j_node: obj
            Master nodes (-ndm 3 -ndf 3)
        k_node: obj
            Master nodes (-ndm 3 -ndf 3)
        l_node: obj
            Master nodes (-ndm 3 -ndf 3)
        c_node: obj
            Constrained node (-ndm 3 -ndf 3)
        lagr_node: obj
            Lagrange multiplier node (-ndm 3 -ndf 3)
        mat: obj
            Unique integer object associated with previously-defined ndmaterial object
        g_tol: float
            Gap tolerance
        f_tol: float
            Force tolerance

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 1.0, 0.0, 0.0)
        >>> k_node = o3.node.Node(osi, 1.0, 1.0, 0.0)
        >>> l_node = o3.node.Node(osi, 0.0, 1.0, 0.0)
        >>> c_node = o3.node.Node(osi, 0.5, 0.5, 0.0)
        >>> lagr_node = o3.node.Node(osi, 0.5, 0.5, 0.0)
        >>> mat = o3.nd_material.ContactMaterial3D(osi, mu=0.5, g_mod=1.0e5, c=0.0, t=0.0)
        >>> o3.element.SimpleContact3D(osi, i_node=i_node, j_node=j_node, k_node=k_node, l_node=l_node, c_node=c_node,
        >>>                            lagr_node=lagr_node, mat=mat, g_tol=1.0e-6, f_tol=1.0e-6)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.k_node = k_node
        self.l_node = l_node
        self.c_node = c_node
        self.lagr_node = lagr_node
        self.mat = mat
        self.g_tol = float(g_tol)
        self.f_tol = float(f_tol)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.k_node.tag, self.l_node.tag, self.c_node.tag, self.lagr_node.tag, self.mat.tag, self.g_tol, self.f_tol]
        self.to_process(osi)


class BeamContact2D(ElementBase):
    """
    The BeamContact2D Element Class
    
    This command is used to construct a BeamContact2D element object.

    
    """
    op_type = 'BeamContact2D'

    def __init__(self, osi, i_node, j_node, s_node, l_node, mat, width, g_tol, f_tol, c_flag):
        """
        Initial method for BeamContact2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Master nodes (-ndm 2 -ndf 3)
        j_node: obj
            Master nodes (-ndm 2 -ndf 3)
        s_node: obj
            Slave node (-ndm 2 -ndf 2)
        l_node: obj
            Lagrange multiplier node (-ndm 2 -ndf 2)
        mat: obj
            Unique integer object associated with previously-defined ndmaterial object
        width: float
            The width of the wall represented by the beam element in plane strain
        g_tol: float
            Gap tolerance
        f_tol: float
            Force  tolerance
        c_flag: int
            Optional initial contact flag

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 0.0, 1.0)
        >>> s_node = o3.node.Node(osi, 0.0, 1.0)
        >>> l_node = o3.node.Node(osi, 0.0, 1.0)
        >>> mat = o3.nd_material.ContactMaterial2D(osi, mu=1.0, g_mod=1.0, c=1.0, t=1.0)
        >>> o3.element.BeamContact2D(osi, i_node=i_node, j_node=j_node, s_node=s_node, l_node=l_node, mat=mat, width=1.0,
        >>>                          g_tol=1.0, f_tol=1.0, c_flag=1)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.s_node = s_node
        self.l_node = l_node
        self.mat = mat
        self.width = float(width)
        self.g_tol = float(g_tol)
        self.f_tol = float(f_tol)
        self.c_flag = int(c_flag)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.s_node.tag, self.l_node.tag, self.mat.tag, self.width, self.g_tol, self.f_tol, self.c_flag]
        self.to_process(osi)


class BeamContact3D(ElementBase):
    """
    The BeamContact3D Element Class
    
    This command is used to construct a BeamContact3D element object.

    
    """
    op_type = 'BeamContact3D'

    def __init__(self, osi, i_node, j_node, c_node, l_node, radius, crd_transf, mat, g_tol, f_tol, c_flag):
        """
        Initial method for BeamContact3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Master nodes (-ndm 3 -ndf 6)
        j_node: obj
            Master nodes (-ndm 3 -ndf 6)
        c_node: obj
            Constrained node (-ndm 3 -ndf 3)
        l_node: obj
            Lagrange multiplier node (-ndm 3 -ndf 3)
        radius: float
            Constant radius of circular beam associated with beam element
        crd_transf: obj
            Unique integer object associated with previously-defined geometrictransf object
        mat: obj
            Unique integer object associated with previously-defined ndmaterial object
        g_tol: float
            Gap tolerance
        f_tol: float
            Force tolerance
        c_flag: int
            Optional initial contact flag

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 1.0, 0.0, 0.0)
        >>> osi.reset_model_params(ndm=3, ndf=3)
        >>> c_node = o3.node.Node(osi, 0.5, 0.2, 0.0)
        >>> l_node = o3.node.Node(osi, 0.5, 0.3, 0.0)
        >>> osi.reset_model_params(ndm=3, ndf=6)
        >>> mat = o3.nd_material.ContactMaterial3D(osi, mu=0.5, g_mod=1.0e5, c=0.0, t=0.0)
        >>> crd_transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> o3.element.BeamContact3D(osi, i_node=i_node, j_node=j_node, c_node=c_node, l_node=l_node, radius=0.1,
        >>>                          crd_transf=crd_transf, mat=mat, g_tol=1.0e-6, f_tol=1.0e-6, c_flag=0)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.c_node = c_node
        self.l_node = l_node
        self.radius = float(radius)
        self.crd_transf = crd_transf
        self.mat = mat
        self.g_tol = float(g_tol)
        self.f_tol = float(f_tol)
        self.c_flag = int(c_flag)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.c_node.tag, self.l_node.tag, self.radius, self.crd_transf.tag, self.mat.tag, self.g_tol, self.f_tol, self.c_flag]
        self.to_process(osi)


class BeamEndContact3D(ElementBase):
    """
    The BeamEndContact3D Element Class
    
    This command is used to construct a BeamEndContact3D element object.

    
    """
    op_type = 'BeamEndContact3D'

    def __init__(self, osi, i_node, j_node, c_node, l_node, radius, g_tol, f_tol, c_flag):
        """
        Initial method for BeamEndContact3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Master node from the beam (-ndm 3 -ndf 6)
        j_node: obj
            The remaining node on the beam element with ``inode`` (-ndm 3 -ndf 6)
        c_node: obj
            Constrained node (-ndm 3 -ndf 3)
        l_node: obj
            Lagrange multiplier node (-ndm 3 -ndf 3)
        radius: float
            Radius of circular beam associated with beam element
        g_tol: float
            Gap tolerance
        f_tol: float
            Force tolerance
        c_flag: int
            Optional initial contact flag

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 0.0, 0.0, 1.0)
        >>> osi.reset_model_params(ndm=3, ndf=3)
        >>> c_node = o3.node.Node(osi, 0.0, 0.0, -0.001)
        >>> l_node = o3.node.Node(osi, 0.0, 0.0, -0.002)
        >>> o3.element.BeamEndContact3D(osi, i_node=i_node, j_node=j_node, c_node=c_node, l_node=l_node, radius=0.1,
        >>>                             g_tol=1.0e-6, f_tol=1.0e-6, c_flag=1)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.c_node = c_node
        self.l_node = l_node
        self.radius = float(radius)
        self.g_tol = float(g_tol)
        self.f_tol = float(f_tol)
        self.c_flag = int(c_flag)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.c_node.tag, self.l_node.tag, self.radius, self.g_tol, self.f_tol, self.c_flag]
        self.to_process(osi)


class BeamContact2Dp(ElementBase):
    """
    The BeamContact2Dp Element Class

    This command is used to construct a BeamContact2Dp element object (penalty formulation of BeamContact2D, no
    Lagrange multiplier node). Requires ndm=2, master (beam) nodes with ndf=3 and a secondary node with ndf=2.
    """
    op_type = 'BeamContact2Dp'

    def __init__(self, osi, i_node, j_node, s_node, mat, width, penalty, c_flag=None):
        """
        Initial method for BeamContact2Dp

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Master nodes (-ndm 2 -ndf 3)
        j_node: obj
            Master nodes (-ndm 2 -ndf 3)
        s_node: obj
            Secondary node (-ndm 2 -ndf 2)
        mat: obj
            Previously-defined ndmaterial object (contact material)
        width: float
            The width of the wall represented by the beam element in plane strain
        penalty: float
            Penalty parameter
        c_flag: int, optional
            Optional initial contact flag

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 1.0, 0.0)
        >>> osi.reset_model_params(ndm=2, ndf=2)
        >>> s_node = o3.node.Node(osi, 0.5, 0.1)
        >>> mat = o3.nd_material.ContactMaterial2D(osi, mu=0.5, g_mod=1.0e5, c=0.0, t=0.0)
        >>> o3.element.BeamContact2Dp(osi, i_node=i_node, j_node=j_node, s_node=s_node, mat=mat, width=0.2,
        >>>                           penalty=1.0e6)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.s_node = s_node
        self.mat = mat
        self.width = float(width)
        self.penalty = float(penalty)
        if c_flag is None:
            self.c_flag = None
        else:
            self.c_flag = int(c_flag)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.s_node.tag, self.mat.tag, self.width, self.penalty]
        if getattr(self, 'c_flag') is not None:
            self._parameters += [self.c_flag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


BeamContact2dp = BeamContact2Dp


class BeamContact3Dp(ElementBase):
    """
    The BeamContact3Dp Element Class

    This command is used to construct a BeamContact3Dp element object (penalty formulation of BeamContact3D, no
    Lagrange multiplier node). Requires ndm=3, master (beam) nodes with ndf=6 and a secondary node with ndf=3.
    """
    op_type = 'BeamContact3Dp'

    def __init__(self, osi, i_node, j_node, c_node, radius, crd_transf, mat, penalty, c_flag=None):
        """
        Initial method for BeamContact3Dp

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Master nodes (-ndm 3 -ndf 6)
        j_node: obj
            Master nodes (-ndm 3 -ndf 6)
        c_node: obj
            Constrained (secondary) node (-ndm 3 -ndf 3)
        radius: float
            Constant radius of circular beam associated with beam element
        crd_transf: obj
            Previously-defined geometric transformation object
        mat: obj
            Previously-defined ndmaterial object (contact material)
        penalty: float
            Penalty parameter
        c_flag: int, optional
            Optional initial contact flag

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 1.0, 0.0, 0.0)
        >>> osi.reset_model_params(ndm=3, ndf=3)
        >>> c_node = o3.node.Node(osi, 0.5, 0.2, 0.0)
        >>> osi.reset_model_params(ndm=3, ndf=6)
        >>> mat = o3.nd_material.ContactMaterial3D(osi, mu=0.5, g_mod=1.0e5, c=0.0, t=0.0)
        >>> crd_transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
        >>> o3.element.BeamContact3Dp(osi, i_node=i_node, j_node=j_node, c_node=c_node, radius=0.1,
        >>>                           crd_transf=crd_transf, mat=mat, penalty=1.0e6)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.c_node = c_node
        self.radius = float(radius)
        self.crd_transf = crd_transf
        self.mat = mat
        self.penalty = float(penalty)
        if c_flag is None:
            self.c_flag = None
        else:
            self.c_flag = int(c_flag)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.c_node.tag, self.radius, self.crd_transf.tag, self.mat.tag, self.penalty]
        if getattr(self, 'c_flag') is not None:
            self._parameters += [self.c_flag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


BeamContact3dp = BeamContact3Dp


class BeamEndContact3Dp(ElementBase):
    """
    The BeamEndContact3Dp Element Class

    This command is used to construct a BeamEndContact3Dp element object (penalty formulation of BeamEndContact3D,
    no Lagrange multiplier node). Requires ndm=3, beam nodes with ndf=6 and a constrained node with ndf=3.
    """
    op_type = 'BeamEndContact3Dp'

    def __init__(self, osi, i_node, j_node, c_node, radius, penalty, c_flag=None):
        """
        Initial method for BeamEndContact3Dp

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        i_node: obj
            Master node from the beam (-ndm 3 -ndf 6)
        j_node: obj
            The remaining node on the beam element with ``i_node`` (-ndm 3 -ndf 6)
        c_node: obj
            Constrained (secondary) node (-ndm 3 -ndf 3)
        radius: float
            Radius of circular beam associated with beam element
        penalty: float
            Penalty parameter
        c_flag: int, optional
            Optional initial contact flag

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> i_node = o3.node.Node(osi, 0.0, 0.0, 0.0)
        >>> j_node = o3.node.Node(osi, 0.0, 0.0, 1.0)
        >>> osi.reset_model_params(ndm=3, ndf=3)
        >>> c_node = o3.node.Node(osi, 0.0, 0.0, -0.001)
        >>> o3.element.BeamEndContact3Dp(osi, i_node=i_node, j_node=j_node, c_node=c_node, radius=0.1,
        >>>                              penalty=1.0e6)
        """
        self.osi = osi
        self.i_node = i_node
        self.j_node = j_node
        self.c_node = c_node
        self.radius = float(radius)
        self.penalty = float(penalty)
        if c_flag is None:
            self.c_flag = None
        else:
            self.c_flag = int(c_flag)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.i_node.tag, self.j_node.tag, self.c_node.tag, self.radius, self.penalty]
        if getattr(self, 'c_flag') is not None:
            self._parameters += [self.c_flag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


BeamEndContact3dp = BeamEndContact3Dp


class QuadBeamEmbedContact(ElementBase):
    """
    The QuadBeamEmbedContact Element Class

    This command is used to construct a QuadBeamEmbedContact element object, which models a beam embedded in a
    four-node quadrilateral (plane strain) domain. Requires ndm=2, quad nodes with ndf=2 and beam nodes with ndf=3.
    """
    op_type = 'QuadBeamEmbedContact'

    def __init__(self, osi, q_nodes, b_nodes, radius, fric_coeff, normal_penalty, tangential_penalty=None):
        """
        Initial method for QuadBeamEmbedContact

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        q_nodes: list
            A list of four quadrilateral element nodes (-ndm 2 -ndf 2)
        b_nodes: list
            A list of two beam element nodes (-ndm 2 -ndf 3)
        radius: float
            Radius of the (circular) beam
        fric_coeff: float
            Friction coefficient
        normal_penalty: float
            Normal penalty parameter
        tangential_penalty: float, optional
            Tangential penalty parameter (default: same as ``normal_penalty``)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        >>> q_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> osi.reset_model_params(ndm=2, ndf=3)
        >>> b_nodes = [o3.node.Node(osi, 0.2, 0.5), o3.node.Node(osi, 0.8, 0.5)]
        >>> o3.element.QuadBeamEmbedContact(osi, q_nodes, b_nodes, radius=0.05, fric_coeff=0.5, normal_penalty=1.0e6)
        """
        self.osi = osi
        self.q_node_tags = [x.tag for x in q_nodes]
        self.q_nodes = q_nodes
        self.b_node_tags = [x.tag for x in b_nodes]
        self.b_nodes = b_nodes
        self.radius = float(radius)
        self.fric_coeff = float(fric_coeff)
        self.normal_penalty = float(normal_penalty)
        if tangential_penalty is None:
            self.tangential_penalty = None
        else:
            self.tangential_penalty = float(tangential_penalty)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.q_node_tags, *self.b_node_tags, self.radius, self.fric_coeff, self.normal_penalty]
        if getattr(self, 'tangential_penalty') is not None:
            self._parameters += [self.tangential_penalty]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)
