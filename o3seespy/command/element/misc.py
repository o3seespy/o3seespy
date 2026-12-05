from o3seespy.command.element.base_element import ElementBase


class SurfaceLoad(ElementBase):
    """
    The SurfaceLoad Element Class
    
    This command is used to construct a SurfaceLoad element object.

    
    """
    op_type = 'SurfaceLoad'

    def __init__(self, osi, ele_nodes, p):
        """
        Initial method for SurfaceLoad

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The four nodes defining the element, input in counterclockwise order (-ndm 3 -ndf 3)
        p: float
            Applied pressure loading normal to the surface, outward is positive, inward is negative

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.SurfaceLoad(osi, ele_nodes=ele_nodes, p=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.p = float(p)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.p]
        self.to_process(osi)


class VS3D4(ElementBase):
    """
    The VS3D4 Element Class
    
    This command is used to construct a four-node 3D viscous-spring boundary quad element object based on a bilinear
    isoparametric formulation.

    
    """
    op_type = 'VS3D4'

    def __init__(self, osi, ele_nodes, big_e, big_g, rho, big_r, alpha_n, alpha_t):
        """
        Initial method for VS3D4

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            4 end nodes
        big_e: float
            Young's modulus of element material
        big_g: float
            Shear modulus of element material
        rho: float
            Mass density of element material
        big_r: float
            Distance from the scattered wave source to the boundary
        alpha_n: float
            Correction parameter in the normal direction
        alpha_t: float
            Correction parameter in the tangential direction

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.VS3D4(osi, ele_nodes=ele_nodes, big_e=1.0, big_g=1.0, rho=1.0, big_r=1.0, alpha_n=1.0, alpha_t=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.big_e = float(big_e)
        self.big_g = float(big_g)
        self.rho = float(rho)
        self.big_r = float(big_r)
        self.alpha_n = float(alpha_n)
        self.alpha_t = float(alpha_t)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.big_e, self.big_g, self.rho, self.big_r, self.alpha_n, self.alpha_t]
        self.to_process(osi)


class AC3D8(ElementBase):
    """
    The AC3D8 Element Class

    This command is used to construct an eight-node 3D brick acoustic element object based on a trilinear isoparametric
    formulation. Each node has 1 degree-of-freedom (the pressure), so the model needs -ndm 3 -ndf 1.


    """
    op_type = 'AC3D8'

    def __init__(self, osi, ele_nodes, mat):
        """
        Initial method for AC3D8

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            8 end nodes
        mat: obj
            Material object of a previously defined AcousticMedium nd material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=1)
        >>> coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(8)]
        >>> mat = o3.nd_material.AcousticMedium(osi, k_mod=2.2e9, rho=1000.0)
        >>> o3.element.AC3D8(osi, ele_nodes=ele_nodes, mat=mat)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat = mat
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat.tag]
        self.to_process(osi)


class ASI3D8(ElementBase):
    """
    The ASI3D8 Element Class

    This command is used to construct an eight-node zero-thickness 3D brick acoustic-structure interface element object
    based on a bilinear isoparametric formulation. The nodes in the acoustic domain share the same coordinates with the
    nodes in the solid domain.


    """
    op_type = 'ASI3D8'

    def __init__(self, osi, ele_nodes1, ele_nodes2):
        """
        Initial method for ASI3D8

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes1: list
            The 4 nodes of the interface in the solid domain (3 DOFs each), these are the first four nodes
        ele_nodes2: list
            The 4 nodes of the interface in the acoustic domain (1 DOF each), these are the last four nodes

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        >>> ele_nodes1 = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> ele_nodes2 = []
        >>> for x in range(4):  # the acoustic nodes have 1 DOF
        >>>     osi.n_node += 1
        >>>     osi.to_process('node', [osi.n_node, *coords[x], '-ndf', 1])
        >>>     class Tag(object):
        >>>         tag = osi.n_node
        >>>     ele_nodes2.append(Tag())
        >>> o3.element.ASI3D8(osi, ele_nodes1=ele_nodes1, ele_nodes2=ele_nodes2)
        """
        self.osi = osi
        self.ele_node_tags1 = [x.tag for x in ele_nodes1]
        self.ele_node_tags2 = [x.tag for x in ele_nodes2]
        self.ele_nodes1 = ele_nodes1
        self.ele_nodes2 = ele_nodes2
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags1, *self.ele_node_tags2]
        self.to_process(osi)


class AV3D4(ElementBase):
    """
    The AV3D4 Element Class

    This command is used to construct a four-node 3D acoustic viscous boundary quad element object based on a bilinear
    isoparametric formulation. Each node has 1 degree-of-freedom (the pressure), so the model needs -ndm 3 -ndf 1.


    """
    op_type = 'AV3D4'

    def __init__(self, osi, ele_nodes, mat):
        """
        Initial method for AV3D4

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            4 end nodes
        mat: obj
            Material object of a previously defined AcousticMedium nd material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=1)
        >>> coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> mat = o3.nd_material.AcousticMedium(osi, k_mod=2.2e9, rho=1000.0)
        >>> o3.element.AV3D4(osi, ele_nodes=ele_nodes, mat=mat)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat = mat
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat.tag]
        self.to_process(osi)


class PML(ElementBase):
    """
    The PML Element Class

    This command is used to construct a four-node 2D Perfectly Matched Layer (PML) element (``PML2D``). Each node has
    5 degrees-of-freedom (2 translations and the stresses Sx, Sy and Sxy). The command is ``PML2D`` when ndm=2; for
    ndm=3 OpenSees reads the arguments of ``PML3DVISCOUS`` instead, use :class:`PML3DViscous` for that case.
    """
    op_type = 'PML'

    def __init__(self, osi, ele_nodes, e_mod, nu, rho, ele_type, thickness, m, big_r, rd_half_width_x, depth,
                 alpha=0.0, beta=0.0):
        """
        Initial method for PML

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The four nodes defining the element, input in counterclockwise order (-ndm 2 -ndf 5)
        e_mod: float
            Young's modulus
        nu: float
            Poisson's ratio
        rho: float
            Density
        ele_type: float
            Element type based on the region of the PML (1 to 5, the code selects the region automatically)
        thickness: float
            Thickness of the PML around the regular domain
        m: float
            PML parameter (m=2 is recommended)
        big_r: float
            PML parameter (R=1e-8 is recommended)
        rd_half_width_x: float
            Distance of the border between the PML and the regular domain to the centre of the domain at the origin
        depth: float
            Depth of the PML from the surface of the regular domain in the negative y direction
        alpha: float, optional
            Rayleigh damping parameter for the PML (the value is ignored by OpenSees and set to 0)
        beta: float, optional
            Rayleigh damping parameter for the PML (the value is ignored by OpenSees and set to 0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=5)
        >>> coords = [[10, -2], [11, -2], [11, -1], [10, -1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.PML(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, ele_type=1, thickness=1.0, m=2.0, big_r=1e-8, rd_half_width_x=10.0, depth=5.0, alpha=0.0, beta=0.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        self.ele_type = float(ele_type)
        self.thickness = float(thickness)
        self.m = float(m)
        self.big_r = float(big_r)
        self.rd_half_width_x = float(rd_half_width_x)
        self.depth = float(depth)
        self.alpha = float(alpha)
        self.beta = float(beta)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.e_mod, self.nu, self.rho, self.ele_type, self.thickness, self.m, self.big_r, self.rd_half_width_x, self.depth, self.alpha, self.beta]
        self.to_process(osi)


class PML2D12(ElementBase):
    """
    The PML2D_12 Element Class

    This command is used to construct a 2D Perfectly Matched Layer (PML) element with four corner nodes (2
    degrees-of-freedom each) and a fifth node that carries the 12 additional PML degrees-of-freedom.
    """
    op_type = 'PML2D_12'

    def __init__(self, osi, ele_nodes, e_mod, nu, rho, ele_type, thickness, m, big_r, rd_half_width_x, depth,
                 alpha=0.0, beta=0.0):
        """
        Initial method for PML2D12

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The five nodes of the element: four corner nodes with 2 DOFs in counterclockwise order, followed by the
            node with 12 DOFs
        e_mod: float
            Young's modulus
        nu: float
            Poisson's ratio
        rho: float
            Density
        ele_type: float
            Element type based on the region of the PML
        thickness: float
            Thickness of the PML around the regular domain
        m: float
            PML parameter (m=2 is recommended)
        big_r: float
            PML parameter (R=1e-8 is recommended)
        rd_half_width_x: float
            Distance of the border between the PML and the regular domain to the centre of the domain at the origin
        depth: float
            Depth of the PML from the surface of the regular domain in the negative y direction
        alpha: float, optional
            Rayleigh damping parameter for the PML (the value is ignored by OpenSees and set to 0)
        beta: float, optional
            Rayleigh damping parameter for the PML (the value is ignored by OpenSees and set to 0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[10, -2], [11, -2], [11, -1], [10, -1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> osi.n_node += 1
        >>> osi.to_process('node', [osi.n_node, 11.0, -1.0, '-ndf', 12])  # fifth node with 12 DOFs
        >>> class Tag(object):
        >>>     tag = osi.n_node
        >>> ele_nodes.append(Tag())
        >>> o3.element.PML2D12(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, ele_type=1, thickness=1.0, m=2.0, big_r=1e-8, rd_half_width_x=10.0, depth=5.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        self.ele_type = float(ele_type)
        self.thickness = float(thickness)
        self.m = float(m)
        self.big_r = float(big_r)
        self.rd_half_width_x = float(rd_half_width_x)
        self.depth = float(depth)
        self.alpha = float(alpha)
        self.beta = float(beta)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.e_mod, self.nu, self.rho, self.ele_type, self.thickness, self.m, self.big_r, self.rd_half_width_x, self.depth, self.alpha, self.beta]
        self.to_process(osi)


def _pml_optional(e_mod, nu, rho, r0, big_r, vc):
    """Optional r0, R and Vc arguments of PML2D_3 and PML2D_5, which OpenSees reads in this order."""
    if r0 is None and big_r is None and vc is None:
        return None, None, None
    if r0 is None:
        r0 = 1.25
    if big_r is None:
        big_r = 1.0e-3
    if vc is None:
        vc = (float(e_mod) / (2 * (1 + float(nu))) / float(rho)) ** 0.5  # shear wave velocity
    return float(r0), float(big_r), float(vc)


class PML2D3(ElementBase):
    """
    The PML2D_3 Element Class

    This command is used to construct a 2D Perfectly Matched Layer (PML) element with four corner nodes (2
    degrees-of-freedom each) and a fifth node (3 degrees-of-freedom) that carries the PML stress variable.
    """
    op_type = 'PML2D_3'

    def __init__(self, osi, ele_nodes, e_mod, nu, rho, pml_thickness_x, pml_thickness_y, half_width, depth,
                 r0=None, big_r=None, vc=None):
        """
        Initial method for PML2D3

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The five nodes of the element: four corner nodes (2 DOFs) and a fifth node with 3 DOFs at the same
            location as the corner node with the largest x and y coordinates
        e_mod: float
            Young's modulus
        nu: float
            Poisson's ratio
        rho: float
            Density
        pml_thickness_x: float
            Thickness of the PML in the x direction
        pml_thickness_y: float
            Thickness of the PML in the y direction
        half_width: float
            Half width of the regular domain, centred on x=0
        depth: float
            Depth of the regular domain below the surface (y=0)
        r0: float, optional
            PML parameter (OpenSees default is 1.25)
        big_r: float, optional
            PML parameter (OpenSees default is 1e-3)
        vc: float, optional
            Characteristic wave velocity (OpenSees default is the shear wave velocity)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[10, -2], [10, -1], [11, -2], [11, -1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> osi.n_node += 1
        >>> osi.to_process('node', [osi.n_node, 11.0, -1.0, '-ndf', 3])  # fifth node with 3 DOFs
        >>> class Tag(object):
        >>>     tag = osi.n_node
        >>> ele_nodes.append(Tag())
        >>> o3.element.PML2D3(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, pml_thickness_x=1.0, pml_thickness_y=1.0, half_width=10.0, depth=5.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        self.pml_thickness_x = float(pml_thickness_x)
        self.pml_thickness_y = float(pml_thickness_y)
        self.half_width = float(half_width)
        self.depth = float(depth)
        self.r0, self.big_r, self.vc = _pml_optional(e_mod, nu, rho, r0, big_r, vc)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.e_mod, self.nu, self.rho, self.pml_thickness_x, self.pml_thickness_y, self.half_width, self.depth]
        if self.r0 is not None:
            self._parameters += [self.r0, self.big_r, self.vc]
        self.to_process(osi)


class PML2D5(ElementBase):
    """
    The PML2D_5 Element Class

    This command is used to construct a 2D Perfectly Matched Layer (PML) element with four corner nodes (2
    degrees-of-freedom each) and a fifth node (5 degrees-of-freedom) that carries the PML stress variables.
    """
    op_type = 'PML2D_5'

    def __init__(self, osi, ele_nodes, e_mod, nu, rho, pml_thickness_x, pml_thickness_y, half_width, depth,
                 r0=None, big_r=None, vc=None):
        """
        Initial method for PML2D5

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The five nodes of the element: four corner nodes (2 DOFs) and a fifth node with 5 DOFs at the same
            location as the corner node with the largest x and y coordinates
        e_mod: float
            Young's modulus
        nu: float
            Poisson's ratio
        rho: float
            Density
        pml_thickness_x: float
            Thickness of the PML in the x direction
        pml_thickness_y: float
            Thickness of the PML in the y direction
        half_width: float
            Half width of the regular domain, centred on x=0
        depth: float
            Depth of the regular domain below the surface (y=0)
        r0: float, optional
            PML parameter (OpenSees default is 1.25)
        big_r: float, optional
            PML parameter (OpenSees default is 1e-3)
        vc: float, optional
            Characteristic wave velocity (OpenSees default is the shear wave velocity)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[10, -2], [10, -1], [11, -2], [11, -1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> osi.n_node += 1
        >>> osi.to_process('node', [osi.n_node, 11.0, -1.0, '-ndf', 5])  # fifth node with 5 DOFs
        >>> class Tag(object):
        >>>     tag = osi.n_node
        >>> ele_nodes.append(Tag())
        >>> o3.element.PML2D5(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, pml_thickness_x=1.0, pml_thickness_y=1.0, half_width=10.0, depth=5.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        self.pml_thickness_x = float(pml_thickness_x)
        self.pml_thickness_y = float(pml_thickness_y)
        self.half_width = float(half_width)
        self.depth = float(depth)
        self.r0, self.big_r, self.vc = _pml_optional(e_mod, nu, rho, r0, big_r, vc)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.e_mod, self.nu, self.rho, self.pml_thickness_x, self.pml_thickness_y, self.half_width, self.depth]
        if self.r0 is not None:
            self._parameters += [self.r0, self.big_r, self.vc]
        self.to_process(osi)


class PML2DViscous(ElementBase):
    """
    The PML2DVISCOUS Element Class

    This command is used to construct a four-node 2D viscous Perfectly Matched Layer (PML) element. Each node has 5
    degrees-of-freedom (2 translations and the stresses Sx, Sy and Sxy). The Newmark integration parameters used by
    the analysis must be passed to the element.
    """
    op_type = 'PML2DVISCOUS'

    def __init__(self, osi, ele_nodes, newmark_eta, newmark_beta, newmark_gamma, e_mod, nu, rho, ele_type, thickness,
                 m, big_r, rd_half_width_x, depth, alpha=0.0, beta=0.0):
        """
        Initial method for PML2DViscous

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The four nodes defining the element, input in counterclockwise order (-ndm 2 -ndf 5)
        newmark_eta: float
            Newmark integration parameter eta (e.g. 1/12), the first of the three Newmark values OpenSees reads
        newmark_beta: float
            Newmark integration parameter beta (e.g. 0.25)
        newmark_gamma: float
            Newmark integration parameter gamma (e.g. 0.5)
        e_mod: float
            Young's modulus
        nu: float
            Poisson's ratio
        rho: float
            Density
        ele_type: float
            Element type based on the region of the PML
        thickness: float
            Thickness of the PML around the regular domain
        m: float
            PML parameter (m=2 is recommended)
        big_r: float
            PML parameter (R=1e-8 is recommended)
        rd_half_width_x: float
            Distance of the border between the PML and the regular domain to the centre of the domain at the origin
        depth: float
            Depth of the PML from the surface of the regular domain in the negative y direction
        alpha: float, optional
            Rayleigh damping parameter for the PML
        beta: float, optional
            Rayleigh damping parameter for the PML

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=5)
        >>> coords = [[10, -2], [11, -2], [11, -1], [10, -1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.PML2DViscous(osi, ele_nodes=ele_nodes, newmark_eta=1.0 / 12, newmark_beta=0.25, newmark_gamma=0.5, e_mod=2.5e7, nu=0.3, rho=2.0, ele_type=1, thickness=1.0, m=2.0, big_r=1e-8, rd_half_width_x=10.0, depth=5.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.newmark_eta = float(newmark_eta)
        self.newmark_beta = float(newmark_beta)
        self.newmark_gamma = float(newmark_gamma)
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        self.ele_type = float(ele_type)
        self.thickness = float(thickness)
        self.m = float(m)
        self.big_r = float(big_r)
        self.rd_half_width_x = float(rd_half_width_x)
        self.depth = float(depth)
        self.alpha = float(alpha)
        self.beta = float(beta)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.newmark_eta, self.newmark_beta, self.newmark_gamma, self.e_mod, self.nu, self.rho, self.ele_type, self.thickness, self.m, self.big_r, self.rd_half_width_x, self.depth, self.alpha, self.beta]
        self.to_process(osi)


class PML3DViscous(ElementBase):
    """
    The PML3DVISCOUS Element Class

    This command is used to construct an eight-node 3D viscous Perfectly Matched Layer (PML) element. Each node has 9
    degrees-of-freedom (3 translations and 6 stresses). The material must be an ElasticIsotropic nd material.
    """
    op_type = 'PML3DVISCOUS'

    def __init__(self, osi, ele_nodes, mat, pml_thickness, mesh_type, mesh_params, newmark=None, cp=None, m=None,
                 big_r=None, alpha_beta=None):
        """
        Initial method for PML3DViscous

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The eight nodes defining the element (-ndm 3 -ndf 9)
        mat: obj
            Previously defined ElasticIsotropic nd material (E, nu and rho are taken from it)
        pml_thickness: float
            Thickness of the PML
        mesh_type: str
            Mesh type: 'General' (mesh_params = Xref, Yref, Zref, N1, N2, N3) or 'Box' (mesh_params = XC, YC, ZC, L,
            W, H). OpenSees reports 'Sphere' and 'Cylinder' as not implemented.
        mesh_params: list
            The parameters belonging to mesh_type
        newmark: list, optional
            The four Newmark values read after ``-Newmark`` (OpenSees defaults are 0.5, 0.25, 1/12, 1/48)
        cp: float, optional
            Compressional wave velocity (``-Cp``), default computed from the material
        m: float, optional
            PML parameter (``-m``, default 2.0)
        big_r: float, optional
            PML parameter (``-R``, default 1e-8)
        alpha_beta: list, optional
            Explicit PML damping parameters alpha_0 and beta_0 (``-alphabeta``)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=9)
        >>> coords = [[10, 0, -1], [11, 0, -1], [11, 1, -1], [10, 1, -1], [10, 0, 0], [11, 0, 0], [11, 1, 0], [10, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(8)]
        >>> mat = o3.nd_material.ElasticIsotropic(osi, 2.5e7, 0.3, 2.0)
        >>> o3.element.PML3DViscous(osi, ele_nodes=ele_nodes, mat=mat, pml_thickness=1.0, mesh_type='General', mesh_params=[10.0, 0.0, 0.0, 1.0, 0.0, 0.0])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat = mat
        self.pml_thickness = float(pml_thickness)
        self.mesh_type = str(mesh_type)
        self.mesh_params = [float(x) for x in mesh_params]
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat.tag, self.pml_thickness, self.mesh_type, *self.mesh_params]
        if newmark is not None:
            self.newmark = [float(x) for x in newmark]
            self._parameters += ['-Newmark', *self.newmark]
        if cp is not None:
            self.cp = float(cp)
            self._parameters += ['-Cp', self.cp]
        if m is not None:
            self.m = float(m)
            self._parameters += ['-m', self.m]
        if big_r is not None:
            self.big_r = float(big_r)
            self._parameters += ['-R', self.big_r]
        if alpha_beta is not None:
            self.alpha_beta = [float(x) for x in alpha_beta]
            self._parameters += ['-alphabeta', *self.alpha_beta]
        self.to_process(osi)


class ASDAbsorbingBoundary2D(ElementBase):
    """
    The ASDAbsorbingBoundary2D Element Class

    This command is used to construct a four-node quadrilateral absorbing boundary element, used as an extra layer at
    the boundaries of a 2D soil domain to avoid wave reflections (Petracca, Camata, ASDEA Software Technology). The
    element acts as a fixed condition in stage 0 and as an absorbing boundary in stage 1.
    """
    op_type = 'ASDAbsorbingBoundary2D'

    def __init__(self, osi, ele_nodes, big_g, nu, rho, thickness, btype, fx=None, fy=None):
        """
        Initial method for ASDAbsorbingBoundary2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The four nodes defining the element, with the standard node numbering (counterclockwise)
        big_g: float
            Shear modulus
        nu: float
            Poisson's ratio
        rho: float
            Mass density
        thickness: float
            Thickness
        btype: str
            Boundary type made from the characters B (bottom), L (left) and R (right). Valid combinations are 'B',
            'L', 'R', 'BL' and 'BR'
        fx: obj, optional
            Time series of the velocity in the x direction (only for bottom boundaries)
        fy: obj, optional
            Time series of the velocity in the y direction (only for bottom boundaries)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.ASDAbsorbingBoundary2D(osi, ele_nodes=ele_nodes, big_g=1.15e9, nu=0.3, rho=2100.0, thickness=1.0, btype='L')
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.big_g = float(big_g)
        self.nu = float(nu)
        self.rho = float(rho)
        self.thickness = float(thickness)
        self.btype = str(btype)
        self.fx = fx
        self.fy = fy
        if (fx is not None or fy is not None) and 'B' not in self.btype:
            raise ValueError('fx and fy can only be used with a bottom boundary (btype containing "B")')
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.big_g, self.nu, self.rho, self.thickness, self.btype]
        if self.fx is not None:
            self._parameters += ['-fx', self.fx.tag]
        if self.fy is not None:
            self._parameters += ['-fy', self.fy.tag]
        self.to_process(osi)


class ASDAbsorbingBoundary3D(ElementBase):
    """
    The ASDAbsorbingBoundary3D Element Class

    This command is used to construct an eight-node hexahedral absorbing boundary element, used as an extra layer at
    the boundaries of a 3D soil domain to avoid wave reflections (Petracca, Camata, ASDEA Software Technology). The
    element acts as a fixed condition in stage 0 and as an absorbing boundary in stage 1.
    """
    op_type = 'ASDAbsorbingBoundary3D'

    def __init__(self, osi, ele_nodes, big_g, nu, rho, btype, fx=None, fy=None, fz=None):
        """
        Initial method for ASDAbsorbingBoundary3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The eight nodes defining the element, with the standard node numbering
        big_g: float
            Shear modulus
        nu: float
            Poisson's ratio
        rho: float
            Mass density
        btype: str
            Boundary type made from the characters B (bottom), L (left), R (right), F (front) and K (back), e.g. 'B',
            'L', 'BL', 'BRF' or 'LK'
        fx: obj, optional
            Time series of the velocity in the x direction (only for bottom boundaries)
        fy: obj, optional
            Time series of the velocity in the y direction (only for bottom boundaries)
        fz: obj, optional
            Time series of the velocity in the z direction (only for bottom boundaries)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(8)]
        >>> o3.element.ASDAbsorbingBoundary3D(osi, ele_nodes=ele_nodes, big_g=1.15e9, nu=0.3, rho=2100.0, btype='L')
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.big_g = float(big_g)
        self.nu = float(nu)
        self.rho = float(rho)
        self.btype = str(btype)
        self.fx = fx
        self.fy = fy
        self.fz = fz
        if (fx is not None or fy is not None or fz is not None) and 'B' not in self.btype:
            raise ValueError('fx, fy and fz can only be used with a bottom boundary (btype containing "B")')
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.big_g, self.nu, self.rho, self.btype]
        if self.fx is not None:
            self._parameters += ['-fx', self.fx.tag]
        if self.fy is not None:
            self._parameters += ['-fy', self.fy.tag]
        if self.fz is not None:
            self._parameters += ['-fz', self.fz.tag]
        self.to_process(osi)


class ASDEmbeddedNodeElement(ElementBase):
    """
    The ASDEmbeddedNodeElement Element Class

    This command is used to construct an ASDEmbeddedNodeElement object: a penalty constraint between one constrained
    node and 3 (triangle) or 4 (tetrahedron) retained nodes. The displacements of the constrained node are the
    weighted average of the displacements of the retained nodes (Petracca, Camata, ASDEA Software Technology).
    """
    op_type = 'ASDEmbeddedNodeElement'

    def __init__(self, osi, c_node, r_nodes, rot=False, p=False, big_k=None, big_kp=None):
        """
        Initial method for ASDEmbeddedNodeElement

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        c_node: obj
            The constrained node, which must be inside (or on the boundary of) the domain defined by the retained
            nodes
        r_nodes: list
            The 3 (triangle) or 4 (tetrahedron) retained nodes
        rot: bool, optional
            If True and the constrained node has rotational DOFs, its rotation is constrained as well (``-rot``)
        p: bool, optional
            If True and the nodes have pressure DOFs, the pressure is constrained as well (``-p``). Cannot be used
            together with rot
        big_k: float, optional
            Penalty stiffness (``-K``, OpenSees default is 1e18), multiplied by the area or volume of the domain
        big_kp: float, optional
            Penalty stiffness of the pressure DOF (``-KP``, OpenSees default is the value of K)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0], [0, 1]]
        >>> r_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
        >>> c_node = o3.node.Node(osi, 0.25, 0.25)
        >>> o3.element.ASDEmbeddedNodeElement(osi, c_node=c_node, r_nodes=r_nodes, big_k=1.0e8)
        """
        if len(r_nodes) not in (3, 4):
            raise ValueError('r_nodes must contain 3 or 4 nodes')
        if rot and p:
            raise ValueError('rot and p cannot both be True')
        self.osi = osi
        self.c_node = c_node
        self.r_nodes = r_nodes
        self.rot = bool(rot)
        self.p = bool(p)
        if big_k is None:
            self.big_k = None
        else:
            self.big_k = float(big_k)
        if big_kp is None:
            self.big_kp = None
        else:
            self.big_kp = float(big_kp)
        osi.n_ele += 1
        self._tag = osi.n_ele
        r_tags = [x.tag for x in r_nodes]
        # OpenSees reads the optional fourth retained node as a string (it is parsed with stoi)
        self._parameters = [self.op_type, self._tag, self.c_node.tag, *r_tags[:3], *[str(x) for x in r_tags[3:]]]
        if self.rot:
            self._parameters += ['-rot']
        if self.p:
            self._parameters += ['-p']
        if self.big_k is not None:
            self._parameters += ['-K', self.big_k]
        if self.big_kp is not None:
            self._parameters += ['-KP', self.big_kp]
        self.to_process(osi)


class MasonPan12(ElementBase):
    """
    The MasonPan12 Element Class

    This command is used to construct a 12-node masonry panel element (Torrisi), which has 6 struts (3 in each
    direction) and captures the non-linear behaviour of a masonry panel loaded diagonally. The panel lies in the x-y
    plane and each node has 3 degrees-of-freedom (-ndm 2 -ndf 3).
    """
    op_type = 'MasonPan12'

    def __init__(self, osi, ele_nodes, mat_1, mat_2, thick, w_tot, w_1):
        """
        Initial method for MasonPan12

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The twelve element nodes in anti-clockwise direction starting from the left lower corner (nodes 1, 4, 7
            and 10 are the corners, the others are on the sides)
        mat_1: obj
            Uniaxial material for the central strut
        mat_2: obj
            Uniaxial material for the lateral struts
        thick: float
            Out of plane thickness of the panel
        w_tot: float
            Ratio of the total strut width to the diagonal length of the panel
        w_1: float
            Ratio of the central strut width to the total strut width

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [4 / 3, 0], [8 / 3, 0], [4, 0], [4, 1], [4, 2], [4, 3], [8 / 3, 3], [4 / 3, 3], [0, 3], [0, 2], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(12)]
        >>> mat_1 = o3.uniaxial_material.Elastic(osi, 1.0e6)
        >>> mat_2 = o3.uniaxial_material.Elastic(osi, 1.0e6)
        >>> o3.element.MasonPan12(osi, ele_nodes=ele_nodes, mat_1=mat_1, mat_2=mat_2, thick=0.2, w_tot=0.1, w_1=0.5)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat_1 = mat_1
        self.mat_2 = mat_2
        self.thick = float(thick)
        self.w_tot = float(w_tot)
        self.w_1 = float(w_1)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat_1.tag, self.mat_2.tag, self.thick, self.w_tot, self.w_1]
        self.to_process(osi)


class MasonPan3D(ElementBase):
    """
    The MasonPan3D Element Class

    This command is used to construct the 3D version of the 12-node masonry panel element (Torrisi). The panel lies
    in one of the global planes (x-y, x-z or y-z) and each node has 6 degrees-of-freedom (-ndm 3 -ndf 6).
    """
    op_type = 'MasonPan3D'

    def __init__(self, osi, ele_nodes, mat_1, mat_2, thick, w_tot, w_1):
        """
        Initial method for MasonPan3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The twelve element nodes in anti-clockwise direction starting from the left lower corner (nodes 1, 4, 7
            and 10 are the corners, the others are on the sides)
        mat_1: obj
            Uniaxial material for the central strut
        mat_2: obj
            Uniaxial material for the lateral struts
        thick: float
            Out of plane thickness of the panel
        w_tot: float
            Ratio of the total strut width to the diagonal length of the panel
        w_1: float
            Ratio of the central strut width to the total strut width

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [4 / 3, 0, 0], [8 / 3, 0, 0], [4, 0, 0], [4, 1, 0], [4, 2, 0], [4, 3, 0], [8 / 3, 3, 0], [4 / 3, 3, 0], [0, 3, 0], [0, 2, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(12)]
        >>> mat_1 = o3.uniaxial_material.Elastic(osi, 1.0e6)
        >>> mat_2 = o3.uniaxial_material.Elastic(osi, 1.0e6)
        >>> o3.element.MasonPan3D(osi, ele_nodes=ele_nodes, mat_1=mat_1, mat_2=mat_2, thick=0.2, w_tot=0.1, w_1=0.5)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat_1 = mat_1
        self.mat_2 = mat_2
        self.thick = float(thick)
        self.w_tot = float(w_tot)
        self.w_1 = float(w_1)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat_1.tag, self.mat_2.tag, self.thick, self.w_tot, self.w_1]
        self.to_process(osi)


class FSIFluidBoundaryElement2D(ElementBase):
    """
    The FSIFluidBoundaryElement2D Element Class

    This command is used to construct a two-node linear acoustic boundary element based on the Eulerian pressure
    formulation for fluid-structure interaction. Depending on the input it models a radiation boundary, reservoir
    bottom absorption or free surface effects.
    """
    op_type = 'FSIFluidBoundaryElement2D'

    def __init__(self, osi, ele_nodes, cc, alpha, g, thickness=None):
        """
        Initial method for FSIFluidBoundaryElement2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The two nodes defining the element (-ndm 2 -ndf 1)
        cc: float
            Speed of pressure waves in water
        alpha: float
            Reservoir bottom reflection coefficient
        g: float
            Acceleration due to gravity
        thickness: float, optional
            Thickness in 2D problems (OpenSees default is 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=1)
        >>> coords = [[0, 0], [1, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.FSIFluidBoundaryElement2D(osi, ele_nodes=ele_nodes, cc=1440.0, alpha=0.5, g=9.81, thickness=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.cc = float(cc)
        self.alpha = float(alpha)
        self.g = float(g)
        if thickness is None:
            self.thickness = None
        else:
            self.thickness = float(thickness)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.cc, self.alpha, self.g]
        if getattr(self, 'thickness') is not None:
            self._parameters += ['-thickness', self.thickness]
        self.to_process(osi)


class FSIFluidElement2D(ElementBase):
    """
    The FSIFluidElement2D Element Class

    This command is used to construct a four-node bilinear acoustic element based on the Eulerian pressure
    formulation for fluid-structure interaction. It uses a 2x2 Gauss quadrature.
    """
    op_type = 'FSIFluidElement2D'

    def __init__(self, osi, ele_nodes, cc, thickness=None):
        """
        Initial method for FSIFluidElement2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The four nodes defining the element (-ndm 2 -ndf 1)
        cc: float
            Speed of pressure waves in water
        thickness: float, optional
            Thickness in 2D problems (OpenSees default is 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=1)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> o3.element.FSIFluidElement2D(osi, ele_nodes=ele_nodes, cc=1440.0, thickness=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.cc = float(cc)
        if thickness is None:
            self.thickness = None
        else:
            self.thickness = float(thickness)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.cc]
        if getattr(self, 'thickness') is not None:
            self._parameters += ['-thickness', self.thickness]
        self.to_process(osi)


class FSIInterfaceElement2D(ElementBase):
    """
    The FSIInterfaceElement2D Element Class

    This command is used to construct a two-node linear acoustic-structure interface element based on the Eulerian
    pressure formulation. It couples the structure and fluid domains and has three DOFs per node (two displacements
    and one pressure). The nodes on the fluid side of the interface share the coordinates of the solid nodes.
    """
    op_type = 'FSIInterfaceElement2D'

    def __init__(self, osi, ele_nodes, rho, thickness=None):
        """
        Initial method for FSIInterfaceElement2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The two nodes defining the element (-ndm 2 -ndf 3)
        rho: float
            Mass density of the fluid domain (acoustic medium)
        thickness: float, optional
            Thickness in 2D problems (OpenSees default is 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [1, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> o3.element.FSIInterfaceElement2D(osi, ele_nodes=ele_nodes, rho=1000.0, thickness=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.rho = float(rho)
        if thickness is None:
            self.thickness = None
        else:
            self.thickness = float(thickness)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.rho]
        if getattr(self, 'thickness') is not None:
            self._parameters += ['-thickness', self.thickness]
        self.to_process(osi)


class PileToe3D(ElementBase):
    """
    The PileToe3D Element Class

    This command is used to construct a PileToe3D element (Arduino and Mackenzie-Helnwein, University of Washington),
    a one-node element that models the soil resistance at the toe of a pile with a spring in the axial and rotational
    degrees-of-freedom. The pile axis is defined by two beam nodes and a coordinate transformation.
    """
    op_type = 'PileToe3D'

    def __init__(self, osi, ele_node, beam_node_i, beam_node_j, radius, k, transf):
        """
        Initial method for PileToe3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_node: obj
            The pile toe node (-ndm 3 -ndf 6)
        beam_node_i: obj
            First node of the pile (beam) segment that defines the pile axis
        beam_node_j: obj
            Second node of the pile (beam) segment that defines the pile axis
        radius: float
            Radius of the pile
        k: float
            Subgrade coefficient (stiffness per unit area of the pile toe)
        transf: obj
            Previously defined 3D geometric transformation of the pile axis

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> ele_node = o3.node.Node(osi, 0.0, 0.0, 0.0)
        >>> beam_node_i = o3.node.Node(osi, 0.0, 0.0, 0.0)
        >>> beam_node_j = o3.node.Node(osi, 0.0, 0.0, 1.0)
        >>> transf = o3.geom_transf.Linear3D(osi, vecxz=[1.0, 0.0, 0.0])
        >>> o3.element.PileToe3D(osi, ele_node=ele_node, beam_node_i=beam_node_i, beam_node_j=beam_node_j, radius=0.5, k=1.0e5, transf=transf)
        """
        self.osi = osi
        self.ele_node = ele_node
        self.beam_node_i = beam_node_i
        self.beam_node_j = beam_node_j
        self.radius = float(radius)
        self.k = float(k)
        self.transf = transf
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, self.ele_node.tag, self.beam_node_i.tag, self.beam_node_j.tag, self.radius, self.k, self.transf.tag]
        self.to_process(osi)


class PYMacro2D(ElementBase):
    """
    The PY_Macro2D Element Class

    This command is used to construct a two-node 2D p-y macro element (V. Varun and A. Shafiee, Georgia Tech) with a
    hysteretic soil response whose stiffness is degraded by the pore-pressure ratio. The pore pressure ratio is read
    from the second DOF of the first node, so both nodes have 2 DOFs (-ndm 2 -ndf 2).
    """
    op_type = 'PY_Macro2D'

    def __init__(self, osi, ele_nodes, big_k, py, a, b, g, m1, m2, w1, p1, big_s1, beta, s1, tolerance, max_num_iter):
        """
        Initial method for PY_Macro2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The two end nodes (-ndm 2 -ndf 2)
        big_k: float
            Initial stiffness
        py: float
            Yield force
        a: float
            Hysteresis shape parameter
        b: float
            Hysteresis shape parameter
        g: float
            Hysteresis shape parameter
        m1: float
            Parameter that sets the displacement beyond which the pore pressure model is switched off (with m2)
        m2: float
            Parameter that sets the displacement beyond which the pore pressure model is switched off (with m1)
        w1: float
            Pore pressure generation parameter (normalisation of the dissipated energy)
        p1: float
            Pore pressure dissipation parameter (exponent)
        big_s1: float
            Pore pressure model parameter
        beta: float
            Pore pressure dissipation parameter
        s1: float
            Pore pressure model parameter
        tolerance: float
            Convergence tolerance
        max_num_iter: int
            Maximum number of iterations

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> ele_nodes = [o3.node.Node(osi, 0.0, 0.0), o3.node.Node(osi, 1.0, 0.0)]
        >>> o3.element.PYMacro2D(osi, ele_nodes=ele_nodes, big_k=1.0e4, py=100.0, a=10.0, b=0.5, g=0.5, m1=1.0, m2=1.0, w1=1.0, p1=1.0, big_s1=1.0, beta=1.0, s1=1.0, tolerance=1.0e-8, max_num_iter=20)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.big_k = float(big_k)
        self.py = float(py)
        self.a = float(a)
        self.b = float(b)
        self.g = float(g)
        self.m1 = float(m1)
        self.m2 = float(m2)
        self.w1 = float(w1)
        self.p1 = float(p1)
        self.big_s1 = float(big_s1)
        self.beta = float(beta)
        self.s1 = float(s1)
        self.tolerance = float(tolerance)
        self.max_num_iter = int(max_num_iter)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.big_k, self.py, self.a, self.b, self.g, self.m1, self.m2, self.w1, self.p1, self.big_s1, self.beta, self.s1, self.tolerance, self.max_num_iter]
        self.to_process(osi)


class RockingBC(ElementBase):
    """
    The RockingBC Element Class

    This command is used to construct a RockingBC element (Avgenakis and Psycharis), which describes the rocking
    motion of 2D deformable bodies, either elastic or inelastic, under static or dynamic loading, including the
    non-linear stress distribution at the contact area, sliding and upthrow. Requires -ndm 2 -ndf 3.
    """
    op_type = 'RockingBC'

    def __init__(self, osi, ele_nodes, nw, e_mod, nu, sy, big_b, w, mu, convlim=None, useshear=None, blevery=None,
                 use_uel_nm=None, usecomstiff=None, af=None, aflim=None, convlimmult=None, maxtries=None,
                 nlim_n=None, nlim_t=None, dtlim=None, error_if_n_exceeds=None):
        """
        Initial method for RockingBC

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            The two nodes [iNode, jNode]. iNode is the node with conventional behaviour (fixed to the other member),
            jNode is the rocking end (its DOFs correspond to the motion of the rocking base)
        nw: int
            Number of control points used for the discretization of the rocking interface
        e_mod: float
            Modulus of elasticity
        nu: float
            Poisson's ratio
        sy: float
            Yield stress (must be negative)
        big_b: float
            Member width
        w: float
            Member thickness
        mu: float
            Friction coefficient at the rocking interface (0 means no sliding)
        convlim: float, optional
            Convergence limit for the control point displacements (OpenSees default is 1e-14)
        useshear: int, optional
            If nonzero, the contribution of the partial loading of the shear stresses is considered (default 0)
        blevery: int, optional
            Number of steps after which the stress and plastic displacement distributions are bilinearized (default 1,
            0 for never)
        use_uel_nm: int, optional
            If 0, exact stress distributions are used for the partial loading of the interface (default 1)
        usecomstiff: int, optional
            Selects how the initial trial solution of each step is determined (default 0)
        af: float, optional
            Factor on the increments during convergence iterations (default 1.0)
        aflim: float, optional
            Lower limit of af (default 0.4)
        convlimmult: float, optional
            Multiplier of the convergence limit when af is reduced (default 1.0)
        maxtries: int, optional
            Maximum number of tries for each convergence stage (default 100)
        nlim_n: float, optional
            Limit of the ratio of the increment of the deformation-inducing axial force (default 0.1)
        nlim_t: float, optional
            Limit of the ratio of the increment of the total axial force (default 10.0)
        dtlim: float, optional
            Time step below which no error is thrown for exceeding the limits (default 1e-8)
        error_if_n_exceeds: int, optional
            If nonzero an error is thrown when the axial force limits are exceeded (default 0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> ele_nodes = [o3.node.Node(osi, 0.0, 2.4665), o3.node.Node(osi, 0.0, 0.0)]
        >>> o3.element.RockingBC(osi, ele_nodes=ele_nodes, nw=15, e_mod=2.42e7, nu=0.0, sy=-2.42e4, big_b=1.0, w=1.0, mu=0.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.nw = int(nw)
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.sy = float(sy)
        self.big_b = float(big_b)
        self.w = float(w)
        self.mu = float(mu)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.nw, self.e_mod, self.nu, self.sy, self.big_b, self.w, self.mu]
        options = [('-convlim', convlim, float), ('-useshear', useshear, int), ('-blevery', blevery, int),
                   ('-useUelNM', use_uel_nm, int), ('-usecomstiff', usecomstiff, int), ('-af', af, float),
                   ('-aflim', aflim, float), ('-convlimmult', convlimmult, float), ('-maxtries', maxtries, int),
                   ('-NlimN', nlim_n, float), ('-NlimT', nlim_t, float), ('-Dtlim', dtlim, float),
                   ('-errorifNexceeds', error_if_n_exceeds, int)]
        for flag, value, conv in options:
            if value is not None:
                self._parameters += [flag, conv(value)]
        self.to_process(osi)
