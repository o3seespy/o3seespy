from o3seespy.command.element.base_element import ElementBase


class ElastomericBearingPlasticity2D(ElementBase):
    """
    The ElastomericBearingPlasticity2D Element Class
    
    This command is used to construct an elastomericBearing element object, which is defined by two nodes. The element
    can have zero length or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D)
    plasticity properties for the shear deformations, and force-deformation behaviors defined by
    UniaxialMaterials in the remaining two (2D) or four (3D) directions. By default (sDratio =
    0.5) P-Delta moments are equally distributed to the two end-nodes. To avoid the
    introduction of artificial viscous damping in the isolation system (sometimes
    referred to as "damping leakage in the isolation system"), the bearing
    element does not contribute to the Rayleigh damping by default. If
    the element has non-zero length, the local x-axis is determined
    from the nodal geometry unless the optional x-axis vector is
    specified in which case the nodal geometry is ignored and
    the user-defined orientation is utilized.

    For a two-dimensional problem
    """
    op_type = 'elastomericBearingPlasticity'

    def __init__(self, osi, ele_nodes, k_init, qd, alpha1, alpha2, mu, p_mat=None, mz_mat=None, do_rayleigh=False, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for ElastomericBearingPlasticity2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        k_init: float
            Initial elastic stiffness in local shear direction
        qd: float
            Characteristic strength
        alpha1: float
            Post yield stiffness ratio of linear hardening component
        alpha2: float
            Post yield stiffness ratio of non-linear hardening component
        mu: float
            Exponent of non-linear hardening component
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        orient: None, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> o3.element.ElastomericBearingPlasticity2D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
        >>>                                           mu=1.0, p_mat=p_mat, mz_mat=mz_mat)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.k_init = float(k_init)
        self.qd = float(qd)
        self.alpha1 = float(alpha1)
        self.alpha2 = float(alpha2)
        self.mu = float(mu)
        self.p_mat = p_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.k_init, self.qd, self.alpha1, self.alpha2, self.mu]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class ElastomericBearingPlasticity3D(ElementBase):
    """
    The ElastomericBearingPlasticity3D Element Class
    
    This command is used to construct an elastomericBearing element object, which is defined by two nodes. The element
    can have zero length or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D)
    plasticity properties for the shear deformations, and force-deformation behaviors defined by
    UniaxialMaterials in the remaining two (2D) or four (3D) directions. By default (sDratio =
    0.5) P-Delta moments are equally distributed to the two end-nodes. To avoid the
    introduction of artificial viscous damping in the isolation system (sometimes
    referred to as "damping leakage in the isolation system"), the bearing
    element does not contribute to the Rayleigh damping by default. If
    the element has non-zero length, the local x-axis is determined
    from the nodal geometry unless the optional x-axis vector is
    specified in which case the nodal geometry is ignored and
    the user-defined orientation is utilized.

    For a three-dimensional problem
    """
    op_type = 'elastomericBearingPlasticity'

    def __init__(self, osi, ele_nodes, k_init, qd, alpha1, alpha2, mu, p_mat=None, t_mat=None, my_mat=None, mz_mat=None, do_rayleigh=False, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for ElastomericBearingPlasticity3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        k_init: float
            Initial elastic stiffness in local shear direction
        qd: float
            Characteristic strength
        alpha1: float
            Post yield stiffness ratio of linear hardening component
        alpha2: float
            Post yield stiffness ratio of non-linear hardening component
        mu: float
            Exponent of non-linear hardening component
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        t_mat: obj, optional
            Object associated with previously-defined uniaxial_material in torsional direction
        my_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local y-axis
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        orient: None, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> orient_vals = [1, 0, 0]
        >>> o3.element.ElastomericBearingPlasticity3D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
        >>>                                           mu=1.0, p_mat=p_mat, t_mat=t_mat, my_mat=my_mat, mz_mat=mz_mat,
        >>>                                           orient=orient_vals)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.k_init = float(k_init)
        self.qd = float(qd)
        self.alpha1 = float(alpha1)
        self.alpha2 = float(alpha2)
        self.mu = float(mu)
        self.p_mat = p_mat
        self.t_mat = t_mat
        self.my_mat = my_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.k_init, self.qd, self.alpha1, self.alpha2, self.mu]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 't_mat') is not None:
            self._parameters += ['-T', self.t_mat.tag]
        if getattr(self, 'my_mat') is not None:
            self._parameters += ['-My', self.my_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class ElastomericBearingBoucWen2D(ElementBase):
    """
    The ElastomericBearingBoucWen2D Element Class

    This command is used to construct an elastomericBearing element object, which is defined by two nodes. The element
    can have zero length or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D)
    plasticity properties for the shear deformations, and force-deformation behaviors defined by
    UniaxialMaterials in the remaining two (2D) or four (3D) directions. By default (sDratio =
    0.5) P-Delta moments are equally distributed to the two end-nodes. To avoid the
    introduction of artificial viscous damping in the isolation system (sometimes
    referred to as "damping leakage in the isolation system"), the bearing
    element does not contribute to the Rayleigh damping by default. If
    the element has non-zero length, the local x-axis is determined
    from the nodal geometry unless the optional x-axis vector is
    specified in which case the nodal geometry is ignored and
    the user-defined orientation is utilized.

    For a two-dimensional problem
    """
    op_type = 'elastomericBearingBoucWen'

    def __init__(self, osi, ele_nodes, k_init, qd, alpha1, alpha2, mu, eta, beta, gamma, p_mat=None, mz_mat=None,
                 orient_vals: list = None, shear_dist: float = None, do_rayleigh=False, mass: float = None):
        """
        Initial method for ElastomericBearingBoucWen2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        k_init: float
            Initial elastic stiffness in local shear direction
        qd: float
            Characteristic strength
        alpha1: float
            Post yield stiffness ratio of linear hardening component
        alpha2: float
            Post yield stiffness ratio of non-linear hardening component
        mu: float
            Exponent of non-linear hardening component
        eta: float
            Yielding exponent (sharpness of hysteresis loop corners) (default = 1.0)
        beta: float
            First hysteretic shape parameter (default = 0.5)
        gamma: float
            Second hysteretic shape parameter (default = 0.5)
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        orient_vals: list, optional
            Vector components in global coordinates defining local x-axis , vector components in global coordinates
            defining local y-axis
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        mass: float, optional
            Element mass (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> orient_vals = [1, 0, 0, 1, 0, 1]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> o3.element.ElastomericBearingBoucWen2D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
        >>>                                        mu=1.0, eta=1.0, beta=1.0, gamma=1.0, p_mat=p_mat, mz_mat=mz_mat,
        >>>                                        orient_vals=orient_vals, shear_dist=1.0, do_rayleigh=False, mass=1.0)
        """
        self.osi = osi
        self.ele_nodes = [x.tag for x in ele_nodes]
        self.k_init = float(k_init)
        self.qd = float(qd)
        self.alpha1 = float(alpha1)
        self.alpha2 = float(alpha2)
        self.mu = float(mu)
        self.eta = float(eta)
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.p_mat = p_mat
        self.mz_mat = mz_mat
        self.orient_vals = orient_vals
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        self.do_rayleigh = do_rayleigh
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_nodes, self.k_init, self.qd, self.alpha1, self.alpha2,
                            self.mu, self.eta, self.beta, self.gamma]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'orient_vals') is not None:
            self._parameters += ['-orient', *self.orient_vals]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        try:
            self.to_process(osi)
        except ValueError:
            self._parameters[0] = 'ElastomericBearingBoucWen'
            self.to_process(osi)



class ElastomericBearingBoucWen3D(ElementBase):
    """
    The ElastomericBearingBoucWen3D Element Class

    This command is used to construct an elastomericBearing element object, which is defined by two nodes. The element
    can have zero length or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D)
    plasticity properties for the shear deformations, and force-deformation behaviors defined by
    UniaxialMaterials in the remaining two (2D) or four (3D) directions. By default (sDratio =
    0.5) P-Delta moments are equally distributed to the two end-nodes. To avoid the
    introduction of artificial viscous damping in the isolation system (sometimes
    referred to as "damping leakage in the isolation system"), the bearing
    element does not contribute to the Rayleigh damping by default. If
    the element has non-zero length, the local x-axis is determined
    from the nodal geometry unless the optional x-axis vector is
    specified in which case the nodal geometry is ignored and
    the user-defined orientation is utilized.

    For a three-dimensional problem
    """
    op_type = 'elastomericBearingBoucWen'

    def __init__(self, osi, ele_nodes, k_init, qd, alpha1, alpha2, mu, eta, beta, gamma, p_mat=None, t_mat=None,
                 my_mat=None, mz_mat=None, orient_vals: list = None, shear_dist: float = None, do_rayleigh=False,
                 mass: float = None):
        """
        Initial method for ElastomericBearingBoucWen3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        k_init: float
            Initial elastic stiffness in local shear direction
        qd: float
            Characteristic strength
        alpha1: float
            Post yield stiffness ratio of linear hardening component
        alpha2: float
            Post yield stiffness ratio of non-linear hardening component
        mu: float
            Exponent of non-linear hardening component
        eta: float
            Yielding exponent (sharpness of hysteresis loop corners) (default = 1.0)
        beta: float
            First hysteretic shape parameter (default = 0.5)
        gamma: float
            Second hysteretic shape parameter (default = 0.5)
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        t_mat: obj, optional
            Object associated with previously-defined uniaxial_material in torsional direction
        my_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local y-axis
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        orient_vals: list, optional
            Vector components in global coordinates defining local x-axis , vector components in global coordinates
            defining local y-axis
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        mass: float, optional
            Element mass (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> orient_vals = [1, 0, 0]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> o3.element.ElastomericBearingBoucWen3D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
        >>>                                        mu=1.0, eta=1.0, beta=1.0, gamma=1.0, p_mat=p_mat, t_mat=t_mat,
        >>>                                        my_mat=my_mat, mz_mat=mz_mat, orient_vals=orient_vals,
        >>>                                        shear_dist=1.0, do_rayleigh=False, mass=1.0)
        """
        self.osi = osi
        self.ele_nodes = [x.tag for x in ele_nodes]
        self.k_init = float(k_init)
        self.qd = float(qd)
        self.alpha1 = float(alpha1)
        self.alpha2 = float(alpha2)
        self.mu = float(mu)
        self.eta = float(eta)
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.p_mat = p_mat
        self.t_mat = t_mat
        self.my_mat = my_mat
        self.mz_mat = mz_mat
        self.orient_vals = orient_vals
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        self.do_rayleigh = do_rayleigh
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_nodes, self.k_init, self.qd, self.alpha1, self.alpha2,
                            self.mu, self.eta, self.beta, self.gamma]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 't_mat') is not None:
            self._parameters += ['-T', self.t_mat.tag]
        if getattr(self, 'my_mat') is not None:
            self._parameters += ['-My', self.my_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'orient_vals') is not None:
            self._parameters += ['-orient', *self.orient_vals]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        try:
            self.to_process(osi)
        except ValueError:
            self._parameters[0] = 'ElastomericBearingBoucWen'
            self.to_process(osi)



class FlatSliderBearing2D(ElementBase):
    """
    The FlatSliderBearing2D Element Class
    
    This command is used to construct a flatSliderBearing element object, which is defined by two nodes. The iNode
    represents the flat sliding surface and the jNode represents the slider. The element can have zero length or the
    appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D) friction properties for the
    shear deformations, and force-deformation behaviors defined by UniaxialMaterials in the remaining two (2D)
    or four (3D) directions. To capture the uplift behavior of the bearing, the user-specified
    UniaxialMaterial in the axial direction is modified for no-tension behavior. By default
    (sDratio = 0.0) P-Delta moments are entirely transferred to the flat sliding surface
    (iNode). It is important to note that rotations of the flat sliding surface
    (rotations at the iNode) affect the shear behavior of the bearing. To
    avoid the introduction of artificial viscous damping in the
    isolation system (sometimes referred to as "damping
    leakage in the isolation system"), the bearing
    element does not contribute to the Rayleigh
    damping by default. If the element has
    non-zero length, the local x-axis is
    determined from the nodal geometry
    unless the optional x-axis vector
    is specified in which case the
    nodal geometry is ignored and the user-defined orientation is utilized.

    For a two-dimensional problem
    """
    op_type = 'flatSliderBearing'

    def __init__(self, osi, ele_nodes, frn_mdl, k_init, p_mat=None, mz_mat=None, do_rayleigh=False, max_iter: int=None, tol: float=None, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for FlatSliderBearing2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        frn_mdl: obj
            Object associated with previously-defined frictionmodel
        k_init: float
            Initial elastic stiffness in local shear direction
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element equilibrium (optional, default = 20)
        tol: float, optional
            Convergence tolerance to satisfy element equilibrium (optional, default = 1e-8)
        orient: list, optional
            [x1, x2, x3, y1, y2, y3] defines local x and y, note that local x is in the P direction,
            whereas friction acts along y. Therefore [0, 1, 0, -1, 0, 0] is a normal setup for a horizontal slider.
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
        >>> o3.element.FlatSliderBearing2D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, k_init=1.0, p_mat=p_mat, mz_mat=mz_mat,
        >>>                                do_rayleigh=False, max_iter=1, tol=1.0, orient=None, mass=1.0, shear_dist=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.frn_mdl = frn_mdl
        self.k_init = float(k_init)
        self.p_mat = p_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.frn_mdl.tag, self.k_init]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class FlatSliderBearing3D(ElementBase):
    """
    The FlatSliderBearing3D Element Class
    
    This command is used to construct a flatSliderBearing element object, which is defined by two nodes. The iNode
    represents the flat sliding surface and the jNode represents the slider. The element can have zero length or the
    appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D) friction properties for the
    shear deformations, and force-deformation behaviors defined by UniaxialMaterials in the remaining two (2D)
    or four (3D) directions. To capture the uplift behavior of the bearing, the user-specified
    UniaxialMaterial in the axial direction is modified for no-tension behavior. By default
    (sDratio = 0.0) P-Delta moments are entirely transferred to the flat sliding surface
    (iNode). It is important to note that rotations of the flat sliding surface
    (rotations at the iNode) affect the shear behavior of the bearing. To
    avoid the introduction of artificial viscous damping in the
    isolation system (sometimes referred to as "damping
    leakage in the isolation system"), the bearing
    element does not contribute to the Rayleigh
    damping by default. If the element has
    non-zero length, the local x-axis is
    determined from the nodal geometry
    unless the optional x-axis vector
    is specified in which case the
    nodal geometry is ignored and the user-defined orientation is utilized.

    For a three-dimensional problem
    """
    op_type = 'flatSliderBearing'

    def __init__(self, osi, ele_nodes, frn_mdl, k_init, p_mat=None, t_mat=None, my_mat=None, mz_mat=None, do_rayleigh=False, max_iter=None, tol: float=None, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for FlatSliderBearing3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        frn_mdl: obj
            Object associated with previously-defined frictionmodel
        k_init: float
            Initial elastic stiffness in local shear direction
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        t_mat: obj, optional
            Object associated with previously-defined uniaxial_material in torsional direction
        my_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local y-axis
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        max_iter: None, optional
            
        tol: float, optional
            Convergence tolerance to satisfy element equilibrium (optional, default = 1e-8)
        orient: None, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
        >>> orient_vals = [1, 0, 0]
        >>> o3.element.FlatSliderBearing3D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, k_init=1.0, p_mat=p_mat, t_mat=t_mat,
        >>>                                my_mat=my_mat, mz_mat=mz_mat, do_rayleigh=False, max_iter=None, tol=None,
        >>>                                mass=1.0, shear_dist=1.0, orient=orient_vals)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.frn_mdl = frn_mdl
        self.k_init = float(k_init)
        self.p_mat = p_mat
        self.t_mat = t_mat
        self.my_mat = my_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        self.max_iter = max_iter
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.frn_mdl.tag, self.k_init]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 't_mat') is not None:
            self._parameters += ['-T', self.t_mat.tag]
        if getattr(self, 'my_mat') is not None:
            self._parameters += ['-My', self.my_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class SingleFPBearing2D(ElementBase):
    """
    The SingleFPBearing2D Element Class
    
    This command is used to construct a singleFPBearing element object, which is defined by two nodes. The iNode
    represents the concave sliding surface and the jNode represents the articulated slider. The element can have
    zero length or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D) friction
    properties (with post-yield stiffening due to the concave sliding surface) for the shear deformations, and
    force-deformation behaviors defined by UniaxialMaterials in the remaining two (2D) or four (3D)
    directions. To capture the uplift behavior of the bearing, the user-specified UniaxialMaterial
    in the axial direction is modified for no-tension behavior. By default (sDratio = 0.0)
    P-Delta moments are entirely transferred to the concave sliding surface (iNode). It
    is important to note that rotations of the concave sliding surface (rotations at
    the iNode) affect the shear behavior of the bearing. To avoid the introduction
    of artificial viscous damping in the isolation system (sometimes referred to
    as "damping leakage in the isolation system"), the bearing element does not
    contribute to the Rayleigh damping by default. If the element has non-zero
    length, the local x-axis is determined from the nodal geometry unless the
    optional x-axis vector is specified in which case the nodal geometry is
    ignored and the user-defined orientation is utilized.

    For a two-dimensional problem
    """
    op_type = 'singleFPBearing'

    def __init__(self, osi, ele_nodes, frn_mdl, reff, k_init, p_mat=None, mz_mat=None, do_rayleigh=False, max_iter: int=None, tol: float=None, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for SingleFPBearing2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        frn_mdl: obj
            Object associated with previously-defined frictionmodel
        reff: float
            Effective radius of concave sliding surface
        k_init: float
            Initial elastic stiffness in local shear direction
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element equilibrium (optional, default = 20)
        tol: float, optional
            Convergence tolerance to satisfy element equilibrium (optional, default = 1e-8)
        orient: None, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
        >>> o3.element.SingleFPBearing2D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, reff=1.0, k_init=1.0, p_mat=p_mat,
        >>>                              mz_mat=mz_mat, do_rayleigh=False, max_iter=1, tol=1.0, orient=None,
        >>>                              mass=1.0, shear_dist=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.frn_mdl = frn_mdl
        self.reff = float(reff)
        self.k_init = float(k_init)
        self.p_mat = p_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.frn_mdl.tag, self.reff, self.k_init]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class SingleFPBearing3D(ElementBase):
    """
    The SingleFPBearing3D Element Class
    
    This command is used to construct a singleFPBearing element object, which is defined by two nodes. The iNode
    represents the concave sliding surface and the jNode represents the articulated slider. The element can have
    zero length or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D) friction
    properties (with post-yield stiffening due to the concave sliding surface) for the shear deformations, and
    force-deformation behaviors defined by UniaxialMaterials in the remaining two (2D) or four (3D)
    directions. To capture the uplift behavior of the bearing, the user-specified UniaxialMaterial
    in the axial direction is modified for no-tension behavior. By default (sDratio = 0.0)
    P-Delta moments are entirely transferred to the concave sliding surface (iNode). It
    is important to note that rotations of the concave sliding surface (rotations at
    the iNode) affect the shear behavior of the bearing. To avoid the introduction
    of artificial viscous damping in the isolation system (sometimes referred to
    as "damping leakage in the isolation system"), the bearing element does not
    contribute to the Rayleigh damping by default. If the element has non-zero
    length, the local x-axis is determined from the nodal geometry unless the
    optional x-axis vector is specified in which case the nodal geometry is
    ignored and the user-defined orientation is utilized.

    For a three-dimensional problem
    """
    op_type = 'singleFPBearing'

    def __init__(self, osi, ele_nodes, frn_mdl, reff, k_init, p_mat=None, t_mat=None, my_mat=None, mz_mat=None, do_rayleigh=False, max_iter: int=None, tol: float=None, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for SingleFPBearing3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        frn_mdl: obj
            Object associated with previously-defined frictionmodel
        reff: float
            Effective radius of concave sliding surface
        k_init: float
            Initial elastic stiffness in local shear direction
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        t_mat: obj, optional
            Object associated with previously-defined uniaxial_material in torsional direction
        my_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local y axis
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element equilibrium (optional, default = 20)
        tol: float, optional
            Convergence tolerance to satisfy element equilibrium (optional, default = 1e-8)
        orient: None, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
        >>> orient_vals = [1, 0, 0]
        >>> o3.element.SingleFPBearing3D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, reff=1.0, k_init=1.0, p_mat=p_mat, t_mat=t_mat,
        >>>                              my_mat=my_mat, mz_mat=mz_mat, do_rayleigh=False, max_iter=None, tol=None,
        >>>                              orient=orient_vals, mass=1.0, shear_dist=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.frn_mdl = frn_mdl
        self.reff = float(reff)
        self.k_init = float(k_init)
        self.p_mat = p_mat
        self.t_mat = t_mat
        self.my_mat = my_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.frn_mdl.tag, self.reff, self.k_init]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 't_mat') is not None:
            self._parameters += ['-T', self.t_mat.tag]
        if getattr(self, 'my_mat') is not None:
            self._parameters += ['-My', self.my_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class TFP(ElementBase):
    """
    The TFP Element Class

    This command is used to construct a Triple Friction Pendulum Bearing element object, which is defined by two nodes.
    The element can have zero length or the appropriate bearing height. The bearing has unidirectional (2D) or coupled
    (3D) friction properties (with post-yield stiffening due to the concave sliding surface) for the shear
    deformations, and force-deformation behaviors defined by UniaxialMaterials in the remaining two (2D)
    or four (3D) directions. To capture the uplift behavior of the bearing, the user-specified
    UniaxialMaterial in the axial direction is modified for no-tension behavior. P-Delta
    moments are entirely transferred to the concave sliding surface (iNode). It is
    important to note that rotations of the concave sliding surface (rotations at
    the iNode) affect the shear behavior of the bearing. If the element has
    non-zero length, the local x-axis is determined from the nodal
    geometry unless the optional x-axis vector is specified in
    which case the nodal geometry is ignored and the user-defined orientation is utilized.


    """
    op_type = 'TFP'

    def __init__(self, osi, ele_nodes, r1, r2, r3, r4, db1, db2, db3, db4, d1, d2, d3, d4, mu1, mu2, mu3, mu4, h1, h2,
                 h3, h4, h0, col_load, big_k=None):
        """
        Initial method for TFP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        r1: float
            Radius of inner bottom sliding surface
        r2: float
            Radius of inner top sliding surface
        r3: float
            Radius of outer bottom sliding surface
        r4: float
            Radius of outer top sliding surface
        db1: float
            Diameter of inner bottom sliding surface
        db2: float
            Diameter of inner top sliding surface
        db3: float
            Diameter of outer bottom sliding surface
        db4: float
            Diameter of outer top sliding surface
        d1: float
            Diameter of inner slider
        d2: float
            Diameter of inner slider
        d3: float
            Diameter of outer bottom slider
        d4: float
            Diameter of outer top slider
        mu1: float
            Friction coefficient of inner bottom sliding surface
        mu2: float
            Friction coefficient of inner top sliding surface
        mu3: float
            Friction coefficient of outer bottom sliding surface
        mu4: float
            Friction coefficient of outer top sliding surface
        h1: float
            Height from inner bottom sliding surface to center of bearing
        h2: float
            Height from inner top sliding surface to center of bearing
        h3: float
            Height from outer bottom sliding surface to center of bearing
        h4: float
            Height from inner top sliding surface to center of bearing
        h0: float
            Total height of bearing
        col_load: float
            Initial axial load on bearing (only used for first time step then load come from model)
        big_k: float
            Optional, stiffness of spring in vertical dirn (dof 2 if ndm= 2, dof 3 if ndm = 3) (default=1.0e15)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.TFP(osi, ele_nodes=ele_nodes,
        >>>                r1=1.0, r2=1.0, r3=1.0, r4=1.0,
        >>>                db1=1.0, db2=1.0, db3=1.0, db4=1.0,
        >>>                d1=1.0, d2=1.0, d3=1.0, d4=1.0,
        >>>                mu1=0.3, mu2=0.4, mu3=0.5, mu4=0.5,
        >>>                h1=1.0, h2=1.0, h3=1.0, h4=1.0,
        >>>                h0=1.0, col_load=1.0, big_k=None)
        """
        self.osi = osi
        self.ele_nodes = [x.tag for x in ele_nodes]
        self.r1 = float(r1)
        self.r2 = float(r2)
        self.r3 = float(r3)
        self.r4 = float(r4)
        self.db1 = float(db1)
        self.db2 = float(db2)
        self.db3 = float(db3)
        self.db4 = float(db4)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.d3 = float(d3)
        self.d4 = float(d4)
        self.mu1 = float(mu1)
        self.mu2 = float(mu2)
        self.mu3 = float(mu3)
        self.mu4 = float(mu4)
        self.h1 = float(h1)
        self.h2 = float(h2)
        self.h3 = float(h3)
        self.h4 = float(h4)
        self.h0 = float(h0)
        self.col_load = float(col_load)
        if big_k is not None:
            self.big_k = float(big_k)
        else:
            self.big_k = None
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_nodes, self.r1, self.r2, self.r3, self.r4, self.db1,
                            self.db2, self.db3, self.db4, self.d1, self.d2, self.d3, self.d4, self.mu1, self.mu2,
                            self.mu3, self.mu4, self.h1, self.h2, self.h3, self.h4, self.h0, self.col_load]
        if getattr(self, 'big_k') is not None:
            self._parameters += [self.big_k]
        self.to_process(osi)



class TripleFrictionPendulum(ElementBase):
    """
    The TripleFrictionPendulum Element Class
    
    
    """
    op_type = 'TripleFrictionPendulum'

    def __init__(self, osi, ele_nodes, frn1, frn2, frn3, vert_mat, rot_z_mat, rot_x_mat, rot_y_mat, l1, l2, l3, d1, d2, d3, big_w, uy, kvt, min_fv, tol):
        """
        Initial method for TripleFrictionPendulum

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        frn1: obj
            = objects associated with previously-defined frictionmodels at the three sliding interfaces
        frn2: obj
            = objects associated with previously-defined frictionmodels at the three sliding interfaces
        frn3: obj
            = objects associated with previously-defined frictionmodels at the three sliding interfaces
        vert_mat: obj
            = pre-defined material object for compression behavior of the bearing
        rot_z_mat: obj
            = pre-defined material objects for rotational behavior about 3-axis, 1-axis and 2-axis, respectively.
        rot_x_mat: obj
            = pre-defined material objects for rotational behavior about 3-axis, 1-axis and 2-axis, respectively.
        rot_y_mat: obj
            = pre-defined material objects for rotational behavior about 3-axis, 1-axis and 2-axis, respectively.
        l1: float
            = effective radii. li = r_i - h_i (see figure 1)
        l2: float
            = effective radii. li = r_i - h_i (see figure 1)
        l3: float
            = effective radii. li = r_i - h_i (see figure 1)
        d1: float
            = displacement limits of pendulums (figure 1). displacement limit of the bearing is 2   ``d1`` +   ``d2`` + 
             ``d3`` +   ``l1``.   ``d3``/   ``l3`` -   ``l1``.   ``d2``/   ``l2``
        d2: float
            = displacement limits of pendulums (figure 1). displacement limit of the bearing is 2   ``d1`` +   ``d2`` + 
             ``d3`` +   ``l1``.   ``d3``/   ``l3`` -   ``l1``.   ``d2``/   ``l2``
        d3: float
            = displacement limits of pendulums (figure 1). displacement limit of the bearing is 2   ``d1`` +   ``d2`` + 
             ``d3`` +   ``l1``.   ``d3``/   ``l3`` -   ``l1``.   ``d2``/   ``l2``
        big_w: float
            = axial force used for the first trial of the first analysis step.
        uy: float
            = lateral displacement where sliding of the bearing starts. recommended value = 0.25 to 1 mm. a smaller
            value may cause convergence problem.
        kvt: float
            = tension stiffness k_vt of the bearing.
        min_fv: float
            Minimum vertical compression force in the bearing used for computing the horizontal tangent stiffness matrix
        tol: float
            = relative tolerance for checking the convergence of the element. recommended value = 1.e-10 to 1.e-3.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> frn1 = o3.friction_model.Coulomb(osi, mu=0.01)
        >>> frn2 = o3.friction_model.Coulomb(osi, mu=0.04)
        >>> frn3 = o3.friction_model.Coulomb(osi, mu=0.08)
        >>> vert_mat = o3.uniaxial_material.Elastic(osi, e_mod=8.0e9, eta=0.0, eneg=None)
        >>> rot_z_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
        >>> rot_x_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
        >>> rot_y_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
        >>> o3.element.TripleFrictionPendulum(osi, ele_nodes=ele_nodes, frn1=frn1, frn2=frn2, frn3=frn3, vert_mat=vert_mat,
        >>>                                   rot_z_mat=rot_z_mat, rot_x_mat=rot_x_mat, rot_y_mat=rot_y_mat, l1=0.3937,
        >>>                                   l2=3.7465, l3=3.7465, d1=0.0716, d2=0.5043, d3=0.5043, big_w=1.3345e7,
        >>>                                   uy=0.001, kvt=1.0, min_fv=0.1, tol=1.0e-5)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.frn1 = frn1
        self.frn2 = frn2
        self.frn3 = frn3
        self.vert_mat = vert_mat
        self.rot_z_mat = rot_z_mat
        self.rot_x_mat = rot_x_mat
        self.rot_y_mat = rot_y_mat
        self.l1 = float(l1)
        self.l2 = float(l2)
        self.l3 = float(l3)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.d3 = float(d3)
        self.big_w = float(big_w)
        self.uy = float(uy)
        self.kvt = float(kvt)
        self.min_fv = float(min_fv)
        self.tol = float(tol)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.frn1.tag, self.frn2.tag, self.frn3.tag, self.vert_mat.tag, self.rot_z_mat.tag, self.rot_x_mat.tag, self.rot_y_mat.tag, self.l1, self.l2, self.l3, self.d1, self.d2, self.d3, self.big_w, self.uy, self.kvt, self.min_fv, self.tol]
        self.to_process(osi)


class MultipleShearSpring(ElementBase):
    """
    The MultipleShearSpring Element Class
    
    This command is used to construct a multipleShearSpring (MSS) element object, which is defined by two nodes. This
    element consists of a series of identical shear springs arranged radially to represent the isotropic behavior in the
    local y-z plane.

    
    """
    op_type = 'multipleShearSpring'

    def __init__(self, osi, ele_nodes, n_spring, mat=None, lim: float=None, mass: float=None, orient=None):
        """
        Initial method for MultipleShearSpring

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        n_spring: int
            Number of springs
        mat: obj, optional
            Object associated with previously-defined uniaxial_material object
        lim: float, optional
            Minimum deformation to calculate equivalent coefficient (see note 1)
        mass: float, optional
            Element mass
        orient: None, optional
            

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [1, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> mat = o3.uniaxial_material.Elastic(osi, 1.0)
        >>> o3.element.MultipleShearSpring(osi, ele_nodes=ele_nodes, n_spring=1, mat=mat, lim=1.0, mass=1.0, orient=None)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.n_spring = int(n_spring)
        self.mat = mat
        if lim is None:
            self.lim = None
        else:
            self.lim = float(lim)
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        self.orient = orient
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.n_spring]
        if getattr(self, 'mat') is not None:
            self._parameters += ['-mat', self.mat.tag]
        if getattr(self, 'lim') is not None:
            self._parameters += ['-lim', self.lim]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)


class KikuchiBearingadjustPDOutput(ElementBase):
    """
    The KikuchiBearingadjustPDOutput Element Class

    This command is used to construct a KikuchiBearing element object, which is defined by two nodes. This element
    consists of multiple shear spring model (MSS) and multiple normal spring model (MNS). The element requires ndm=3,
    ndf=6.
    """
    op_type = 'KikuchiBearing'

    def __init__(self, osi, ele_nodes, shape, size, total_rubber, n_mss, mat_mss, n_mns, mat_mns, ci, cj, total_height: float=None, lim_disp: float=None, lamb: float=None, no_pd_input=False, no_tilt=False, orient: list=None, mass: float=None):
        """
        Initial method for KikuchiBearingadjustPDOutput

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        shape: str
            Shape of the cross-section, either 'round' or 'square'
        size: float
            Diameter (round shape), length of edge (square shape)
        total_rubber: float
            Total rubber thickness
        n_mss: int
            Number of springs in mss = nmss
        mat_mss: obj
            Matobject for mss
        n_mns: int
            Number of springs in mns = nmns*nmns (for round and square shape)
        mat_mns: obj
            Matobject for mns
        ci: float
            P-delta moment adjustment for reaction force (default: ``ci`` =0.5, ``cj`` =0.5)
        cj: float
            P-delta moment adjustment for reaction force (default: ``ci`` =0.5, ``cj`` =0.5)
        total_height: float, optional
            Total height of the bearing (default: distance between inode and jnode)
        lim_disp: float, optional
            Minimum deformation to calculate equivalent coefficient of mss (see note 1)
        lamb: float, optional
            Parameter to calculate compression modulus distribution on mns (see note 2)
        no_pd_input: bool
            Not consider p-delta moment
        no_tilt: bool
            Not consider tilt of rigid link
        orient: list, optional
            Either [y1, y2, y3] to define the local y-axis or [x1, x2, x3, y1, y2, y3] to define local x and y axes
        mass: float, optional
            Element mass

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0.2, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> mat_mss = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
        >>> mat_mns = o3.uniaxial_material.Elastic(osi, e_mod=1.0e8, eta=0.0, eneg=None)
        >>> o3.element.KikuchiBearingadjustPDOutput(osi, ele_nodes=ele_nodes, shape='round', size=0.5, total_rubber=0.2, n_mss=8,
        >>>                                         mat_mss=mat_mss, n_mns=4, mat_mns=mat_mns, ci=0.5, cj=0.5,
        >>>                                         total_height=0.2, lim_disp=0.005, mass=100.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        if shape not in ['round', 'square']:
            raise ValueError("shape must be 'round' or 'square'")
        self.shape = shape
        self.size = float(size)
        self.total_rubber = float(total_rubber)
        self.n_mss = int(n_mss)
        self.mat_mss = mat_mss
        self.n_mns = int(n_mns)
        self.mat_mns = mat_mns
        self.ci = float(ci)
        self.cj = float(cj)
        if total_height is None:
            self.total_height = None
        else:
            self.total_height = float(total_height)
        if lim_disp is None:
            self.lim_disp = None
        else:
            self.lim_disp = float(lim_disp)
        if lamb is None:
            self.lamb = None
        else:
            self.lamb = float(lamb)
        self.no_pd_input = no_pd_input
        self.no_tilt = no_tilt
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, '-shape', self.shape, '-size', self.size, self.total_rubber]
        if getattr(self, 'total_height') is not None:
            self._parameters += ['-totalHeight', self.total_height]
        self._parameters += ['-nMSS', self.n_mss, '-matMSS', self.mat_mss.tag]
        if getattr(self, 'lim_disp') is not None:
            self._parameters += ['-limDisp', self.lim_disp]
        self._parameters += ['-nMNS', self.n_mns, '-matMNS', self.mat_mns.tag]
        if getattr(self, 'lamb') is not None:
            self._parameters += ['-lambda', self.lamb]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'no_pd_input'):
            self._parameters += ['-noPDInput']
        if getattr(self, 'no_tilt'):
            self._parameters += ['-noTilt']
        self._parameters += ['-adjustPDOutput', self.ci, self.cj]
        if getattr(self, 'orient') is not None:
            # the parser decides between 3 and 6 values from the number of remaining arguments, so -orient must be last
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)

class KikuchiBearingdoBalance(ElementBase):
    """
    The KikuchiBearingdoBalance Element Class

    This command is used to construct a KikuchiBearing element object, which is defined by two nodes. This element
    consists of multiple shear spring model (MSS) and multiple normal spring model (MNS). The element requires ndm=3,
    ndf=6.
    """
    op_type = 'KikuchiBearing'

    def __init__(self, osi, ele_nodes, shape, size, total_rubber, n_mss, mat_mss, n_mns, mat_mns, lim_fo, lim_fi, n_iter, total_height: float=None, lim_disp: float=None, lamb: float=None, no_pd_input=False, no_tilt=False, orient: list=None, mass: float=None):
        """
        Initial method for KikuchiBearingdoBalance

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        shape: str
            Shape of the cross-section, either 'round' or 'square'
        size: float
            Diameter (round shape), length of edge (square shape)
        total_rubber: float
            Total rubber thickness
        n_mss: int
            Number of springs in mss = nmss
        mat_mss: obj
            Matobject for mss
        n_mns: int
            Number of springs in mns = nmns*nmns (for round and square shape)
        mat_mns: obj
            Matobject for mns
        lim_fo: float
            Tolerance of external unbalanced force (``limfo``)
        lim_fi: float
            Tolerance of internal unbalanced force (``limfi``)
        n_iter: int
            Number of iterations to get rid of internal unbalanced force (``niter``)
        total_height: float, optional
            Total height of the bearing (default: distance between inode and jnode)
        lim_disp: float, optional
            Minimum deformation to calculate equivalent coefficient of mss (see note 1)
        lamb: float, optional
            Parameter to calculate compression modulus distribution on mns (see note 2)
        no_pd_input: bool
            Not consider p-delta moment
        no_tilt: bool
            Not consider tilt of rigid link
        orient: list, optional
            Either [y1, y2, y3] to define the local y-axis or [x1, x2, x3, y1, y2, y3] to define local x and y axes
        mass: float, optional
            Element mass

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0.2, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> mat_mss = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
        >>> mat_mns = o3.uniaxial_material.Elastic(osi, e_mod=1.0e8, eta=0.0, eneg=None)
        >>> o3.element.KikuchiBearingdoBalance(osi, ele_nodes=ele_nodes, shape='round', size=0.5, total_rubber=0.2, n_mss=8,
        >>>                                    mat_mss=mat_mss, n_mns=4, mat_mns=mat_mns, lim_fo=1.0e-3, lim_fi=1.0e-3, n_iter=5,
        >>>                                    total_height=0.2, lim_disp=0.005, mass=100.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        if shape not in ['round', 'square']:
            raise ValueError("shape must be 'round' or 'square'")
        self.shape = shape
        self.size = float(size)
        self.total_rubber = float(total_rubber)
        self.n_mss = int(n_mss)
        self.mat_mss = mat_mss
        self.n_mns = int(n_mns)
        self.mat_mns = mat_mns
        self.lim_fo = float(lim_fo)
        self.lim_fi = float(lim_fi)
        self.n_iter = int(n_iter)
        if total_height is None:
            self.total_height = None
        else:
            self.total_height = float(total_height)
        if lim_disp is None:
            self.lim_disp = None
        else:
            self.lim_disp = float(lim_disp)
        if lamb is None:
            self.lamb = None
        else:
            self.lamb = float(lamb)
        self.no_pd_input = no_pd_input
        self.no_tilt = no_tilt
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, '-shape', self.shape, '-size', self.size, self.total_rubber]
        if getattr(self, 'total_height') is not None:
            self._parameters += ['-totalHeight', self.total_height]
        self._parameters += ['-nMSS', self.n_mss, '-matMSS', self.mat_mss.tag]
        if getattr(self, 'lim_disp') is not None:
            self._parameters += ['-limDisp', self.lim_disp]
        self._parameters += ['-nMNS', self.n_mns, '-matMNS', self.mat_mns.tag]
        if getattr(self, 'lamb') is not None:
            self._parameters += ['-lambda', self.lamb]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'no_pd_input'):
            self._parameters += ['-noPDInput']
        if getattr(self, 'no_tilt'):
            self._parameters += ['-noTilt']
        self._parameters += ['-doBalance', self.lim_fo, self.lim_fi, self.n_iter]
        if getattr(self, 'orient') is not None:
            # the parser decides between 3 and 6 values from the number of remaining arguments, so -orient must be last
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)


class YamamotoBiaxialHDRcoRS(ElementBase):
    """
    The YamamotoBiaxialHDRcoRS Element Class
    
    This command is used to construct a YamamotoBiaxialHDR element object, which is defined by two nodes. This element
    can be used to represent the isotropic behavior of high-damping rubber bearing in the local y-z plane.

    
    """
    op_type = 'YamamotoBiaxialHDR'

    def __init__(self, osi, ele_nodes, tp, d_do, d_di, hr, cr, cs, orient: list=None, mass: float=None):
        """
        Initial method for YamamotoBiaxialHDRcoRS

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        tp: int
            Compound type = 1 : x0.6r manufactured by bridgestone corporation.
        d_do: float
            Outer diameter [m]
        d_di: float
            Bore diameter [m]
        hr: float
            Total thickness of rubber layer [m] optional data
        cr: float
            Coefficients for shear stress components of tau_r and tau_s
        cs: float
            Coefficients for shear stress components of tau_r and tau_s
        orient: list, optional
            
        mass: float, optional
            Element mass [kg]

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0.2, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.YamamotoBiaxialHDRcoRS(osi, ele_nodes=ele_nodes, tp=1, d_do=0.5, d_di=0.05, hr=0.2, cr=1.0, cs=1.0,
        >>>                                   mass=100.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.tp = int(tp)
        self.d_do = float(d_do)
        self.d_di = float(d_di)
        self.hr = float(hr)
        self.cr = float(cr)
        self.cs = float(cs)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.tp, self.d_do, self.d_di, self.hr, '-coRS', self.cr, self.cs]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class ElastomericX(ElementBase):
    """
    The ElastomericX Element Class
    
    This command is used to construct an ElastomericX bearing element object in three-dimension. The 3D continuum
    geometry of an elastomeric bearing is modeled as a 2-node, 12 DOF discrete element. This elements extends the
    formulation of Elastomeric_Bearing_(Bouc-Wen)_Element element. However, instead of the user providing
    material models as input arguments, it only requires geometric and material properties of an
    elastomeric bearing as arguments. The material models in six direction are formulated
    within the element from input arguments. The time-dependent values of mechanical
    properties (e.g., shear stiffness, buckling load capacity) can also be recorded
    using the "parameters" recorder.

    For 3D problem
    """
    op_type = 'ElastomericX'

    def __init__(self, osi, ele_nodes, fy, alpha, gr, kbulk, d1, d2, ts, tr, n, x1, x2, x3, y1, y2, y3, kc, phi_m, ac, s_dratio, m, cd, tc, tag1, tag2, tag3, tag4):
        """
        Initial method for ElastomericX

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        fy: float
            Yield strength
        alpha: float
            Post-yield stiffness ratio
        gr: float
            Shear modulus of elastomeric bearing
        kbulk: float
            Bulk modulus of rubber
        d1: float
            Internal diameter
        d2: float
            Outer diameter (excluding cover thickness)
        ts: float
            Single steel shim layer thickness
        tr: float
            Single  rubber layer thickness
        n: int
            Number of rubber layers
        x1: float
            Vector components in global coordinates defining local x-axis 
        x2: float
            Vector components in global coordinates defining local x-axis 
        x3: float
            Vector components in global coordinates defining local x-axis 
        y1: float
            Vector components in global coordinates defining local y-axis 
        y2: float
            Vector components in global coordinates defining local y-axis 
        y3: float
            Vector components in global coordinates defining local y-axis 
        kc: float
            Cavitation parameter (optional, default = 10.0)
        phi_m: float
            Damage parameter (optional, default = 0.5)
        ac: float
            Strength reduction parameter (optional, default = 1.0)
        s_dratio: float
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)
        m: float
            Element mass (optional, default = 0.0)
        cd: float
            Viscous damping parameter (optional, default = 0.0)
        tc: float
            Cover thickness (optional, default = 0.0)
        tag1: int
            Flag to include cavitation and post-cavitation (optional, default = 0)
        tag2: int
            Flag to include buckling load variation (optional, default = 0)
        tag3: int
            Flag to include horizontal stiffness variation (optional, default = 0)
        tag4: int
            Flag to include vertical stiffness variation (optional, default = 0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.ElastomericX(osi, ele_nodes=ele_nodes, fy=2.0e4, alpha=0.1, gr=0.4e6, kbulk=2.0e9, d1=0.0, d2=0.5,
        >>>                         ts=0.003, tr=0.01, n=10, x1=1.0, x2=0.0, x3=0.0, y1=0.0, y2=1.0, y3=0.0, kc=10.0,
        >>>                         phi_m=0.5, ac=1.0, s_dratio=0.5, m=100.0, cd=0.0, tc=0.0, tag1=1, tag2=1, tag3=1,
        >>>                         tag4=1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.fy = float(fy)
        self.alpha = float(alpha)
        self.gr = float(gr)
        self.kbulk = float(kbulk)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.ts = float(ts)
        self.tr = float(tr)
        self.n = int(n)
        self.x1 = float(x1)
        self.x2 = float(x2)
        self.x3 = float(x3)
        self.y1 = float(y1)
        self.y2 = float(y2)
        self.y3 = float(y3)
        self.kc = float(kc)
        self.phi_m = float(phi_m)
        self.ac = float(ac)
        self.s_dratio = float(s_dratio)
        self.m = float(m)
        self.cd = float(cd)
        self.tc = float(tc)
        self.tag1 = int(tag1)
        self.tag2 = int(tag2)
        self.tag3 = int(tag3)
        self.tag4 = int(tag4)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.fy, self.alpha, self.gr, self.kbulk, self.d1, self.d2, self.ts, self.tr, self.n, self.x1, self.x2, self.x3, self.y1, self.y2, self.y3, self.kc, self.phi_m, self.ac, self.s_dratio, self.m, self.cd, self.tc, self.tag1, self.tag2, self.tag3, self.tag4]
        self.to_process(osi)


class LeadRubberX(ElementBase):
    """
    The LeadRubberX Element Class
    
    This command is used to construct a LeadRubberX bearing element object in three-dimension. The 3D continuum geometry
    of a lead rubber bearing is modeled as a 2-node, 12 DOF discrete element. It extends the formulation of ElastomericX by
    including strength degradation in lead rubber bearing due to heating of the lead-core. The LeadRubberX element
    requires only the geometric and material properties of an elastomeric bearing as arguments. The material
    models in six direction are formulated within the element from input arguments. The time-dependent
    values of mechanical properties (e.g., shear stiffness, buckling load capacity, temperature in
    the lead-core, yield strength) can also be recorded using the "parameters" recorder.

    
    """
    op_type = 'LeadRubberX'

    def __init__(self, osi, ele_nodes, fy, alpha, gr, kbulk, d1, d2, ts, tr, n, x1, x2, x3, y1, y2, y3, kc, phi_m, ac, s_dratio, m, cd, tc, q_l, c_l, k_s, a_s, tag1, tag2, tag3, tag4, tag5):
        """
        Initial method for LeadRubberX

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        fy: float
            Yield strength
        alpha: float
            Post-yield stiffness ratio
        gr: float
            Shear modulus of elastomeric bearing
        kbulk: float
            Bulk modulus of rubber
        d1: float
            Internal diameter
        d2: float
            Outer diameter (excluding cover thickness)
        ts: float
            Single steel shim layer thickness
        tr: float
            Single rubber layer thickness
        n: int
            Number of rubber layers
        x1: float
            Vector components in global coordinates defining local x-axis 
        x2: float
            Vector components in global coordinates defining local x-axis 
        x3: float
            Vector components in global coordinates defining local x-axis 
        y1: float
            Vector components in global coordinates defining local y-axis 
        y2: float
            Vector components in global coordinates defining local y-axis 
        y3: float
            Vector components in global coordinates defining local y-axis 
        kc: float
            Cavitation parameter (optional, default = 10.0)
        phi_m: float
            Damage parameter (optional, default = 0.5)
        ac: float
            Strength reduction parameter (optional, default = 1.0)
        s_dratio: float
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)
        m: float
            Element mass (optional, default = 0.0)
        cd: float
            Viscous damping parameter (optional, default = 0.0)
        tc: float
            Cover thickness (optional, default = 0.0)
        q_l: float
            Density of lead (optional, default = 11200 kg/m3)
        c_l: float
            Specific heat of lead (optional, default = 130 n-m/kg oc)
        k_s: float
            Thermal conductivity of steel (optional, default = 50 w/m oc)
        a_s: float
            Thermal diffusivity of steel (optional, default = 1.41e-05 m2/s)
        tag1: int
            Object to include cavitation and post-cavitation (optional, default = 0)
        tag2: int
            Object to include buckling load variation (optional, default = 0)
        tag3: int
            Object to include horizontal stiffness variation (optional, default = 0)
        tag4: int
            Object to include vertical stiffness variation (optional, default = 0)
        tag5: int
            Object to include strength degradation in shear due to heating of lead core (optional, default = 0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.LeadRubberX(osi, ele_nodes=ele_nodes, fy=5.0e4, alpha=0.1, gr=0.4e6, kbulk=2.0e9, d1=0.1, d2=0.5,
        >>>                        ts=0.003, tr=0.01, n=10, x1=1.0, x2=0.0, x3=0.0, y1=0.0, y2=1.0, y3=0.0, kc=10.0,
        >>>                        phi_m=0.5, ac=1.0, s_dratio=0.5, m=100.0, cd=0.0, tc=0.0, q_l=11200.0, c_l=130.0,
        >>>                        k_s=50.0, a_s=1.41e-5, tag1=1, tag2=1, tag3=1, tag4=1, tag5=1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.fy = float(fy)
        self.alpha = float(alpha)
        self.gr = float(gr)
        self.kbulk = float(kbulk)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.ts = float(ts)
        self.tr = float(tr)
        self.n = int(n)
        self.x1 = float(x1)
        self.x2 = float(x2)
        self.x3 = float(x3)
        self.y1 = float(y1)
        self.y2 = float(y2)
        self.y3 = float(y3)
        self.kc = float(kc)
        self.phi_m = float(phi_m)
        self.ac = float(ac)
        self.s_dratio = float(s_dratio)
        self.m = float(m)
        self.cd = float(cd)
        self.tc = float(tc)
        self.q_l = float(q_l)
        self.c_l = float(c_l)
        self.k_s = float(k_s)
        self.a_s = float(a_s)
        self.tag1 = int(tag1)
        self.tag2 = int(tag2)
        self.tag3 = int(tag3)
        self.tag4 = int(tag4)
        self.tag5 = int(tag5)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.fy, self.alpha, self.gr, self.kbulk, self.d1, self.d2, self.ts, self.tr, self.n, self.x1, self.x2, self.x3, self.y1, self.y2, self.y3, self.kc, self.phi_m, self.ac, self.s_dratio, self.m, self.cd, self.tc, self.q_l, self.c_l, self.k_s, self.a_s, self.tag1, self.tag2, self.tag3, self.tag4, self.tag5]
        self.to_process(osi)


class HDR(ElementBase):
    """
    The HDR Element Class
    
    For 3D problem
    """
    op_type = 'HDR'

    def __init__(self, osi, ele_nodes, gr, kbulk, d1, d2, ts, tr, n, a1, a2, a3, b1, b2, b3, c1, c2, c3, c4, x1, x2, x3, y1, y2, y3, kc, phi_m, ac, s_dratio, m, tc):
        """
        Initial method for HDR

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        gr: float
            Shear modulus of elastomeric bearing
        kbulk: float
            Bulk modulus of rubber
        d1: float
            Internal diameter
        d2: float
            Outer diameter (excluding cover thickness)
        ts: float
            Single steel shim layer thickness
        tr: float
            Single rubber layer thickness
        n: int
            Number of rubber layers
        a1: float
            Parameters of the grant model
        a2: float
            Parameters of the grant model
        a3: float
            Parameters of the grant model
        b1: float
            Parameters of the grant model
        b2: float
            Parameters of the grant model
        b3: float
            Parameters of the grant model
        c1: float
            Parameters of the grant model
        c2: float
            Parameters of the grant model
        c3: float
            Parameters of the grant model
        c4: float
            Parameters of the grant model
        x1: float
            Vector components in global coordinates defining local x-axis 
        x2: float
            Vector components in global coordinates defining local x-axis 
        x3: float
            Vector components in global coordinates defining local x-axis 
        y1: float
            Vector components in global coordinates defining local y-axis 
        y2: float
            Vector components in global coordinates defining local y-axis 
        y3: float
            Vector components in global coordinates defining local y-axis 
        kc: float
            Cavitation parameter (optional, default = 10.0)
        phi_m: float
            Damage parameter (optional, default = 0.5)
        ac: float
            Strength reduction parameter (optional, default = 1.0)
        s_dratio: float
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)
        m: float
            Element mass (optional, default = 0.0)
        tc: float
            Cover thickness (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.HDR(osi, ele_nodes=ele_nodes, gr=0.4e6, kbulk=2.0e9, d1=0.0, d2=0.5, ts=0.003, tr=0.01, n=10,
        >>>                a1=7.8e5, a2=1.0e7, a3=1.0e9, b1=1.0e4, b2=1.0e6, b3=10.0, c1=0.5, c2=0.3, c3=0.3, c4=0.5,
        >>>                x1=1.0, x2=0.0, x3=0.0, y1=0.0, y2=1.0, y3=0.0, kc=10.0, phi_m=0.5, ac=1.0, s_dratio=0.5,
        >>>                m=100.0, tc=0.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.gr = float(gr)
        self.kbulk = float(kbulk)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.ts = float(ts)
        self.tr = float(tr)
        self.n = int(n)
        self.a1 = float(a1)
        self.a2 = float(a2)
        self.a3 = float(a3)
        self.b1 = float(b1)
        self.b2 = float(b2)
        self.b3 = float(b3)
        self.c1 = float(c1)
        self.c2 = float(c2)
        self.c3 = float(c3)
        self.c4 = float(c4)
        self.x1 = float(x1)
        self.x2 = float(x2)
        self.x3 = float(x3)
        self.y1 = float(y1)
        self.y2 = float(y2)
        self.y3 = float(y3)
        self.kc = float(kc)
        self.phi_m = float(phi_m)
        self.ac = float(ac)
        self.s_dratio = float(s_dratio)
        self.m = float(m)
        self.tc = float(tc)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.gr, self.kbulk, self.d1, self.d2, self.ts, self.tr, self.n, self.a1, self.a2, self.a3, self.b1, self.b2, self.b3, self.c1, self.c2, self.c3, self.c4, self.x1, self.x2, self.x3, self.y1, self.y2, self.y3, self.kc, self.phi_m, self.ac, self.s_dratio, self.m, self.tc]
        self.to_process(osi)


class RJWatsonEqsBearing2D(ElementBase):
    """
    The RJWatsonEqsBearing2D Element Class
    
    This command is used to construct a RJWatsonEqsBearing element object, which is defined by two nodes. The iNode
    represents the masonry plate and the jNode represents the sliding surface plate. The element can have zero length
    or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D) friction properties (with
    post-yield stiffening due to the mass-energy-regulator (MER) springs) for the shear deformations, and
    force-deformation behaviors defined by UniaxialMaterials in the remaining two (2D) or four (3D)
    directions. To capture the uplift behavior of the bearing, the user-specified UniaxialMaterial
    in the axial direction is modified for no-tension behavior. By default (sDratio = 1.0)
    P-Delta moments are entirely transferred to the sliding surface (jNode). It is
    important to note that rotations of the sliding surface (rotations at the
    jNode) affect the shear behavior of the bearing. To avoid the
    introduction of artificial viscous damping in the isolation
    system (sometimes referred to as "damping leakage in the
    isolation system"), the bearing element does not
    contribute to the Rayleigh damping by default.
    If the element has non-zero length, the local
    x-axis is determined from the nodal geometry
    unless the optional x-axis vector is
    specified in which case the nodal
    geometry is ignored and the user-defined orientation is utilized.

    For a two-dimensional problem
    """
    op_type = 'RJWatsonEqsBearing'

    def __init__(self, osi, ele_nodes, frn_mdl, k_init, p_mat=None, vy_mat=None, mz_mat=None, do_rayleigh=False, max_iter: int=None, tol: float=None, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for RJWatsonEqsBearing2D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        frn_mdl: obj
            Object associated with previously-defined frictionmodel
        k_init: float
            Initial stiffness of sliding friction component in local shear direction
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        vy_mat: obj, optional
            Object associated with previously-defined uniaxial_material in shear direction along local y-axis (mer
            spring behavior not including friction)
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element equilibrium (optional, default = 20)
        tol: float, optional
            Convergence tolerance to satisfy element equilibrium (optional, default = 1e-8)
        orient: None, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> vy_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> frn_mdl = o3.friction_model.Coulomb(osi, mu=1.0)
        >>> o3.element.RJWatsonEqsBearing2D(osi, ele_nodes=ele_nodes, frn_mdl=frn_mdl, k_init=1.0, p_mat=p_mat, vy_mat=vy_mat,
        >>>                                 mz_mat=mz_mat, do_rayleigh=False, max_iter=1, tol=1.0, orient=None, mass=1.0,
        >>>                                 shear_dist=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.frn_mdl = frn_mdl
        self.k_init = float(k_init)
        self.p_mat = p_mat
        self.vy_mat = vy_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.frn_mdl.tag, self.k_init]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 'vy_mat') is not None:
            self._parameters += ['-Vy', self.vy_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class RJWatsonEqsBearing3D(ElementBase):
    """
    The RJWatsonEqsBearing3D Element Class
    
    This command is used to construct a RJWatsonEqsBearing element object, which is defined by two nodes. The iNode
    represents the masonry plate and the jNode represents the sliding surface plate. The element can have zero length
    or the appropriate bearing height. The bearing has unidirectional (2D) or coupled (3D) friction properties (with
    post-yield stiffening due to the mass-energy-regulator (MER) springs) for the shear deformations, and
    force-deformation behaviors defined by UniaxialMaterials in the remaining two (2D) or four (3D)
    directions. To capture the uplift behavior of the bearing, the user-specified UniaxialMaterial
    in the axial direction is modified for no-tension behavior. By default (sDratio = 1.0)
    P-Delta moments are entirely transferred to the sliding surface (jNode). It is
    important to note that rotations of the sliding surface (rotations at the
    jNode) affect the shear behavior of the bearing. To avoid the
    introduction of artificial viscous damping in the isolation
    system (sometimes referred to as "damping leakage in the
    isolation system"), the bearing element does not
    contribute to the Rayleigh damping by default.
    If the element has non-zero length, the local
    x-axis is determined from the nodal geometry
    unless the optional x-axis vector is
    specified in which case the nodal
    geometry is ignored and the user-defined orientation is utilized.

    For a three-dimensional problem
    """
    op_type = 'RJWatsonEqsBearing'

    def __init__(self, osi, ele_nodes, frn_mdl, k_init, p_mat=None, vy_mat=None, vz_mat=None, t_mat=None, my_mat=None, mz_mat=None, do_rayleigh=False, max_iter: int=None, tol: float=None, orient=None, mass: float=None, shear_dist: float=None):
        """
        Initial method for RJWatsonEqsBearing3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        frn_mdl: obj
            Object associated with previously-defined frictionmodel
        k_init: float
            Initial stiffness of sliding friction component in local shear direction
        p_mat: obj, optional
            Object associated with previously-defined uniaxial_material in axial direction
        vy_mat: obj, optional
            Object associated with previously-defined uniaxial_material in shear direction along local y-axis (mer
            spring behavior not including friction)
        vz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in shear direction along local z-axis (mer
            spring behavior not including friction)
        t_mat: obj, optional
            Object associated with previously-defined uniaxial_material in torsional direction
        my_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local y-axis
        mz_mat: obj, optional
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        max_iter: int, optional
            Maximum number of iterations to undertake to satisfy element equilibrium (optional, default = 20)
        tol: float, optional
            Convergence tolerance to satisfy element equilibrium (optional, default = 1e-8)
        orient: None, optional
            
        mass: float, optional
            Element mass (optional, default = 0.0)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 1, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> vy_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> vz_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> t_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> my_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
        >>> orient_vals = [1, 0, 0]
        >>> frn_mdl = o3.friction_model.Coulomb(osi, mu=1.0)
        >>> o3.element.RJWatsonEqsBearing3D(osi, ele_nodes=ele_nodes, frn_mdl=frn_mdl, k_init=1.0, p_mat=p_mat,
        >>>                                 vy_mat=vy_mat, vz_mat=vz_mat, t_mat=t_mat, my_mat=my_mat, mz_mat=mz_mat,
        >>>                                 do_rayleigh=False, max_iter=1, tol=1.0, orient=orient_vals, mass=1.0, shear_dist=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.frn_mdl = frn_mdl
        self.k_init = float(k_init)
        self.p_mat = p_mat
        self.vy_mat = vy_mat
        self.vz_mat = vz_mat
        self.t_mat = t_mat
        self.my_mat = my_mat
        self.mz_mat = mz_mat
        self.do_rayleigh = do_rayleigh
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.frn_mdl.tag, self.k_init]
        if getattr(self, 'p_mat') is not None:
            self._parameters += ['-P', self.p_mat.tag]
        if getattr(self, 'vy_mat') is not None:
            self._parameters += ['-Vy', self.vy_mat.tag]
        if getattr(self, 'vz_mat') is not None:
            self._parameters += ['-Vz', self.vz_mat.tag]
        if getattr(self, 't_mat') is not None:
            self._parameters += ['-T', self.t_mat.tag]
        if getattr(self, 'my_mat') is not None:
            self._parameters += ['-My', self.my_mat.tag]
        if getattr(self, 'mz_mat') is not None:
            self._parameters += ['-Mz', self.mz_mat.tag]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'max_iter') is not None:
            self._parameters += ['-iter', self.max_iter]
        if getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None:
                raise ValueError('Cannot set: tol and not: max_iter')
            self._parameters += [self.tol]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        self.to_process(osi)


class FPBearingPTV(ElementBase):
    """
    The FPBearingPTV Element Class
    
    The FPBearingPTV command creates a single Friction Pendulum bearing element, which is capable of accounting for the
    changes in the coefficient of friction at the sliding surface with instantaneous values of the sliding velocity, axial
    pressure and temperature at the sliding surface. The constitutive modelling is similar to the existing
    singleFPBearing element, otherwise. The FPBearingPTV element has been verified and validated in
    accordance with the ASME guidelines, details of which are presented in Chapter 4 of Kumar et al. (2015a).

    
    """
    op_type = 'FPBearingPTV'

    def __init__(self, osi, ele_nodes, mu_ref, is_pressure_dependent, p_ref, is_temperature_dependent, diffusivity, conductivity, is_velocity_dependent, rate_parameter, reffective_fp, radius_contact, k_initial, the_material_a, the_material_b, the_material_c, the_material_d, x1, x2, x3, y1, y2, y3, shear_dist, do_rayleigh, mass, max_iter, tol, unit):
        """
        Initial method for FPBearingPTV

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        mu_ref: float
            Reference coefficient of friction
        is_pressure_dependent: int
            1 if the coefficient of friction is a function of instantaneous axial pressure
        p_ref: float
            Reference axial pressure (the bearing pressure under static loads)
        is_temperature_dependent: int
            1 if the coefficient of friction is a function of instantaneous temperature at the sliding surface
        diffusivity: float
            Thermal diffusivity of steel
        conductivity: float
            Thermal conductivity of steel
        is_velocity_dependent: int
            1 if the coefficient of friction is a function of instantaneous velocity at the sliding surface
        rate_parameter: float
            The exponent that determines the shape of the coefficient of friction vs. sliding velocity curve
        reffective_fp: float
            Effective radius of curvature of the sliding surface of the fpbearing
        radius_contact: float
            Radius of contact area at the sliding surface
        k_initial: float
            Lateral  stiffness of the sliding bearing before sliding begins
        the_material_a: obj
            Object associated with previously-defined uniaxial_material in the axial direction
        the_material_b: obj
            Object associated with previously-defined uniaxial_material in the torsional direction
        the_material_c: obj
            Object associated with previously-defined uniaxial_material for rocking about local y axis
        the_material_d: obj
            Object associated with previously-defined uniaxial_material for rocking about local z axis
        x1: float
            Vector components to define local x axis
        x2: float
            Vector components to define local x axis
        x3: float
            Vector components to define local x axis
        y1: float
            Vector components to define local y axis
        y2: float
            Vector components to define local y axis
        y3: float
            Vector components to define local y axis
        shear_dist: float
            Shear distance from inode as a fraction of the length of the element
        do_rayleigh: int
            To include rayleigh damping from the bearing
        mass: float
            Element mass
        max_iter: int
            Maximum number of iterations to satisfy the equilibrium of element
        tol: float
            Convergence tolerance to satisfy the equilibrium of the element
        unit: int
            Object to identify the unit from the list below. * ``1``: n, m, s, c * ``2``: kn, m, s, c * ``3``: n, mm, s,
            c * ``4``: kn, mm, s, c * ``5``: lb, in, s, c * ``6``: kip, in, s, c * ``7``: lb, ft, s, c * ``8``: kip, ft, s, c

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> mat_a = o3.uniaxial_material.Elastic(osi, e_mod=1.0e10, eta=0.0, eneg=None)
        >>> mat_b = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
        >>> mat_c = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
        >>> mat_d = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
        >>> o3.element.FPBearingPTV(osi, ele_nodes=ele_nodes, mu_ref=0.06, is_pressure_dependent=1, p_ref=50.0e6,
        >>>                         is_temperature_dependent=1, diffusivity=4.44e-6, conductivity=18.0,
        >>>                         is_velocity_dependent=1, rate_parameter=100.0, reffective_fp=2.2352, radius_contact=0.2,
        >>>                         k_initial=3.77e8, the_material_a=mat_a, the_material_b=mat_b, the_material_c=mat_c,
        >>>                         the_material_d=mat_d, x1=0.0, x2=0.0, x3=1.0, y1=1.0, y2=0.0, y3=0.0, shear_dist=0.0,
        >>>                         do_rayleigh=0, mass=0.0, max_iter=100, tol=1.0e-8, unit=1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mu_ref = float(mu_ref)
        self.is_pressure_dependent = int(is_pressure_dependent)
        self.p_ref = float(p_ref)
        self.is_temperature_dependent = int(is_temperature_dependent)
        self.diffusivity = float(diffusivity)
        self.conductivity = float(conductivity)
        self.is_velocity_dependent = int(is_velocity_dependent)
        self.rate_parameter = float(rate_parameter)
        self.reffective_fp = float(reffective_fp)
        self.radius_contact = float(radius_contact)
        self.k_initial = float(k_initial)
        self.the_material_a = the_material_a
        self.the_material_b = the_material_b
        self.the_material_c = the_material_c
        self.the_material_d = the_material_d
        self.x1 = float(x1)
        self.x2 = float(x2)
        self.x3 = float(x3)
        self.y1 = float(y1)
        self.y2 = float(y2)
        self.y3 = float(y3)
        self.shear_dist = float(shear_dist)
        self.do_rayleigh = int(do_rayleigh)
        self.mass = float(mass)
        self.max_iter = int(max_iter)
        self.tol = float(tol)
        self.unit = int(unit)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mu_ref, self.is_pressure_dependent, self.p_ref, self.is_temperature_dependent, self.diffusivity, self.conductivity, self.is_velocity_dependent, self.rate_parameter, self.reffective_fp, self.radius_contact, self.k_initial, self.the_material_a.tag, self.the_material_b.tag, self.the_material_c.tag, self.the_material_d.tag, self.x1, self.x2, self.x3, self.y1, self.y2, self.y3, self.shear_dist, self.do_rayleigh, self.mass, self.max_iter, self.tol, self.unit]
        self.to_process(osi)


class ElastomericBearingBoucWenMod(ElementBase):
    """
    The ElastomericBearingBoucWenMod Element Class

    This command is used to construct an elastomeric bearing element with a modified Bouc-Wen shear model, which is
    defined by two nodes. The element is three-dimensional (ndm=3, ndf=6). The axial, torsional and rotational
    properties are computed from the geometric and material properties of the bearing. The axial behaviour can be
    modified with ``p_mod`` and the shear behaviour can be modified for temperature with ``t_mod``.
    """
    op_type = 'elastomericBearingBoucWenMod'

    def __init__(self, osi, ele_nodes, k_init, fy, gr, kbulk, d1, d2, ts, tr, n, alpha1, alpha2, mu, eta, beta, gamma,
                 p_mod: list=None, t_mod: list=None, shear_dist: float=None, do_rayleigh=False, mass: float=None,
                 max_iter: int=None, tol: float=None, orient: list=None):
        """
        Initial method for ElastomericBearingBoucWenMod

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        k_init: float
            Initial elastic stiffness in local shear direction
        fy: float
            Yield force
        gr: float
            Shear modulus of elastomeric bearing
        kbulk: float
            Bulk modulus of rubber
        d1: float
            Internal diameter
        d2: float
            Outer diameter
        ts: float
            Single steel shim layer thickness
        tr: float
            Single rubber layer thickness
        n: int
            Number of rubber layers
        alpha1: float
            Post yield stiffness ratio of linear hardening component
        alpha2: float
            Post yield stiffness ratio of non-linear hardening component
        mu: float
            Exponent of non-linear hardening component
        eta: float
            Yielding exponent (sharpness of hysteresis loop corners)
        beta: float
            First hysteretic shape parameter
        gamma: float
            Second hysteretic shape parameter
        p_mod: list, optional
            Axial modification parameters [a1, a2] (parser defaults: a1=0.0, a2=1.0)
        t_mod: list, optional
            Four temperature modification parameters (read by the parser as 4 values after ``-TMod``)
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        mass: float, optional
            Element mass (optional, default = 0.0)
        max_iter: int, optional
            Maximum number of iterations to satisfy element equilibrium (default = 25), requires ``tol``
        tol: float, optional
            Convergence tolerance to satisfy element equilibrium (default = 1e-12), requires ``max_iter``
        orient: list, optional
            Either [y1, y2, y3] to define the local y-axis or [x1, x2, x3, y1, y2, y3] to define local x and y axes

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.ElastomericBearingBoucWenMod(osi, ele_nodes=ele_nodes, k_init=3.0e6, fy=2.0e4, gr=0.4e6,
        >>>                                         kbulk=2.0e9, d1=0.0, d2=0.5, ts=0.003, tr=0.01, n=10, alpha1=0.1,
        >>>                                         alpha2=0.0, mu=2.0, eta=1.0, beta=0.5, gamma=0.5, p_mod=[0.0, 1.0],
        >>>                                         shear_dist=0.5, mass=100.0, orient=[1, 0, 0, 0, 1, 0])
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.k_init = float(k_init)
        self.fy = float(fy)
        self.gr = float(gr)
        self.kbulk = float(kbulk)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.ts = float(ts)
        self.tr = float(tr)
        self.n = int(n)
        self.alpha1 = float(alpha1)
        self.alpha2 = float(alpha2)
        self.mu = float(mu)
        self.eta = float(eta)
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.p_mod = p_mod
        self.t_mod = t_mod
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        self.do_rayleigh = do_rayleigh
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        if max_iter is None:
            self.max_iter = None
        else:
            self.max_iter = int(max_iter)
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        self.orient = orient
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.k_init, self.fy, self.gr, self.kbulk,
                            self.d1, self.d2, self.ts, self.tr, self.n, self.alpha1, self.alpha2, self.mu, self.eta,
                            self.beta, self.gamma]
        if getattr(self, 'p_mod') is not None:
            self._parameters += ['-PMod', *[float(x) for x in self.p_mod]]
        if getattr(self, 't_mod') is not None:
            self._parameters += ['-TMod', *[float(x) for x in self.t_mod]]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'max_iter') is not None or getattr(self, 'tol') is not None:
            if getattr(self, 'max_iter') is None or getattr(self, 'tol') is None:
                raise ValueError('Must set both max_iter and tol')
            self._parameters += ['-iter', self.max_iter, self.tol]
        if getattr(self, 'orient') is not None:
            # the parser reads all remaining arguments after -orient, so it must be the last option
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)


class ElastomericBearingUFRP(ElementBase):
    """
    The ElastomericBearingUFRP Element Class

    This command is used to construct an elastomericBearingUFRP element object (unidirectional fibre reinforced
    polymer bearing with a Bouc-Wen type shear model), which is defined by two nodes. The element is two-dimensional
    (ndm=2, ndf=3). The shear behaviour is defined by the Bouc-Wen parameters and the axial and moment behaviours by
    UniaxialMaterials.

    Note: the OpenSees parser (OPS_ElastomericBearingUFRP2d) reads only one double (uy) before it expects the ``-P``
    flag, so the command cannot currently be parsed by openseespy.
    """
    op_type = 'elastomericBearingUFRP'

    def __init__(self, osi, ele_nodes, uy, a1, a2, a3, a4, a5, b, c, eta, beta, gamma, p_mat, mz_mat,
                 orient: list=None, shear_dist: float=None, do_rayleigh=False, mass: float=None):
        """
        Initial method for ElastomericBearingUFRP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        uy: float
            Yield displacement
        a1: float
            Parameter of the shear model
        a2: float
            Parameter of the shear model
        a3: float
            Parameter of the shear model
        a4: float
            Parameter of the shear model
        a5: float
            Parameter of the shear model
        b: float
            Parameter of the shear model
        c: float
            Parameter of the shear model
        eta: float
            Yielding exponent (sharpness of hysteresis loop corners)
        beta: float
            First hysteretic shape parameter
        gamma: float
            Second hysteretic shape parameter
        p_mat: obj
            Object associated with previously-defined uniaxial_material in axial direction
        mz_mat: obj
            Object associated with previously-defined uniaxial_material in moment direction around local z-axis
        orient: list, optional
            [x1, x2, x3, y1, y2, y3] defines local x and y axes
        shear_dist: float, optional
            Shear distance from inode as a fraction of the element length (optional, default = 0.5)
        do_rayleigh: bool
            To include rayleigh damping from the bearing (optional, default = no rayleigh damping contribution)
        mass: float, optional
            Element mass (optional, default = 0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> # Example is currently not working
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0e9, eta=0.0, eneg=None)
        >>> mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0e3, eta=0.0, eneg=None)
        >>> o3.element.ElastomericBearingUFRP(osi, ele_nodes=ele_nodes, uy=0.005, a1=0.1, a2=0.1, a3=0.1, a4=0.1,
        >>>                                   a5=0.1, b=0.1, c=0.1, eta=1.0, beta=0.5, gamma=0.5, p_mat=p_mat,
        >>>                                   mz_mat=mz_mat)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.uy = float(uy)
        self.a1 = float(a1)
        self.a2 = float(a2)
        self.a3 = float(a3)
        self.a4 = float(a4)
        self.a5 = float(a5)
        self.b = float(b)
        self.c = float(c)
        self.eta = float(eta)
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.p_mat = p_mat
        self.mz_mat = mz_mat
        self.orient = orient
        if shear_dist is None:
            self.shear_dist = None
        else:
            self.shear_dist = float(shear_dist)
        self.do_rayleigh = do_rayleigh
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.uy, self.a1, self.a2, self.a3, self.a4,
                            self.a5, self.b, self.c, self.eta, self.beta, self.gamma, '-P', self.p_mat.tag, '-Mz',
                            self.mz_mat.tag]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        if getattr(self, 'shear_dist') is not None:
            self._parameters += ['-shearDist', self.shear_dist]
        if getattr(self, 'do_rayleigh'):
            self._parameters += ['-doRayleigh']
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        self.to_process(osi)


class MultiFP2d(ElementBase):
    """
    The MultiFP2d Element Class

    This command is used to construct a MultiFP2d (multi-stage friction pendulum) element, which is defined by two nodes
    in a two-dimensional model (ndm=2, ndf=2 or 3). The horizontal behaviour is either defined by a friction material
    and a vertical material (give ``frn_mat``, ``vert_mat``) or by the geometry of a triple friction pendulum bearing
    (give ``r``, ``h``, ``big_d``, ``d``, ``mu``, ``k_vert``). In both cases the axial load ``w0`` must be provided.
    """
    op_type = 'MultiFP2d'

    def __init__(self, osi, ele_nodes, w0, axial_case: int=None, frn_mat=None, vert_mat=None, r: list=None,
                 h: list=None, big_d: list=None, d: list=None, mu: list=None, k_vert: float=None):
        """
        Initial method for MultiFP2d

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        w0: float
            Axial load on the bearing
        axial_case: int, optional
            How the axial load is treated: 0 (``-W0``) constant ``w0``, 1 (``-WC``, default) compression only from the
            model, 2 (``-WT``) compression and tension from the model. 1 is not sent, as it is the default: the
            OpenSees parser (OPS_MultiFP2d) fails on any axial flag, so 0 and 2 cannot be built
        frn_mat: obj, optional
            Object associated with previously-defined uniaxial_material for the friction (material option)
        vert_mat: obj, optional
            Object associated with previously-defined uniaxial_material for the vertical direction (material option)
        r: list, optional
            Radii of the three sliding surfaces [R1, R2, R3] (triple option)
        h: list, optional
            Heights [h1, h2, h3] (triple option)
        big_d: list, optional
            Diameters of the concave plates [D1, D2, D3] (triple option)
        d: list, optional
            Diameters of the sliders [d1, d2, d3] (triple option)
        mu: list, optional
            Friction coefficients [mu1, mu2, mu3] (triple option)
        k_vert: float, optional
            Vertical stiffness (triple option)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.MultiFP2d(osi, ele_nodes=ele_nodes, w0=1.0e6, axial_case=1, r=[2.0, 0.5, 0.5],
        >>>                      h=[0.1, 0.05, 0.05], big_d=[0.6, 0.45, 0.45], d=[0.3, 0.2, 0.2],
        >>>                      mu=[0.01, 0.04, 0.09], k_vert=1.0e9)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.w0 = float(w0)
        if axial_case is None:
            self.axial_case = None
        else:
            self.axial_case = int(axial_case)
        self.frn_mat = frn_mat
        self.vert_mat = vert_mat
        self.r = r
        self.h = h
        self.big_d = big_d
        self.d = d
        self.mu = mu
        if k_vert is None:
            self.k_vert = None
        else:
            self.k_vert = float(k_vert)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags]
        if self.axial_case is not None:
            flags = {0: '-W0', 1: '-WC', 2: '-WT'}
            if self.axial_case not in flags:
                raise ValueError('axial_case must be 0, 1 or 2')
            if self.axial_case != 1:  # the parser's default, and it rejects any axial flag
                self._parameters += [flags[self.axial_case]]
        triple_args = [self.r, self.h, self.big_d, self.d, self.mu, self.k_vert]
        if self.frn_mat is not None or self.vert_mat is not None:
            if self.frn_mat is None or self.vert_mat is None:
                raise ValueError('Must set both frn_mat and vert_mat')
            if any(x is not None for x in triple_args):
                raise ValueError('Cannot set both the material option (frn_mat, vert_mat) and the triple option')
            self._parameters += ['-material', self.frn_mat.tag, self.vert_mat.tag, self.w0]
        else:
            if any(x is None for x in triple_args):
                raise ValueError('Must set either (frn_mat, vert_mat) or all of (r, h, big_d, d, mu, k_vert)')
            for vals in [self.r, self.h, self.big_d, self.d, self.mu]:
                if len(vals) != 3:
                    raise ValueError('r, h, big_d, d and mu must each have three values')
            self._parameters += ['-triple', *[float(x) for x in self.r], *[float(x) for x in self.h],
                                 *[float(x) for x in self.big_d], *[float(x) for x in self.d],
                                 *[float(x) for x in self.mu], self.k_vert, self.w0]
        self.to_process(osi)


class TripleFrictionPendulumX(ElementBase):
    """
    The TripleFrictionPendulumX Element Class

    This command is used to construct the TripleFrictionPendulumX element object, which is an extension of the
    TripleFrictionPendulum element with the capability of accounting for heating effects on the frictional behavior of
    triple friction pendulum isolators. The element is defined by two nodes and requires ndm=3, ndf=6.

    Note: the OpenSees parser (OPS_TripleFrictionPendulumX) looks up the four materials from the integer arguments
    that follow ``tag1`` (i.e. ``tag2``, ``vert_mat``, ``rot_z_mat``, ``rot_x_mat``), so a material with the tag
    ``tag2`` must exist.
    """
    op_type = 'TripleFrictionPendulumX'

    def __init__(self, osi, ele_nodes, tag1, tag2, vert_mat, rot_z_mat, rot_x_mat, rot_y_mat, kp_factor, kt_factor,
                 kv_factor, mu1, mu2, mu3, l1, l2, l3, d1, d2, d3, b1, b2, b3, t2, t3, big_w, uy, kvt, min_fv, tol,
                 ref_p1, ref_p2, ref_p3, diffusivity, conductivity, temperature0, rate_parameter, kt_model, unit):
        """
        Initial method for TripleFrictionPendulumX

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        tag1: int
            1 for approach 1 (suitable for all types of analysis), 0 for approach 2 (1d displacement control analysis
            only)
        tag2: int
            1 for heat conduction theory for indefinite half space, 2 for finite depth plates over insulated space
        vert_mat: obj
            Object associated with previously-defined uniaxial_material for compression behavior of the bearing
        rot_z_mat: obj
            Object associated with previously-defined uniaxial_material for rotational behavior about the 3-axis
        rot_x_mat: obj
            Object associated with previously-defined uniaxial_material for rotational behavior about the 1-axis
        rot_y_mat: obj
            Object associated with previously-defined uniaxial_material for rotational behavior about the 2-axis
        kp_factor: int
            1 if the coefficient of friction is a function of instantaneous axial pressure
        kt_factor: int
            1 if the coefficient of friction is a function of instantaneous temperature at the sliding surface
        kv_factor: int
            1 if the coefficient of friction is a function of instantaneous velocity at the sliding surface
        mu1: float
            Reference friction coefficient of sliding interface 1
        mu2: float
            Reference friction coefficient of sliding interface 2
        mu3: float
            Reference friction coefficient of sliding interface 3
        l1: float
            Effective radius, li = ri - hi
        l2: float
            Effective radius, li = ri - hi
        l3: float
            Effective radius, li = ri - hi
        d1: float
            Actual displacement capacity of sliding interface 1
        d2: float
            Actual displacement capacity of sliding interface 2
        d3: float
            Actual displacement capacity of sliding interface 3
        b1: float
            Diameter of the rigid slider
        b2: float
            Diameter of the inner slide plate
        b3: float
            Diameter of the inner slide plate
        t2: float
            Thickness of concave plate
        t3: float
            Thickness of concave plate
        big_w: float
            Axial force used for the first trial of the first analysis step
        uy: float
            Lateral displacement at which sliding initiates at a sliding interface
        kvt: float
            Tension stiffness of the bearing
        min_fv: float
            Minimum vertical compression force in the bearing used for computing the horizontal tangent stiffness
        tol: float
            Relative tolerance for checking the convergence of the element
        ref_p1: float
            Reference axial pressure of sliding interface 1
        ref_p2: float
            Reference axial pressure of sliding interface 2
        ref_p3: float
            Reference axial pressure of sliding interface 3
        diffusivity: float
            Thermal diffusivity of steel
        conductivity: float
            Thermal conductivity of steel
        temperature0: float
            Initial temperature
        rate_parameter: float
            Parameter in relationship of coefficient of friction and sliding velocity
        kt_model: int
            Temperature-dependent friction model (1, 2 or 3)
        unit: int
            Tag to identify the unit from the list below. * ``1``: n, m, s, c * ``2``: kn, m, s, c * ``3``: n, mm, s,
            c * ``4``: kn, mm, s, c * ``5``: lb, in, s, c * ``6``: kip, in, s, c * ``7``: lb, ft, s, c * ``8``: kip, ft,
            s, c

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> vert_mat = o3.uniaxial_material.Elastic(osi, e_mod=8.0e9, eta=0.0, eneg=None)
        >>> rot_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
        >>> o3.element.TripleFrictionPendulumX(osi, ele_nodes=ele_nodes, tag1=1, tag2=2, vert_mat=vert_mat,
        >>>                                    rot_z_mat=rot_mat, rot_x_mat=rot_mat, rot_y_mat=rot_mat, kp_factor=0,
        >>>                                    kt_factor=1, kv_factor=1, mu1=0.01, mu2=0.04, mu3=0.08, l1=0.3937,
        >>>                                    l2=3.7465, l3=3.7465, d1=0.0716, d2=0.5043, d3=0.5043, b1=0.508,
        >>>                                    b2=0.711, b3=0.711, t2=0.02, t3=0.02, big_w=1.3345e7, uy=0.001, kvt=1.0,
        >>>                                    min_fv=0.1, tol=1.0e-5, ref_p1=6.58e7, ref_p2=3.36e7, ref_p3=3.36e7,
        >>>                                    diffusivity=0.444e-5, conductivity=18.0, temperature0=20.0,
        >>>                                    rate_parameter=100.0, kt_model=1, unit=1)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.tag1 = int(tag1)
        self.tag2 = int(tag2)
        self.vert_mat = vert_mat
        self.rot_z_mat = rot_z_mat
        self.rot_x_mat = rot_x_mat
        self.rot_y_mat = rot_y_mat
        self.kp_factor = int(kp_factor)
        self.kt_factor = int(kt_factor)
        self.kv_factor = int(kv_factor)
        self.mu1 = float(mu1)
        self.mu2 = float(mu2)
        self.mu3 = float(mu3)
        self.l1 = float(l1)
        self.l2 = float(l2)
        self.l3 = float(l3)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.d3 = float(d3)
        self.b1 = float(b1)
        self.b2 = float(b2)
        self.b3 = float(b3)
        self.t2 = float(t2)
        self.t3 = float(t3)
        self.big_w = float(big_w)
        self.uy = float(uy)
        self.kvt = float(kvt)
        self.min_fv = float(min_fv)
        self.tol = float(tol)
        self.ref_p1 = float(ref_p1)
        self.ref_p2 = float(ref_p2)
        self.ref_p3 = float(ref_p3)
        self.diffusivity = float(diffusivity)
        self.conductivity = float(conductivity)
        self.temperature0 = float(temperature0)
        self.rate_parameter = float(rate_parameter)
        self.kt_model = int(kt_model)
        self.unit = int(unit)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.tag1, self.tag2, self.vert_mat.tag,
                            self.rot_z_mat.tag, self.rot_x_mat.tag, self.rot_y_mat.tag, self.kp_factor,
                            self.kt_factor, self.kv_factor, self.mu1, self.mu2, self.mu3, self.l1, self.l2, self.l3,
                            self.d1, self.d2, self.d3, self.b1, self.b2, self.b3, self.t2, self.t3, self.big_w,
                            self.uy, self.kvt, self.min_fv, self.tol, self.ref_p1, self.ref_p2, self.ref_p3,
                            self.diffusivity, self.conductivity, self.temperature0, self.rate_parameter,
                            self.kt_model, self.unit]
        self.to_process(osi)


class TPB1D(ElementBase):
    """
    The TPB1D Element Class

    This command is used to construct a TPB1D (triple pendulum bearing, one direction) element, which is defined by two
    nodes. The element acts in one global direction only and models a triple friction pendulum bearing with a series
    of elastic-perfectly-plastic and gap materials.
    """
    op_type = 'TPB1D'

    def __init__(self, osi, ele_nodes, direction, mu: list, r: list, h: list, big_d: list, d: list, big_w):
        """
        Initial method for TPB1D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        direction: int
            Global direction of the element (1 through ndf)
        mu: list
            Friction coefficients [mu1, mu2, mu3]
        r: list
            Radii of the sliding surfaces [R1, R2, R3]
        h: list
            Heights [h1, h2, h3]
        big_d: list
            Diameters of the concave plates [D1, D2, D3]
        d: list
            Diameters of the sliders [d1, d2, d3]
        big_w: float
            Axial load on the bearing

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> coords = [[0, 0], [0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.TPB1D(osi, ele_nodes=ele_nodes, direction=1, mu=[0.01, 0.04, 0.09], r=[2.0, 0.5, 0.5],
        >>>                  h=[0.1, 0.05, 0.05], big_d=[0.6, 0.45, 0.45], d=[0.3, 0.2, 0.2], big_w=1.0e6)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.direction = int(direction)
        for vals in [mu, r, h, big_d, d]:
            if len(vals) != 3:
                raise ValueError('mu, r, h, big_d and d must each have three values')
        self.mu = [float(x) for x in mu]
        self.r = [float(x) for x in r]
        self.h = [float(x) for x in h]
        self.big_d = [float(x) for x in big_d]
        self.d = [float(x) for x in d]
        self.big_w = float(big_w)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.direction, *self.mu, *self.r, *self.h,
                            *self.big_d, *self.d, self.big_w]
        self.to_process(osi)


class MNS(ElementBase):
    """
    The MNS Element Class

    This command is used to construct a multipleNormalSpring (MNS) element object, which is defined by two nodes. This
    element consists of a grid of identical normal springs arranged over a round or square cross-section to represent
    the axial and rocking behavior of a bearing. The element requires ndm=3, ndf=6.
    """
    op_type = 'MNS'

    def __init__(self, osi, ele_nodes, n_divide, mat, shape, size: float, lamb: float=None, orient: list=None,
                 mass: float=None):
        """
        Initial method for MNS

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of two element nodes
        n_divide: int
            Number of divisions of the cross-section in each direction (number of springs = n_divide * n_divide)
        mat: obj
            Object associated with previously-defined uniaxial_material
        shape: str
            Shape of the cross-section, either 'round' or 'square'
        size: float
            Diameter (round shape) or length of edge (square shape)
        lamb: float, optional
            Parameter to calculate the compression modulus distribution on the springs
        orient: list, optional
            Either [y1, y2, y3] to define the local y-axis or [x1, x2, x3, y1, y2, y3] to define local x and y axes
        mass: float, optional
            Element mass

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> coords = [[0, 0, 0], [0.2, 0, 0]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0e8, eta=0.0, eneg=None)
        >>> o3.element.MNS(osi, ele_nodes=ele_nodes, n_divide=4, mat=mat, shape='round', size=0.5)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.n_divide = int(n_divide)
        self.mat = mat
        if shape not in ['round', 'square']:
            raise ValueError("shape must be 'round' or 'square'")
        self.shape = shape
        self.size = float(size)
        if lamb is None:
            self.lamb = None
        else:
            self.lamb = float(lamb)
        self.orient = orient
        if mass is None:
            self.mass = None
        else:
            self.mass = float(mass)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.n_divide, '-mat', self.mat.tag,
                            '-shape', self.shape, '-size', self.size]
        if getattr(self, 'lamb') is not None:
            self._parameters += ['-lambda', self.lamb]
        if getattr(self, 'mass') is not None:
            self._parameters += ['-mass', self.mass]
        if getattr(self, 'orient') is not None:
            self._parameters += ['-orient', *self.orient]
        self.to_process(osi)


# alias using the long OpenSees name
MultipleNormalSpring = MNS
