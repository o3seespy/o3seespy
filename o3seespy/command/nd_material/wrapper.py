from o3seespy.command.nd_material.base_material import NDMaterialBase


class InitialStateAnalysisWrapper(NDMaterialBase):
    """
    The InitialStateAnalysisWrapper NDMaterial Class
    
    The InitialStateAnalysisWrapper nDMaterial allows for the use of the InitialStateAnalysis command for setting
    initial conditions. The InitialStateAnalysisWrapper can be used with any nDMaterial. This material wrapper
    allows for the development of an initial stress field while maintaining the original geometry of the
    problem. An example analysis is provided below to demonstrate the use of this material wrapper object.
    """
    op_type = 'InitialStateAnalysisWrapper'

    def __init__(self, osi, n_d_mat, n_dim):
        """
        Initial method for InitialStateAnalysisWrapper

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        n_d_mat: obj
            The object of the associated ndmaterial object
        n_dim: int
            Number of dimensions (2 for 2d, 3 for 3d)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
        >>> o3.nd_material.InitialStateAnalysisWrapper(osi, n_d_mat=mat, n_dim=1)
        """
        self.osi = osi
        self.n_d_mat = n_d_mat
        self.n_dim = int(n_dim)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.n_d_mat.tag, self.n_dim]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_update_material_stage(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'updateMaterialStage', value, ele, eles)

    def set_g_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'shearModulus', value, ele, eles)

    def set_bulk_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'bulkModulus', value, ele, eles)

    def set_friction_angle(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'frictionAngle', value, ele, eles)

    def set_cohesion(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'cohesion', value, ele, eles)


class InitStressNDMaterial(NDMaterialBase):
    """
    The InitStressNDMaterial NDMaterial Class
    
    This command is used to construct an Initial Stress material object.The stress-strain behaviour for this material is
    defined by another material.Initial Stress Material enables definition of initial stress for the material under
    consideration.The strain that corresponds to the initial stress will be calculated from the other material.
    """
    op_type = 'InitStressNDMaterial'

    def __init__(self, osi, other, init_stress, n_dim):
        """
        Initial method for InitStressNDMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the other material
        init_stress: float
            Initial stress
        n_dim: int
            Number of dimensions (e.g. if plane strain ndim=2)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
        >>> o3.nd_material.InitStressNDMaterial(osi, other=mat, init_stress=1.0, n_dim=2)
        """
        self.osi = osi
        self.other = other
        self.init_stress = float(init_stress)
        self.n_dim = int(n_dim)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.init_stress, self.n_dim]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class InitStrain(NDMaterialBase):
    """
    The InitStrain NDMaterial Class

    This command is used to construct an Initial Strain material object. The stress-strain behaviour for this material
    is defined by another (three-dimensional) material. The stress that corresponds to the initial strain is
    calculated from the other material.
    """
    op_type = 'InitStrain'

    def __init__(self, osi, other, eps_11, eps_22=None, eps_33=None, eps_12=None, eps_23=None, eps_13=None):
        """
        Initial method for InitStrain

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the other (three-dimensional) material
        eps_11: float
            Initial strain in direction 11 (if no other strain is given, OpenSees applies it as a uniform strain)
        eps_22: float, optional
            Initial strain in direction 22 (if given, all other strain components must also be given)
        eps_33: float, optional
            Initial strain in direction 33
        eps_12: float, optional
            Initial shear strain 12
        eps_23: float, optional
            Initial shear strain 23
        eps_13: float, optional
            Initial shear strain 13

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.3, rho=0.0)
        >>> o3.nd_material.InitStrain(osi, other=mat, eps_11=0.001)
        """
        self.osi = osi
        self.other = other
        self.eps_11 = float(eps_11)
        others = [eps_22, eps_33, eps_12, eps_23, eps_13]
        if all(x is None for x in others):
            self.eps_22 = None
            self.eps_33 = None
            self.eps_12 = None
            self.eps_23 = None
            self.eps_13 = None
        elif any(x is None for x in others):
            raise ValueError('eps_22, eps_33, eps_12, eps_23 and eps_13 must either all be given or all be None')
        else:
            self.eps_22 = float(eps_22)
            self.eps_33 = float(eps_33)
            self.eps_12 = float(eps_12)
            self.eps_23 = float(eps_23)
            self.eps_13 = float(eps_13)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.eps_11]
        if self.eps_22 is not None:
            self._parameters += [self.eps_22, self.eps_33, self.eps_12, self.eps_23, self.eps_13]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class InitStrainNDMaterial(InitStrain):
    """
    The InitStrainNDMaterial NDMaterial Class

    Kept for backwards compatibility, use InitStrain. OpenSees has no nDMaterial named InitStrainNDMaterial and
    does not take a number of dimensions, so n_dim is ignored.
    """

    def __init__(self, osi, other, init_strain, n_dim=None):
        """
        Initial method for InitStrainNDMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the other (three-dimensional) material
        init_strain: float
            Initial strain
        n_dim: None
            Ignored (not used by OpenSees)
        """
        super().__init__(osi, other, eps_11=init_strain)


class BeamFiber(NDMaterialBase):
    """
    The BeamFiber NDMaterial Class

    This command is used to construct a beam-fibre material wrapper, which converts a three-dimensional material into
    a material for 3D beam fibre sections (axial stress and two shear stresses). The alias BeamFiberMaterial is also
    available.
    """
    op_type = 'BeamFiber'

    def __init__(self, osi, other):
        """
        Initial method for BeamFiber

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the three-dimensional nD material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.3, rho=0.0)
        >>> o3.nd_material.BeamFiber(osi, other=mat)
        """
        self.osi = osi
        self.other = other
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


BeamFiberMaterial = BeamFiber


class BeamFiber2d(NDMaterialBase):
    """
    The BeamFiber2d NDMaterial Class

    This command is used to construct a beam-fibre material wrapper, which converts a three-dimensional material into
    a material for shear-flexible 2D beam fibre sections (axial stress and one shear stress).
    """
    op_type = 'BeamFiber2d'

    def __init__(self, osi, other):
        """
        Initial method for BeamFiber2d

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the three-dimensional nD material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.3, rho=0.0)
        >>> o3.nd_material.BeamFiber2d(osi, other=mat)
        """
        self.osi = osi
        self.other = other
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class BeamFiber2dPS(NDMaterialBase):
    """
    The BeamFiber2dPS NDMaterial Class

    This command is used to construct a beam-fibre material wrapper, which converts a plane-stress material into
    a material for shear-flexible 2D beam fibre sections (axial stress and one shear stress).
    """
    op_type = 'BeamFiber2dPS'

    def __init__(self, osi, other):
        """
        Initial method for BeamFiber2dPS

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the plane-stress nD material (any material that provides a plane-stress copy)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=3)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.3, rho=0.0)
        >>> o3.nd_material.BeamFiber2dPS(osi, other=mat)
        """
        self.osi = osi
        self.other = other
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class J2BeamFiber(NDMaterialBase):
    """
    The J2BeamFiber NDMaterial Class

    This command is used to construct a J2 (von Mises) plasticity material for beam fibres with linear isotropic and
    kinematic hardening. OpenSees creates the 2D version (ndm=2) or the 3D version (ndm=3) depending on the model
    dimension.
    """
    op_type = 'J2BeamFiber'

    def __init__(self, osi, e_mod, nu, sig_y, h_iso, h_kin, rho=None):
        """
        Initial method for J2BeamFiber

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        sig_y: float
            Yield stress
        h_iso: float
            Isotropic hardening modulus
        h_kin: float
            Kinematic hardening modulus
        rho: float, optional
            Mass density

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> o3.nd_material.J2BeamFiber(osi, e_mod=200000.0, nu=0.3, sig_y=250.0, h_iso=0.0, h_kin=1000.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.sig_y = float(sig_y)
        self.h_iso = float(h_iso)
        self.h_kin = float(h_kin)
        self.rho = None if rho is None else float(rho)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.sig_y, self.h_iso, self.h_kin]
        if self.rho is not None:
            self._parameters.append(self.rho)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class J2PlateFibre(NDMaterialBase):
    """
    The J2PlateFibre NDMaterial Class

    This command is used to construct a J2 (von Mises) plasticity material for plate fibres with linear isotropic and
    kinematic hardening.
    """
    op_type = 'J2PlateFibre'

    def __init__(self, osi, e_mod, nu, sig_y, h_iso, h_kin, rho=None, sig_yn=None):
        """
        Initial method for J2PlateFibre

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        sig_y: float
            Yield stress
        h_iso: float
            Isotropic hardening modulus
        h_kin: float
            Kinematic hardening modulus
        rho: float, optional
            Mass density (0.0 is sent if sig_yn is given without rho)
        sig_yn: float, optional
            Yield stress in the normal direction (OpenSees defaults this to nu)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> o3.nd_material.J2PlateFibre(osi, e_mod=200000.0, nu=0.3, sig_y=250.0, h_iso=0.0, h_kin=1000.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.sig_y = float(sig_y)
        self.h_iso = float(h_iso)
        self.h_kin = float(h_kin)
        if rho is None and sig_yn is not None:
            rho = 0.0
        self.rho = None if rho is None else float(rho)
        self.sig_yn = None if sig_yn is None else float(sig_yn)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.sig_y, self.h_iso, self.h_kin]
        if self.rho is not None:
            self._parameters.append(self.rho)
        if self.sig_yn is not None:
            self._parameters.append(self.sig_yn)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class MinMax(NDMaterialBase):
    """
    The MinMax NDMaterial Class

    This command is used to construct a MinMax nD material wrapper. The wrapped material fails (stress and tangent
    go to zero) when the strain goes outside the given minimum and maximum limits.
    """
    op_type = 'MinMax'

    def __init__(self, osi, other, min_strain=None, max_strain=None):
        """
        Initial method for MinMax

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the nD material to wrap
        min_strain: float, optional
            Minimum strain (OpenSees default -1.0e16)
        max_strain: float, optional
            Maximum strain (OpenSees default 1.0e16)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.3, rho=0.0)
        >>> o3.nd_material.MinMax(osi, other=mat, min_strain=-0.01, max_strain=0.01)
        """
        self.osi = osi
        self.other = other
        self.min_strain = None if min_strain is None else float(min_strain)
        self.max_strain = None if max_strain is None else float(max_strain)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag]
        if self.min_strain is not None:
            self._parameters += ['-min', self.min_strain]
        if self.max_strain is not None:
            self._parameters += ['-max', self.max_strain]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Parallel3D(NDMaterialBase):
    """
    The Parallel3D NDMaterial Class

    This command is used to construct a wrapper that combines several three-dimensional materials in parallel
    (equal strain, weighted stress).
    """
    op_type = 'Parallel3D'

    def __init__(self, osi, mats, weights=None):
        """
        Initial method for Parallel3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mats: list of obj
            List of the three-dimensional nD material objects
        weights: list of float, optional
            Weight of each material (OpenSees defaults to 1.0 for each material)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> mat_a = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.3, rho=0.0)
        >>> mat_b = o3.nd_material.ElasticIsotropic(osi, e_mod=10000.0, nu=0.2, rho=0.0)
        >>> o3.nd_material.Parallel3D(osi, mats=[mat_a, mat_b], weights=[0.4, 0.6])
        """
        self.osi = osi
        self.mats = list(mats)
        self.weights = None if weights is None else [float(x) for x in weights]
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, *[x.tag for x in self.mats]]
        if self.weights is not None:
            self._parameters += ['-weights', *self.weights]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Series3D(NDMaterialBase):
    """
    The Series3D NDMaterial Class

    This command is used to construct a wrapper that combines several three-dimensional materials in series
    (equal stress, weighted strain).
    """
    op_type = 'Series3D'

    def __init__(self, osi, mats, weights=None, max_iter=None, rel_tol=None, abs_tol=None, verbose=False):
        """
        Initial method for Series3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mats: list of obj
            List of the three-dimensional nD material objects
        weights: list of float, optional
            Weight of each material (OpenSees defaults to 1.0 for each material)
        max_iter: int, optional
            Maximum number of iterations (OpenSees default 10)
        rel_tol: float, optional
            Relative tolerance (OpenSees default 1.0e-4)
        abs_tol: float, optional
            Absolute tolerance (OpenSees default 1.0e-8)
        verbose: bool, optional
            If True, OpenSees prints information during the iterations

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> mat_a = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.3, rho=0.0)
        >>> mat_b = o3.nd_material.ElasticIsotropic(osi, e_mod=10000.0, nu=0.2, rho=0.0)
        >>> o3.nd_material.Series3D(osi, mats=[mat_a, mat_b], weights=[0.4, 0.6])
        """
        self.osi = osi
        self.mats = list(mats)
        self.weights = None if weights is None else [float(x) for x in weights]
        self.max_iter = None if max_iter is None else int(max_iter)
        self.rel_tol = None if rel_tol is None else float(rel_tol)
        self.abs_tol = None if abs_tol is None else float(abs_tol)
        self.verbose = verbose
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, *[x.tag for x in self.mats]]
        if self.weights is not None:
            self._parameters += ['-weights', *self.weights]
        if self.max_iter is not None:
            self._parameters += ['-maxIter', self.max_iter]
        if self.rel_tol is not None:
            self._parameters += ['-relTol', self.rel_tol]
        if self.abs_tol is not None:
            self._parameters += ['-absTol', self.abs_tol]
        if self.verbose:
            self._parameters.append('-verbose')
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ElasticIsotropic3DThermal(NDMaterialBase):
    """
    The ElasticIsotropic3DThermal NDMaterial Class

    This command is used to construct a thermal elastic isotropic material object. The alias ElasticIsotropicThermal
    is also available.
    """
    op_type = 'ElasticIsotropic3DThermal'

    def __init__(self, osi, e_mod, nu, rho=0.0, alpha=0.0, soft=None):
        """
        Initial method for ElasticIsotropic3DThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        rho: float, optional
            Mass density
        alpha: float, optional
            Coefficient of thermal expansion
        soft: str, optional
            Temperature softening: '-cSoft' (concrete) or '-sSoft' (steel)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.ElasticIsotropic3DThermal(osi, e_mod=30000.0, nu=0.2, rho=0.0, alpha=1e-5)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        self.alpha = float(alpha)
        self.soft = soft
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        # OpenSees only reads rho and alpha when both are present, so both are always sent
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.rho, self.alpha]
        if self.soft is not None:
            self._parameters.append(self.soft)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


ElasticIsotropicThermal = ElasticIsotropic3DThermal


class J2PlasticityThermal(NDMaterialBase):
    """
    The J2PlasticityThermal NDMaterial Class

    This command is used to construct a thermal J2 (von Mises) plasticity material with isotropic hardening.
    The alias J2Thermal is also available.
    """
    op_type = 'J2PlasticityThermal'

    def __init__(self, osi, k_mod, g_mod, sig0, sig_inf, delta, big_h, eta=None):
        """
        Initial method for J2PlasticityThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k_mod: float
            Bulk modulus
        g_mod: float
            Shear modulus
        sig0: float
            Initial yield stress
        sig_inf: float
            Final saturation yield stress
        delta: float
            Exponential hardening parameter
        big_h: float
            Linear hardening parameter
        eta: float, optional
            Viscoplastic parameter

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.J2PlasticityThermal(osi, k_mod=25000.0, g_mod=11500.0, sig0=250.0, sig_inf=300.0, delta=10.0, big_h=1000.0)
        """
        self.osi = osi
        self.k_mod = float(k_mod)
        self.g_mod = float(g_mod)
        self.sig0 = float(sig0)
        self.sig_inf = float(sig_inf)
        self.delta = float(delta)
        self.big_h = float(big_h)
        self.eta = None if eta is None else float(eta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k_mod, self.g_mod, self.sig0, self.sig_inf, self.delta, self.big_h]
        if self.eta is not None:
            self._parameters.append(self.eta)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


J2Thermal = J2PlasticityThermal


class PlateFiberMaterialThermal(NDMaterialBase):
    """
    The PlateFiberMaterialThermal NDMaterial Class

    This command is used to construct a thermal plate-fibre material wrapper, which converts a three-dimensional
    thermal material into a plate-fibre material. The alias PlateFiberThermal is also available.
    """
    op_type = 'PlateFiberMaterialThermal'

    def __init__(self, osi, other):
        """
        Initial method for PlateFiberMaterialThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the three-dimensional thermal nD material (it must provide a '3DThermal' copy, e.g.
            ElasticIsotropic3DThermal or J2PlasticityThermal)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> mat = o3.nd_material.ElasticIsotropic3DThermal(osi, e_mod=30000.0, nu=0.2, rho=0.0, alpha=1e-5)
        >>> o3.nd_material.PlateFiberMaterialThermal(osi, other=mat)
        """
        self.osi = osi
        self.other = other
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


PlateFiberThermal = PlateFiberMaterialThermal


class PlateFromPlaneStressThermal(NDMaterialBase):
    """
    The PlateFromPlaneStressThermal NDMaterial Class

    This command is used to construct a thermal plate material from a plane-stress material, adding an out-of-plane
    shear stiffness.
    """
    op_type = 'PlateFromPlaneStressThermal'

    def __init__(self, osi, other, g_mod):
        """
        Initial method for PlateFromPlaneStressThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the plane-stress nD material (any material that provides a plane-stress copy)
        g_mod: float
            Out-of-plane shear modulus

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30000.0, nu=0.2, rho=0.0)
        >>> o3.nd_material.PlateFromPlaneStressThermal(osi, other=mat, g_mod=12500.0)
        """
        self.osi = osi
        self.other = other
        self.g_mod = float(g_mod)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.g_mod]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PlateRebarMaterialThermal(NDMaterialBase):
    """
    The PlateRebarMaterialThermal NDMaterial Class

    This command is used to construct a thermal multi-dimensional reinforcement material from a uniaxial material.
    The alias PlateRebarThermal is also available.
    """
    op_type = 'PlateRebarMaterialThermal'

    def __init__(self, osi, other, angle):
        """
        Initial method for PlateRebarMaterialThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the uniaxial material
        angle: float
            Angle of the reinforcement layer, 90 (longitudinal) or 0 (transverse)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=6)
        >>> mat = o3.uniaxial_material.Steel01(osi, fy=300.0, e0=200000.0, b=0.01)
        >>> o3.nd_material.PlateRebarMaterialThermal(osi, other=mat, angle=90.0)
        """
        self.osi = osi
        self.other = other
        self.angle = float(angle)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.angle]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


PlateRebarThermal = PlateRebarMaterialThermal
