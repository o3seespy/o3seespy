from o3seespy.command.nd_material.base_material import NDMaterialBase


class ElasticIsotropic(NDMaterialBase):
    """
    The ElasticIsotropic NDMaterial Class
    
    This command is used to construct an ElasticIsotropic material object.
    """
    op_type = 'ElasticIsotropic'

    def __init__(self, osi, e_mod, nu, rho=0.0):
        """
        Initial method for ElasticIsotropic

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        rho: float, optional
            Mass density 

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.rho]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)

    def set_v(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'v', value, ele, eles)

    def set_rho(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'rho', value, ele, eles)

    @property
    def den(self):
        return self.rho

    @den.setter
    def den(self, value):
        self.rho = value




class ElasticOrthotropic(NDMaterialBase):
    """
    The ElasticOrthotropic NDMaterial Class
    
    This command is used to construct an ElasticOrthotropic material object.
    """
    op_type = 'ElasticOrthotropic'

    def __init__(self, osi, ex, ey, ez, nu_xy, nu_yz, nu_zx, gxy, gyz, gzx, rho=0.0):
        """
        Initial method for ElasticOrthotropic

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ex: float
            Elastic modulus in x direction
        ey: float
            Elastic modulus in y direction
        ez: float
            Elastic modulus in z direction
        nu_xy: float
            Poisson's ratios in x and y plane
        nu_yz: float
            Poisson's ratios in y and z plane
        nu_zx: float
            Poisson's ratios in z and x plane
        gxy: float
            Shear modulii in x and y plane
        gyz: float
            Shear modulii in y and z plane
        gzx: float
            Shear modulii in z and x plane
        rho: float, optional
            Mass density 

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.ElasticOrthotropic(osi, ex=1.0, ey=1.0, ez=1.0, nu_xy=1.0, nu_yz=1.0, nu_zx=1.0, gxy=1.0, gyz=1.0, gzx=1.0, rho=0.0)
        """
        self.osi = osi
        self.ex = float(ex)
        self.ey = float(ey)
        self.ez = float(ez)
        self.nu_xy = float(nu_xy)
        self.nu_yz = float(nu_yz)
        self.nu_zx = float(nu_zx)
        self.gxy = float(gxy)
        self.gyz = float(gyz)
        self.gzx = float(gzx)
        self.rho = float(rho)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ex, self.ey, self.ez, self.nu_xy, self.nu_yz, self.nu_zx, self.gxy, self.gyz, self.gzx, self.rho]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_e_mod_x(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Ex', value, ele, eles)

    def set_e_mod_y(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Ey', value, ele, eles)

    def set_e_mod_z(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Ez', value, ele, eles)

    def set_vyx(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'vyx', value, ele, eles)

    def set_vzy(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'vzy', value, ele, eles)

    def set_vxz(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'vxz', value, ele, eles)

    def set_g_mod_yx(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Gyx', value, ele, eles)

    def set_g_mod_zy(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Gzy', value, ele, eles)

    def set_g_mod_xz(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Gxz', value, ele, eles)

    def set_rho(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'rho', value, ele, eles)


class J2Plasticity(NDMaterialBase):
    """
    The J2Plasticity NDMaterial Class
    
    This command is used to construct an multi dimensional material object that has a von Mises (J2) yield criterium and
    isotropic hardening.
    """
    op_type = 'J2Plasticity'

    def __init__(self, osi, k_mod, g_mod, sig0, sig_inf, delta, big_h):
        """
        Initial method for J2Plasticity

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

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.J2Plasticity(osi, k_mod=1.0, g_mod=1.0, sig0=1.0, sig_inf=1.0, delta=1.0, big_h=1.0)
        """
        self.osi = osi
        self.k_mod = float(k_mod)
        self.g_mod = float(g_mod)
        self.sig0 = float(sig0)
        self.sig_inf = float(sig_inf)
        self.delta = float(delta)
        self.big_h = float(big_h)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k_mod, self.g_mod, self.sig0, self.sig_inf, self.delta, self.big_h]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_k(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'K', value, ele, eles)

    def set_mu(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'mu', value, ele, eles)

    def set_rho(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'rho', value, ele, eles)


class DruckerPrager(NDMaterialBase):
    """
    The DruckerPrager NDMaterial Class
    
    This command is used to construct an multi dimensional material object that has a Drucker-Prager yield criterium.
    """
    op_type = 'DruckerPrager'

    def __init__(self, osi, k_mod, g_mod, sigma_y, rho, rho_bar, kinf, ko, delta1, delta2, big_h, theta, den, p_atm=101e3):
        r"""
        Initial method for DruckerPrager

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k_mod: float
            Bulk modulus
        g_mod: float
            Shear modulus
        sigma_y: float
            Yield stress
        rho: float
            Frictional strength parameter
        rho_bar: float
            Controls evolution of plastic volume change, :math:`0\le rhobar \le rho`.
        kinf: float
            Nonlinear isotropic strain hardening parameter, :math:`kinf \ge 0`.
        ko: float
            Nonlinear isotropic strain hardening parameter, :math:`ko \ge 0`.
        delta1: float
            Nonlinear isotropic strain hardening parameter, :math:`delta1\ge 0`.
        delta2: float
            Tension softening parameter, :math:`delta2\ge 0`.
        big_h: float
            Linear hardening parameter, :math:`h \ge 0`.
        theta: float
            Controls relative proportions of isotropic and kinematic hardening, :math:`0 \le theta \le 1`.
        den: float
            Mass density of the material
        p_atm: float, optional
            Optional atmospheric pressure for update of elastic bulk and shear moduli

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.DruckerPrager(osi, k_mod=1.0, g_mod=1.0, sigma_y=1.0, rho=1.0, rho_bar=1.0, kinf=1.0, ko=1.0, delta1=1.0, delta2=1.0, big_h=1.0, theta=1.0, den=1.0, p_atm=101e3)
        """
        self.osi = osi
        self.k_mod = float(k_mod)
        self.g_mod = float(g_mod)
        self.sigma_y = float(sigma_y)
        self.rho = float(rho)
        self.rho_bar = float(rho_bar)
        self.kinf = float(kinf)
        self.ko = float(ko)
        self.delta1 = float(delta1)
        self.delta2 = float(delta2)
        self.big_h = float(big_h)
        self.theta = float(theta)
        self.den = float(den)
        self.p_atm = float(p_atm)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k_mod, self.g_mod, self.sigma_y, self.rho, self.rho_bar, self.kinf, self.ko, self.delta1, self.delta2, self.big_h, self.theta, self.den, self.p_atm]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_material_state(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'materialState', value, ele, eles)

    def set_frictional_strength(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'frictionalStrength', value, ele, eles)

    def set_nonassociative_term(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'nonassociativeTerm', value, ele, eles)

    def set_cohesive_intercept(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'cohesiveIntercept', value, ele, eles)

    def set_g_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'shearModulus', value, ele, eles)

    def set_bulk_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'bulkModulus', value, ele, eles)

    def set_update_material_stage(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'updateMaterialStage', value, ele, eles)

    def set_nu(self, nu, ele=None, eles=None, adj_g_mod=False):
        if adj_g_mod:
            g_mod = 3 * self.k_mod * (1 - 2 * nu) / (2 * (1 + nu))
            self.set_parameter(self.osi, 'shearModulus', g_mod, ele, eles)
        else:
            bulk_mod = 2 * self.g_mod * (1 + nu) / (3 * (1 - 2 * nu))
            self.set_parameter(self.osi, 'bulkModulus', bulk_mod, ele, eles)

    @property
    def nu(self):
        return (3 * self.k_mod - 2 * self.g_mod) / (2 * (3 * self.k_mod + self.g_mod))

    def update_eles_to_nonlinear(self, eles):
        from numpy import diff
        ele_tags = [ele.tag for ele in eles]
        ele_tags.sort()
        dd = max(diff(ele_tags))
        if dd == 1:
            etr = [ele_tags[0], ele_tags[-1]]
            # Note: materialState 1 has different G and K modulus
            self.set_parameter(self.osi, 'materialState', 2, ele=None, eles=None, ele_tag_range=etr, pval=None)
            return
        # from o3seespy import update_material_stage
        # update_material_stage(self.osi, self, 1)
        # self.set_parameter(self.osi, 'materialState', value, pval=None)
        # self.set_material_state(1)
        self.set_parameter(self.osi, 'materialState', 2, ele=None, eles=eles, pval=None)

    def update_eles_to_linear(self, eles):
        from numpy import diff
        ele_tags = [ele.tag for ele in eles]
        ele_tags.sort()
        dd = max(diff(ele_tags))
        if dd == 1:
            etr = [ele_tags[0], ele_tags[-1]]
            self.set_parameter(self.osi, 'materialState', 0, ele=None, eles=None, ele_tag_range=etr, pval=None)
            return
        self.set_parameter(self.osi, 'materialState', 0, ele=None, eles=eles, pval=None)

    @property
    def nu(self):
        return (3 * self.k_mod - 2 * self.g_mod) / (2 * (3 * self.k_mod + self.g_mod))

    @property
    def den(self):
        return self.density

    @den.setter
    def den(self, value):
        self.density = value


class Damage2p(NDMaterialBase):
    """
    The Damage2p NDMaterial Class
    
    This command is used to construct a three-dimensional material object that has a Drucker-Prager plasticity model
    coupled with a two-parameter damage model.
    """
    op_type = 'Damage2p'

    def __init__(self, osi, fcc, fct: float=None, e_mod: float=None, ni: float=None, gt: float=None, gc: float=None, rho_bar: float=None, big_h: float=None, theta: float=None, tangent: int=None):
        r"""
        Initial method for Damage2p

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fcc: float
            Concrete compressive strength, negative real value (positive input is changed in sign automatically)
        fct: float, optional
            Optional concrete tensile strength, positive real value (for concrete like materials is less than fcc),
            :math:`0.1*abs(fcc)` = :math:`4750*sqrt(abs(fcc))\text{ }if\text{ }abs(fcc)<2000` because fcc is assumed in mpa
            (see aci 318)
        e_mod: float, optional
            Optional young modulus, :math:`57000*sqrt(abs(fcc))` if :math:`abs(fcc)>2000` because fcc is assumed in psi
            (see aci 318)
        ni: float, optional
            Optional poisson coefficient, 0.15 (from comparison with tests by kupfer hilsdorf rusch 1969)
        gt: float, optional
            Optional tension fracture energy density, positive real value (integral of the stress-strain envelope in
            tension), :math:`1840*fct*fct/e` (from comparison with tests by gopalaratnam and shah 1985)
        gc: float, optional
            Optional compression fracture energy density, positive real value (integral of the stress-strain envelope
            after the peak in compression), :math:6250*fcc*fcc/e` (from comparison with tests by karsan and jirsa 1969)
        rho_bar: float, optional
            Optional parameter of plastic volume change, positive real value :math:`0=rhobar< sqrt(2/3)`, 0.2 (from
            comparison with tests by kupfer hilsdorf rusch 1969)
        big_h: float, optional
            Optional linear hardening parameter for plasticity, positive real value (usually less than e),
            :math:`0.25*e` (from comparison with tests by karsan and jirsa 1969 and gopalaratnam and shah 1985)
        theta: float, optional
            Optional ratio between isotropic and kinematic hardening, positive real value :math:`0=theta=1` (with: 0
            hardening kinematic only and 1 hardening isotropic only, 0.5 (from comparison with tests by karsan and jirsa 1969
            and gopalaratnam and shah 1985)
        tangent: int, optional
            Optional integer to choose the computational stiffness matrix, 0: computational tangent; 1: damaged secant
            stiffness (hint: in case of strong nonlinearities use it with krylov-newton algorithm)

        Examples
        --------
        >>> import o3seespy as o3
        >>> # Example is currently not working
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.Damage2p(osi, fcc=1.0, fct=1.0, e_mod=1.0, ni=1.0, gt=1.0, gc=1.0, rho_bar=1.0, big_h=1.0, theta=1.0, tangent=1.0)
        """
        self.osi = osi
        self.fcc = float(fcc)
        if fct is None:
            self.fct = None
        else:
            self.fct = float(fct)
        if e_mod is None:
            self.e_mod = None
        else:
            self.e_mod = float(e_mod)
        if ni is None:
            self.ni = None
        else:
            self.ni = float(ni)
        if gt is None:
            self.gt = None
        else:
            self.gt = float(gt)
        if gc is None:
            self.gc = None
        else:
            self.gc = float(gc)
        if rho_bar is None:
            self.rho_bar = None
        else:
            self.rho_bar = float(rho_bar)
        if big_h is None:
            self.big_h = None
        else:
            self.big_h = float(big_h)
        if theta is None:
            self.theta = None
        else:
            self.theta = float(theta)
        if tangent is None:
            self.tangent = None
        else:
            self.tangent = int(tangent)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fcc]
        if getattr(self, 'fct') is not None:
            self._parameters += ['-fct', self.fct]
        if getattr(self, 'e_mod') is not None:
            self._parameters += ['-E', self.e_mod]
        if getattr(self, 'ni') is not None:
            self._parameters += ['-ni', self.ni]
        if getattr(self, 'gt') is not None:
            self._parameters += ['-Gt', self.gt]
        if getattr(self, 'gc') is not None:
            self._parameters += ['-Gc', self.gc]
        if getattr(self, 'rho_bar') is not None:
            self._parameters += ['-rho_bar', self.rho_bar]
        if getattr(self, 'big_h') is not None:
            self._parameters += ['-H', self.big_h]
        if getattr(self, 'theta') is not None:
            self._parameters += ['-theta', self.theta]
        if getattr(self, 'tangent') is not None:
            self._parameters += ['-tangent', self.tangent]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PlaneStress(NDMaterialBase):
    """
    The PlaneStress NDMaterial Class
    
    This command is used to construct a plane-stress material wrapper which converts any three-dimensional material into
    a plane stress material via static condensation.
    """
    op_type = 'PlaneStress'

    def __init__(self, osi, mat3d):
        """
        Initial method for PlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mat3d: obj
            Object of perviously defined 3d ndmaterial material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> mat_3d = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
        >>> o3.nd_material.PlaneStress(osi, mat3d=mat_3d)
        """
        self.osi = osi
        self.mat3d = mat3d
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.mat3d.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_tangent(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Tangent', value, ele, eles)

    def set_stress(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'tangent', value, ele, eles)

    def set_stresses(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stress', value, ele, eles)

    def set_strain(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stresses', value, ele, eles)

    def set_strains(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'strain', value, ele, eles)

    @property
    def den(self):
        return self.rho

    @den.setter
    def den(self, value):
        self.rho = value


class PlaneStrain(NDMaterialBase):
    """
    The PlaneStrain NDMaterial Class
    
    This command is used to construct a plane-stress material wrapper which converts any three-dimensional material into
    a plane strain material by imposing plain strain conditions on the three-dimensional material.
    """
    op_type = 'PlaneStrain'

    def __init__(self, osi, mat3d):
        """
        Initial method for PlaneStrain

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mat3d: obj
            Integer object of previously defined 3d ndmaterial material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> mat_3d = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
        >>> o3.nd_material.PlaneStrain(osi, mat3d=mat_3d)
        """
        self.osi = osi
        self.mat3d = mat3d
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.mat3d.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_tangent(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Tangent', value, ele, eles)

    def set_stress(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'tangent', value, ele, eles)

    def set_stresses(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stress', value, ele, eles)

    def set_strain(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stresses', value, ele, eles)

    def set_strains(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'strain', value, ele, eles)

    @property
    def den(self):
        return self.rho

    @den.setter
    def den(self, value):
        self.rho = value


class MultiaxialCyclicPlasticity(NDMaterialBase):
    """
    The MultiaxialCyclicPlasticity NDMaterial Class
    
    This command is used to construct an multiaxial Cyclic Plasticity model for clays
    """
    op_type = 'MultiaxialCyclicPlasticity'

    def __init__(self, osi, rho, k_mod, g_mod, su, ho, h, m, beta, k_coeff):
        r"""
        Initial method for MultiaxialCyclicPlasticity

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        k_mod: float
            Buck modulus
        g_mod: float
            Maximum (small strain) shear modulus
        su: float
            Undrained shear strength, size of bounding surface :math:`r=\sqrt{8/3}*su`
        ho: float
            Linear kinematic hardening modulus of bounding surface
        h: float
            Hardening parameter
        m: float
            Hardening parameter
        beta: float
            Integration parameter, usually beta=0.5
        k_coeff: float
            Coefficient of earth pressure, k0

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.MultiaxialCyclicPlasticity(osi, rho=1.0, k_mod=1.0, g_mod=1.0, su=1.0, ho=1.0, h=1.0, m=1.0, beta=1.0, k_coeff=1.0)
        """
        self.osi = osi
        self.rho = float(rho)
        self.k_mod = float(k_mod)
        self.g_mod = float(g_mod)
        self.su = float(su)
        self.ho = float(ho)
        self.h = float(h)
        self.m = float(m)
        self.beta = float(beta)
        self.k_coeff = float(k_coeff)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.k_mod, self.g_mod, self.su, self.ho, self.h, self.m, self.beta, self.k_coeff]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    @property
    def den(self):
        return self.rho

    @den.setter
    def den(self, value):
        self.rho = value


class BoundingCamClay(NDMaterialBase):
    """
    The BoundingCamClay NDMaterial Class
    
    This command is used to construct a multi-dimensional bounding surface Cam Clay material object after Borja et al.
    (2001).
    """
    op_type = 'BoundingCamClay'

    def __init__(self, osi, mass_density, big_c, bulk_mod, ocr, mu_o, alpha, lamb, h, m):
        """
        Initial method for BoundingCamClay

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mass_density: float
            Mass density
        big_c: float
            Ellipsoidal axis ratio (defines shape of ellipsoidal loading/bounding surfaces)
        bulk_mod: float
            Initial bulk modulus
        ocr: float
            Overconsolidation ratio
        mu_o: float
            Initial shear modulus
        alpha: float
            Pressure-dependency parameter for modulii (greater than or equal to zero)
        lamb: float
            Soil compressibility index for virgin loading
        h: float
            Hardening parameter for plastic response inside of bounding surface (if h = 0, no hardening)
        m: float
            Hardening parameter (exponent) for plastic response inside of bounding surface (if m = 0, only linear
            hardening)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.BoundingCamClay(osi, mass_density=1.0, big_c=1.0, bulk_mod=1.0, ocr=1.0, mu_o=1.0, alpha=1.0, lamb=1.0, h=1.0, m=1.0)
        """
        self.osi = osi
        self.mass_density = float(mass_density)
        self.big_c = float(big_c)
        self.bulk_mod = float(bulk_mod)
        self.ocr = float(ocr)
        self.mu_o = float(mu_o)
        self.alpha = float(alpha)
        self.lamb = float(lamb)
        self.h = float(h)
        self.m = float(m)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.mass_density, self.big_c, self.bulk_mod, self.ocr, self.mu_o, self.alpha, self.lamb, self.h, self.m]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_material_state(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'materialState', value, ele, eles)

    @property
    def den(self):
        return self.mass_density

    @den.setter
    def den(self, value):
        self.mass_density = value


class PlateFiber(NDMaterialBase):
    """
    The PlateFiber NDMaterial Class
    
    This command is used to construct a plate-fiber material wrapper which converts any three-dimensional material into
    a plate fiber material (by static condensation) appropriate for shell analysis.
    """
    op_type = 'PlateFiber'

    def __init__(self, osi, three_d):
        """
        Initial method for PlateFiber

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        three_d: obj
            Material object for a previously-defined three-dimensional material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
        >>> o3.nd_material.PlateFiber(osi, three_d=mat)
        """
        self.osi = osi
        self.three_d = three_d
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.three_d.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_tangent(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Tangent', value, ele, eles)

    def set_stress(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'tangent', value, ele, eles)

    def set_stresses(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stress', value, ele, eles)

    def set_strain(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stresses', value, ele, eles)

    def set_strains(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'strain', value, ele, eles)


class FSAM(NDMaterialBase):
    """
    The FSAM NDMaterial Class
    
    This command is used to construct a nDMaterial FSAM (Fixed-Strut-Angle-Model, Figure 1, Kolozvari et al., 2015),
    which is a plane-stress constitutive model for simulating the behavior of RC panel elements under generalized,
    in-plane, reversed-cyclic loading conditions (Ulugtekin, 2010; Orakcal et al., 2012). In the FSAM
    constitutive model, the strain fields acting on concrete and reinforcing steel components of a
    RC panel are assumed to be equal to each other, implying perfect bond assumption between
    concrete and reinforcing steel bars. While the reinforcing steel bars develop uniaxial
    stresses under strains in their longitudinal direction, the behavior of concrete is
    defined using stress-strain relationships in biaxial directions, the orientation
    of which is governed by the state of cracking in concrete. Although the
    concrete stress-strain relationship used in the FSAM is fundamentally
    uniaxial in nature, it also incorporates biaxial softening effects
    including compression softening and biaxial damage. For transfer
    of shear stresses across the cracks, a friction-based
    elasto-plastic shear aggregate interlock model is
    adopted, together with a linear elastic model
    for representing dowel action on the
    reinforcing steel bars (Kolozvari,
    2013). Note that FSAM
    constitutive model
    is implemented to
    be used with Shear-Flexure Interaction model for RC walls (SFI_MVLEM), but it could be also used elsewhere.
    """
    op_type = 'FSAM'

    def __init__(self, osi, rho, s_x, s_y, conc, rou_x, rou_y, nu, alfadow):
        r"""
        Initial method for FSAM

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Material density
        s_x: obj
            Object of uniaxial_material simulating horizontal (x) reinforcement
        s_y: obj
            Object of uniaxial_material simulating vertical (y) reinforcement
        conc: obj
            Object of uniaxial_material simulating concrete, shall be used with uniaxial_material concretecm
        rou_x: float
            Reinforcing ratio in horizontal (x) direction (:math:`roux = _{s,x}/a_{gross,x}`)
        rou_y: float
            Reinforcing ratio in vertical (x) direction (:math:`rouy = _{s,y}/a_{gross,y}`)
        nu: float
            Concrete friction coefficient (:math:`0.0 < \nu < 1.5`)
        alfadow: float
            Stiffness coefficient of reinforcement dowel action (:math:`0.0 < alfadow < 0.05`)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3)
        >>> s_x = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> s_y = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        >>> conc = o3.uniaxial_material.ConcreteCM(osi, fpcc=1.0, epcc=1.0, ec=1.0, rc=1.0, xcrn=1.0, ft=1.0, et=1.0, rt=1.0, xcrp=1.0,
        >>>                                 gap_close=0)
        >>> o3.nd_material.FSAM(osi, rho=1.0, s_x=s_x, s_y=s_y, conc=conc, rou_x=1.0, rou_y=1.0, nu=1.0, alfadow=1.0)
        """
        self.osi = osi
        self.rho = float(rho)
        self.s_x = s_x
        self.s_y = s_y
        self.conc = conc
        self.rou_x = float(rou_x)
        self.rou_y = float(rou_y)
        self.nu = float(nu)
        self.alfadow = float(alfadow)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.s_x.tag, self.s_y.tag, self.conc.tag, self.rou_x, self.rou_y, self.nu, self.alfadow]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ManzariDafalias(NDMaterialBase):
    """
    The ManzariDafalias NDMaterial Class

    This command is used to construct a multi-dimensional Manzari-Dafalias(2004) material.
    """
    op_type = 'ManzariDafalias'

    def __init__(self, osi, g0, nu, e_init, m_c, c_c, lambda_c, e_0, ksi, p_atm, m_yield, h_0, c_h, n_b, a_0, n_d,
                 z_max, c_z, den, int_scheme=1, tan_type=0, jaco_type=1, tol_f=1.0e-7, tol_r=1.0e-7):
        r"""
        Initial method for ManzariDafalias

        Note: When in elastic mode the shear modulus is equal to the shear modulus at the atmospheric pressure

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        g0: float
            Shear modulus constant
        nu: float
            Poisson ratio
        e_init: float
            Initial void ratio
        m_c: float
            Critical state stress ratio
        c_c: float
            Ratio of critical state stress ratio in extension and compression
        lambda_c: float
            Critical state line constant
        e_0: float
            Critical void ratio at p = 0
        ksi: float
            Critical state line constant
        p_atm: float
            Atmospheric pressure
        m_yield: float
            Yield surface constant (radius of yield surface in stress ratio space)
        h_0: float
            Constant parameter
        c_h: float
            Constant parameter
        n_b: float
            Bounding surface parameter, :math:`n_b \ge 0`
        a_0: float
            Dilatancy parameter
        n_d: float
            Dilatancy surface parameter :math:`n_d \ge 0`
        z_max: float
            Fabric-dilatancy tensor parameter
        c_z: float
            Fabric-dilatancy tensor parameter
        den: float
            Mass density of the material
        int_scheme: int, optional (default=1)
            Integration scheme type:
                * 0 = Modified Euler constraining maximum energy increment (See Note 6)
                * 1 = Modified Euler with error control
                * 2 = Backward Euler (Implicit)
                * 3 = Runge Kutta 4th order (inconsistent results to other methods - 3&6 produce same)
                * 4 = Forward Euler constraining maximum energy increment (See Note 6)
                * 5 = Forward Euler
                * 6 = Runge-Kutta 4-th order constraining maximum energy increment (inconsistent results to other methods - 3&6 produce same)
                * 7 = Not implemented. runs int_scheme=9. Modified Euler constraining maximum strain increment
                * 8 = Not implemented. runs int_scheme=9. Runge-Kutta 4-th order constraining maximum strain increment
                * 9 = Forward Euler constraining maximum energy increment
                * 45 = Runge Kutta 45 with error control after Sloan [very slow]
            Notes:
                1. To use implicit integration, `int_scheme` must be equal to 2
                2. IS=3,6 - RK4 methods. produce same results under small time steps (diff to others)
                3. IS=0,1 - Modified Euler methods. produce same results under small time steps and same as Backward Euler.
                4. IS=4,5,9 - Forward Euler methods. produce same results under small time steps (diff to others)
                5. The maximum strain increment is hardcoded as 1e-5
                6. WARNING: The maximum energy increment is hardcoded as 1e-4 (not normalised, should use p_atm=101 (i.e. kPa))
                   also only does 2 substeps at half strain increment, if exceeds energy increment.
        tan_type: int, optional (default=0)
            Tangent type:
                * 0: Elastic Tangent
                * 1: Contiuum ElastoPlastic Tangent
                2: Consistent ElastoPlastic Tangent
        jaco_type: int, optional (default=1)
            Jacobian type:
                * 0: Finite Difference Jacobian
                * 1: Analytical Jacobian
        tol_f: float, optional (default=1.0e-7)
        tol_r: float, optional (default=1.0e-7)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.ManzariDafalias(osi, g0=111.0, nu=0.05, e_init=0.72, m_c=1.27, c_c=0.712, lambda_c=0.049, e_0=0.845,
        >>> ksi=0.27, p_atm=101.3, m_yield=0.01, h_0=5.95, c_h=1.01, n_b=2.0, a_0=1.06, n_d=1.17, z_max=4.0, c_z=600.0, rho=1.6)
        """
        self.osi = osi
        self.g0 = float(g0)
        self.nu = float(nu)
        self.e_init = float(e_init)
        self.m_c = float(m_c)
        self.c_c = float(c_c)
        self.lambda_c = float(lambda_c)
        self.e_0 = float(e_0)
        self.ksi = float(ksi)
        self.p_atm = float(p_atm)
        self.m_yield = float(m_yield)
        self.h_0 = float(h_0)
        self.c_h = float(c_h)
        self.n_b = float(n_b)
        self.a_0 = float(a_0)
        self.n_d = float(n_d)
        self.z_max = float(z_max)
        self.c_z = float(c_z)
        self.den = float(den)
        self.int_scheme = int(int_scheme)
        self.tan_type = int(tan_type)
        self.jaco_type = int(jaco_type)
        self.tol_f = float(tol_f)
        self.tol_r = float(tol_r)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.g0, self.nu, self.e_init, self.m_c, self.c_c, self.lambda_c,
                            self.e_0, self.ksi, self.p_atm, self.m_yield, self.h_0, self.c_h, self.n_b, self.a_0,
                            self.n_d, self.z_max, self.c_z, self.den, self.int_scheme, self.tan_type, self.jaco_type,
                            self.tol_f, self.tol_r]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_update_material_stage(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'updateMaterialStage', value, ele, eles)

    def set_material_state(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'materialState', value, ele, eles)

    def set_integration_scheme(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'IntegrationScheme', value, ele, eles)

    def set_jacobian(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Jacobian', value, ele, eles)

    def set_ref_shear_modulus(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'refShearModulus', value, ele, eles)
    #
    # def set_g_mod(self, value, ele=None, eles=None):
    #     self.set_parameter(self.osi, 'ShearModulus', value, ele, eles)

    def set_nu(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'poissonRatio', value, ele, eles)

    def set_void_ratio(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'voidRatio', value, ele, eles)

    def set_stress_correction(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stressCorrection', value, ele, eles)

    def update_to_nonlinear(self):
        from o3seespy import update_material_stage
        update_material_stage(self.osi, self, 1)

    def update_to_linear(self):
        from o3seespy import update_material_stage
        update_material_stage(self.osi, self, 0)



class PM4Silt(NDMaterialBase):
    """
    The PM4Silt NDMaterial Class

    Code Developed by: **Long Chen** and `pedro <https://www.ce.washington.edu/facultyfinder/pedro-arduino>`_ at
    U.Washington.This command is used to construct a 2-dimensional PM4Silt material.
    """
    op_type = 'PM4Silt'

    def __init__(self, osi, g_o, h_po, den, s_u=None, su_rat=None, su_factor=None, p_atm=101.3, nu=0.3, n_g=0.75,
                 h0=None, e_init=0.9, lamb=0.06, phicv=32.0, nb_wet=0.8, nb_dry=0.5, nd=0.3, ado=0.8, ru_max=None,
                 zmax=None, cz=100.0, ce=None, cgd=None, ckaf=4.0, m_m=0.01, cg_consol=2.0):
        r"""
        Initial method for PM4Silt

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance

        g_o: float
            Shear modulus constant
        h_po: float
            Contraction rate parameter
        s_u: float
            Undrained shear strength
        su_rat: float
            Undrained shear strength ratio.
        den: float

        su_factor: float
        p_atm: float
            Atmospheric pressure
        nu: float
            Optional: poisson’s ratio. default value is 0.3.
        n_g: float
            Optional: shear modulus exponent. default value is 0.75.
        h0: float
            Optional: variable that adjusts the ratio of plastic modulus to elastic modulus. default value is 0.5.
        e_init: float
            Optional: initial void ratios. default value is 0.90.
        lamb: float
            Optional: the slope of critical state line in e-ln(p) space. default value is 0.060.
        phicv: float
            Optional: critical state effective friction angle. default value is 32 degrees.
        nb_wet: float
            Optional: bounding surface parameter for loose of critical state conditions :math:`1.0 \geq nb_wet \geq
            0.01`. default value is 0.8. in cyclic loading
        nb_dry: float
            Optional: bounding surface parameter for dense of critical state conditions :math:`nb_dry \geq 0`. default
            value is 0.5.
        nd: float
            Optional: dilatancy surface parameter :math:`nd \geq 0`. default value is 0.3.
        ado: float
            Optional: dilatancy parameter. default value is 0.8. with accumulation of fabric
        ru_max: float
            Optional: maximum pore pressure ratio based on p’.
        zmax: None

        cz: float
            Optional: fabric-dilatancy tensor parameter. default value is 100.0.
        ce: float
            Optional: variable that adjusts the rate of strain accumulation in cyclic loading
        cgd: float

        ckaf: float
            Optional: variable that controls the effect that sustained static shear stresses have on plastic modulus.
            default value is 4.0.
        m_m: float
            Optional: yield surface constant (radius of yield surface in stress ratio space). default value is 0.01.
        cg_consol: float
            Optional: reduction factor of elastic modulus for reconsolidation. :math:`cg_consol \geq 1`. default value
            is 2.0.
        """
        self.osi = osi
        if s_u is not None:
            self.s_u = float(s_u)
        else:
            self.s_u = -1.0
        if su_rat is not None:
            self.su_rat = float(su_rat)
        else:
            self.su_rat = -1.0
        self.g_o = float(g_o)
        self.h_po = float(h_po)
        self.den = float(den)
        if su_factor is not None:
            self.su_factor = float(su_factor)
        else:
            self.su_factor = -1.0
        self.p_atm = p_atm
        self.nu = float(nu)
        self.n_g = float(n_g)
        if h0 is None:
            self.h0 = -1.0
        else:
            self.h0 = float(h0)
        self.e_init = float(e_init)
        self.lamb = float(lamb)
        self.phicv = float(phicv)
        self.nb_wet = float(nb_wet)
        self.nb_dry = float(nb_dry)
        self.nd = float(nd)
        self.ado = float(ado)
        if ru_max is None:
            self.ru_max = -1.0
        else:
            self.ru_max = float(ru_max)
        if zmax is None:
            self.zmax = -1.0
        else:
            self.zmax = float(zmax)
        self.cz = float(cz)
        if ce is None:
            self.ce = -1.0
        else:
            self.ce = float(ce)
        if cgd is None:
            self.cgd = -1.0
        else:
            self.cgd = float(cgd)
        self.ckaf = float(ckaf)
        self.m_m = float(m_m)
        self.cg_consol = float(cg_consol)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.s_u, self.su_rat, self.g_o, self.h_po, self.den,
                            self.su_factor, self.p_atm, self.nu, self.n_g, self.h0, self.e_init, self.lamb, self.phicv,
                            self.nb_wet, self.nb_dry, self.nd, self.ado, self.ru_max, self.zmax, self.cz, self.ce,
                            self.cgd, self.ckaf, self.m_m, self.cg_consol]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def update_to_linear(self):
        from o3seespy import update_material_stage
        update_material_stage(self.osi, self, 0)

    def update_to_nonlinear(self):
        from o3seespy import update_material_stage
        update_material_stage(self.osi, self, 1)

    def set_nu(self, nu, ele=None, eles=None):
        from o3seespy import set_parameter
        if ele is not None:
            set_parameter(self.osi, value=nu, eles=[ele], args=['poissonRatio', 1])
        if eles is not None:
            set_parameter(self.osi, value=nu, eles=eles, args=['poissonRatio', 1])

    def set_material_state(self, value, ele=None, eles=None):
        from o3seespy import set_parameter
        if ele is not None:
            set_parameter(self.osi, value=value, eles=[ele], args=['materialState', 1])
        if eles is not None:
            set_parameter(self.osi, value=value, eles=eles, args=['materialState', 1])

    def set_first_call(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, pstr='FirstCall', pval=self.tag, value=value, ele=ele, eles=eles)


class StressDensity(NDMaterialBase):
    """
    The StressDensity NDMaterial Class (also available as StressDensityModel)

    OpenSees accepts the names StressDensityModel, StressDensity and stressDensity for this material, but versions up
    to 3.8.0 of the Python interpreter only accept StressDensityModel, so that name is sent.
    """
    op_type = "StressDensityModel"

    def __init__(self, osi, den, e_init, big_a, n, nu, a1, b1, a2, b2, a3, b3, fd, mu_0, mu_cyc, sc, big_m, p_atm,
                 ssls=None, hsl=None, pmin=None):
        """
        Initial method for StressDensity

        Parameters
        ----------
        den: float
            Mass density
        e_init: float
            Initial void ratio
        big_a: float
            Constant for elastic shear modulus
        n: float
            Pressure dependency exponent for elastic shear modulus
        nu: float
            Poisson's ratio
        a1: float
            Peak stress ratio coefficient (:math:`etamax = a1 + b1*is`)
        b1: float
            Peak stress ratio coefficient (:math:`etamax = a1 + b1*is`)
        a2: float
            Max shear modulus coefficient (:math:`gn_max = a2 + b2*is`)
        b2: float
            Max shear modulus coefficient (:math:`gn_max = a2 + b2*is`)
        a3: float
            Min shear modulus coefficient (:math:`gn_min = a3 + b3*is`)
        b3: float
            Min shear modulus coefficient (:math:`gn_min = a3 + b3*is`)
        fd: float
            Degradation constant
        mu_not: float
            Dilatancy coefficient (monotonic loading)
        mu_cyc: float
            Dilatancy coefficient (cyclic loading)
        sc: float
            Dilatancy strain
        big_m: float
            Critical state stress ratio
        patm: float
            Atmospheric pressure (in appropriate units)
        ssls: list, optional
            Void ratio of quasi steady state (qss-line) at pressures [pmin, 10kpa, 30kpa, 50kpa, 100kpa, 200kpa, 400kpa]
            (7 values, default = [0.877, 0.877, 0.873, 0.870, 0.860, 0.850, 0.833])
        hsl: float, optional
            Void ratio of upper reference state (ur-line) for all pressures (default = 0.895)
        pmin: float, optional
            Pressure corresponding to ssl1 (default = 1.0 kpa).
            ssls, hsl and pmin are sent together (the OpenSees parser needs all 9 values or none), so giving one
            of them sends the others with their defaults.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> o3.nd_material.StressDensity(osi, den=1.8, e_init=0.8, big_a=250.0, n=0.6, nu=0.1, a1=0.58, b1=0.023, a2=230.0, b2=65.0, a3=79.0, b3=16.0, fd=4.0, mu_0=0.22, mu_cyc=0.0, sc=0.0055, big_m=0.607, p_atm=98.1)
        """
        self.osi = osi
        self.den = float(den)
        self.e_init = float(e_init)
        self.big_a = float(big_a)
        self.n = float(n)
        self.nu = float(nu)
        self.a1 = float(a1)
        self.b1 = float(b1)
        self.a2 = float(a2)
        self.b2 = float(b2)
        self.a3 = float(a3)
        self.b3 = float(b3)
        self.fd = float(fd)
        self.mu_0 = float(mu_0)
        self.mu_cyc = float(mu_cyc)
        self.sc = float(sc)
        self.big_m = float(big_m)
        self.p_atm = float(p_atm)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat

        self._parameters = [self.op_type, self._tag, self.den, self.e_init, self.big_a, self.n, self.nu, self.a1, self.b1, self.a2,
                            self.b2, self.a3, self.b3, self.fd, self.mu_0, self.mu_cyc, self.sc, self.big_m,
                            self.p_atm]
        if ssls is not None or hsl is not None or pmin is not None:
            if ssls is None:
                ssls = [0.877, 0.877, 0.873, 0.870, 0.860, 0.850, 0.833]
            assert len(ssls) == 7, len(ssls)
            self.ssls = [float(x) for x in ssls]
            self.hsl = 0.895 if hsl is None else float(hsl)
            self.pmin = 1.0 if pmin is None else float(pmin)
            self._parameters += [*self.ssls, self.hsl, self.pmin]

        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class AcousticMedium(NDMaterialBase):
    """
    The AcousticMedium NDMaterial Class
    
    This command is used to construct an acoustic medium NDMaterial object.
    """
    op_type = 'AcousticMedium'

    def __init__(self, osi, k_mod, rho):
        """
        Initial method for AcousticMedium

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k_mod: float
            Bulk module of the acoustic medium
        rho: float
            Mass density of the acoustic medium

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.AcousticMedium(osi, k_mod=1.0, rho=1.0)
        """
        self.osi = osi
        self.k_mod = float(k_mod)
        self.rho = float(rho)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k_mod, self.rho]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_kf(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Kf', value, ele, eles)

    def set_rho(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'rho', value, ele, eles)

    def set_gamma(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'gamma', value, ele, eles)


class J23D(NDMaterialBase):
    """
    The J23D (3DJ2 / Simplified3DJ2) NDMaterial Class

    This command is used to construct a three-dimensional material object that has a von Mises (J2) yield criterion
    with combined linear kinematic and isotropic hardening and no viscosity (simplified J2 plasticity).
    OpenSees accepts the names 3DJ2 and Simplified3DJ2 for the same material; this class is also available as
    Simplified3DJ2.
    """
    op_type = '3DJ2'

    def __init__(self, osi, g_mod, k_mod, sig0, h_kin, h_iso):
        """
        Initial method for J23D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        g_mod: float
            Shear modulus
        k_mod: float
            Bulk modulus
        sig0: float
            Initial yield stress
        h_kin: float
            Linear kinematic hardening modulus
        h_iso: float
            Linear isotropic hardening modulus

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.J23D(osi, g_mod=76923.0, k_mod=166667.0, sig0=400.0, h_kin=0.0, h_iso=2000.0)
        """
        self.osi = osi
        self.g_mod = float(g_mod)
        self.k_mod = float(k_mod)
        self.sig0 = float(sig0)
        self.h_kin = float(h_kin)
        self.h_iso = float(h_iso)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.g_mod, self.k_mod, self.sig0, self.h_kin, self.h_iso]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


Simplified3DJ2 = J23D


class PlaneStressSimplifiedJ2(NDMaterialBase):
    """
    The PlaneStressSimplifiedJ2 NDMaterial Class

    This command is used to construct a plane stress material object that has a von Mises (J2) yield criterion with
    combined linear kinematic and isotropic hardening and no viscosity (simplified J2 plasticity).
    """
    op_type = 'PlaneStressSimplifiedJ2'

    def __init__(self, osi, g_mod, k_mod, sig0, h_kin, h_iso):
        """
        Initial method for PlaneStressSimplifiedJ2

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        g_mod: float
            Shear modulus
        k_mod: float
            Bulk modulus
        sig0: float
            Initial yield stress
        h_kin: float
            Linear kinematic hardening modulus
        h_iso: float
            Linear isotropic hardening modulus

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> o3.nd_material.PlaneStressSimplifiedJ2(osi, g_mod=76923.0, k_mod=166667.0, sig0=400.0, h_kin=0.0, h_iso=2000.0)
        """
        self.osi = osi
        self.g_mod = float(g_mod)
        self.k_mod = float(k_mod)
        self.sig0 = float(sig0)
        self.h_kin = float(h_kin)
        self.h_iso = float(h_iso)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.g_mod, self.k_mod, self.sig0, self.h_kin, self.h_iso]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ElasticIsotropic3D(NDMaterialBase):
    """
    The ElasticIsotropic3D NDMaterial Class

    This command is used to construct a three-dimensional linear elastic isotropic material object.
    """
    op_type = 'ElasticIsotropic3D'

    def __init__(self, osi, e_mod, nu, rho=0.0):
        """
        Initial method for ElasticIsotropic3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        rho: float, optional
            Mass density

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.ElasticIsotropic3D(osi, e_mod=30000.0, nu=0.2, rho=2.4e-9)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.rho]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ElasticPlaneStress(NDMaterialBase):
    """
    The ElasticPlaneStress NDMaterial Class

    This command is used to construct a linear elastic isotropic plane stress material object.
    """
    op_type = 'ElasticPlaneStress'

    def __init__(self, osi, e_mod, nu, rho=0.0):
        """
        Initial method for ElasticPlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        rho: float, optional
            Mass density

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> o3.nd_material.ElasticPlaneStress(osi, e_mod=30000.0, nu=0.2, rho=2.4e-9)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.rho]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ElasticOrthotropicPlaneStress(NDMaterialBase):
    """
    The ElasticOrthotropicPlaneStress NDMaterial Class

    This command is used to construct a linear elastic orthotropic plane stress material object.
    """
    op_type = 'ElasticOrthotropicPlaneStress'

    def __init__(self, osi, e1, e2, nu12, nu21, g12, rho=0.0):
        """
        Initial method for ElasticOrthotropicPlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e1: float
            Elastic modulus in direction 1
        e2: float
            Elastic modulus in direction 2
        nu12: float
            Poisson's ratio 12
        nu21: float
            Poisson's ratio 21
        g12: float
            Shear modulus in the 1-2 plane
        rho: float, optional
            Mass density

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> o3.nd_material.ElasticOrthotropicPlaneStress(osi, e1=140000.0, e2=10000.0, nu12=0.3, nu21=0.0214, g12=5000.0, rho=1.6e-9)
        """
        self.osi = osi
        self.e1 = float(e1)
        self.e2 = float(e2)
        self.nu12 = float(nu12)
        self.nu21 = float(nu21)
        self.g12 = float(g12)
        self.rho = float(rho)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e1, self.e2, self.nu12, self.nu21, self.g12, self.rho]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PressureDependentElastic3D(NDMaterialBase):
    """
    The PressureDependentElastic3D NDMaterial Class

    This command is used to construct a three-dimensional linear elastic isotropic material whose stiffness depends
    on the mean confining pressure.
    """
    op_type = 'PressureDependentElastic3D'

    def __init__(self, osi, e_mod, nu, rho=0.0, exp0=None, p_ref=None, p_cutoff=None):
        """
        Initial method for PressureDependentElastic3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Reference elastic modulus (at the reference pressure)
        nu: float
            Poisson's ratio
        rho: float, optional
            Mass density
        exp0: float, optional
            Pressure exponent (OpenSees default is 0.6)
        p_ref: float, optional
            Reference pressure (OpenSees default is 100.0)
        p_cutoff: float, optional
            Pressure cut-off below which the stiffness is no longer reduced (OpenSees default is 0.5).
            The optional values are positional in OpenSees, so giving a later value also sends the earlier
            ones with their defaults.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.PressureDependentElastic3D(osi, e_mod=20000.0, nu=0.3, rho=1.8, exp0=0.5, p_ref=100.0, p_cutoff=1.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.rho = float(rho)
        self.exp0 = None if exp0 is None else float(exp0)
        self.p_ref = None if p_ref is None else float(p_ref)
        self.p_cutoff = None if p_cutoff is None else float(p_cutoff)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.rho]
        if self.exp0 is not None or self.p_ref is not None or self.p_cutoff is not None:
            self._parameters.append(0.6 if self.exp0 is None else self.exp0)
        if self.p_ref is not None or self.p_cutoff is not None:
            self._parameters.append(100.0 if self.p_ref is None else self.p_ref)
        if self.p_cutoff is not None:
            self._parameters.append(self.p_cutoff)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Orthotropic(NDMaterialBase):
    """
    The Orthotropic NDMaterial Class

    This command is used to construct an orthotropic material wrapper that converts any previously defined
    three-dimensional (linear or nonlinear) isotropic material into an orthotropic one (Oller et al., 2003).
    """
    op_type = 'Orthotropic'

    def __init__(self, osi, iso_mat, ex, ey, ez, gxy, gyz, gzx, nu_xy, nu_yz, nu_zx, asigma_xx=1.0, asigma_yy=1.0,
                 asigma_zz=1.0, asigma_xyxy=1.0, asigma_yzyz=1.0, asigma_xzxz=1.0):
        """
        Initial method for Orthotropic

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        iso_mat: o3seespy.nd_material.NDMaterialBase
            A previously defined three-dimensional isotropic material
        ex: float
            Elastic modulus in the x direction
        ey: float
            Elastic modulus in the y direction
        ez: float
            Elastic modulus in the z direction
        gxy: float
            Shear modulus in the xy plane
        gyz: float
            Shear modulus in the yz plane
        gzx: float
            Shear modulus in the zx plane
        nu_xy: float
            Poisson's ratio xy
        nu_yz: float
            Poisson's ratio yz
        nu_zx: float
            Poisson's ratio zx
        asigma_xx: float, optional
            Ratio of the isotropic to the orthotropic strength in the x direction (must be > 0)
        asigma_yy: float, optional
            Ratio of the isotropic to the orthotropic strength in the y direction (must be > 0)
        asigma_zz: float, optional
            Ratio of the isotropic to the orthotropic strength in the z direction (must be > 0)
        asigma_xyxy: float, optional
            Ratio of the isotropic to the orthotropic shear strength in the xy plane (must be > 0)
        asigma_yzyz: float, optional
            Ratio of the isotropic to the orthotropic shear strength in the yz plane (must be > 0)
        asigma_xzxz: float, optional
            Ratio of the isotropic to the orthotropic shear strength in the xz plane (must be > 0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> iso_mat = o3.nd_material.ElasticIsotropic(osi, e_mod=200000.0, nu=0.3, rho=0.0)
        >>> o3.nd_material.Orthotropic(osi, iso_mat=iso_mat, ex=300000.0, ey=200000.0, ez=200000.0, gxy=76923.0, gyz=76923.0, gzx=76923.0, nu_xy=0.3, nu_yz=0.3, nu_zx=0.3, asigma_xx=0.667, asigma_yy=1.0, asigma_zz=1.0, asigma_xyxy=1.0, asigma_yzyz=1.0, asigma_xzxz=1.0)
        """
        self.osi = osi
        self.iso_mat = iso_mat
        self.ex = float(ex)
        self.ey = float(ey)
        self.ez = float(ez)
        self.gxy = float(gxy)
        self.gyz = float(gyz)
        self.gzx = float(gzx)
        self.nu_xy = float(nu_xy)
        self.nu_yz = float(nu_yz)
        self.nu_zx = float(nu_zx)
        self.asigma_xx = float(asigma_xx)
        self.asigma_yy = float(asigma_yy)
        self.asigma_zz = float(asigma_zz)
        self.asigma_xyxy = float(asigma_xyxy)
        self.asigma_yzyz = float(asigma_yzyz)
        self.asigma_xzxz = float(asigma_xzxz)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.iso_mat.tag, self.ex, self.ey, self.ez, self.gxy, self.gyz,
                            self.gzx, self.nu_xy, self.nu_yz, self.nu_zx, self.asigma_xx, self.asigma_yy,
                            self.asigma_zz, self.asigma_xyxy, self.asigma_yzyz, self.asigma_xzxz]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PlasticDamageConcrete3d(NDMaterialBase):
    """
    The PlasticDamageConcrete3d NDMaterial Class

    This command is used to construct a three-dimensional plastic-damage model for concrete, combining plasticity
    with separate tensile and compressive damage.
    """
    op_type = 'PlasticDamageConcrete3d'

    def __init__(self, osi, e_mod, nu, ft, fc, beta=None, ap=None, an=None, bn=None):
        """
        Initial method for PlasticDamageConcrete3d

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        ft: float
            Tensile strength
        fc: float
            Compressive strength (positive value)
        beta: float, optional
            Plasticity parameter (OpenSees default is 0.6)
        ap: float, optional
            Tensile damage evolution parameter (OpenSees default is 0.5)
        an: float, optional
            Compressive damage evolution parameter (OpenSees default is 2.0)
        bn: float, optional
            Compressive damage evolution parameter (OpenSees default is 0.75).
            The optional values are positional in OpenSees, so giving a later value also sends the earlier
            ones with their defaults.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.PlasticDamageConcrete3d(osi, e_mod=30000.0, nu=0.2, ft=3.0, fc=30.0, beta=0.6, ap=0.5, an=2.0, bn=0.75)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.ft = float(ft)
        self.fc = float(fc)
        self.beta = None if beta is None else float(beta)
        self.ap = None if ap is None else float(ap)
        self.an = None if an is None else float(an)
        self.bn = None if bn is None else float(bn)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.ft, self.fc]
        optional = [self.beta, self.ap, self.an, self.bn]
        defaults = [0.6, 0.5, 2.0, 0.75]
        n_opt = max([i + 1 for i, v in enumerate(optional) if v is not None], default=0)
        for i in range(n_opt):
            self._parameters.append(defaults[i] if optional[i] is None else optional[i])
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class CapPlasticity(NDMaterialBase):
    """
    The CapPlasticity NDMaterial Class

    This command is used to construct a three-dimensional cap plasticity material (Drucker-Prager failure surface
    with a hardening cap) for geomaterials such as rock and concrete.
    """
    op_type = 'CapPlasticity'

    def __init__(self, osi, ndm, rho, g_mod, k_mod, x=None, d=None, w=None, r=None, lamb=None, theta=None, beta=None,
                 alpha=None, t=None, tol=None):
        """
        Initial method for CapPlasticity

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ndm: int
            Number of dimensions (2 or 3)
        rho: float
            Mass density
        g_mod: float
            Shear modulus
        k_mod: float
            Bulk modulus
        x: float, optional
            Hardening cap parameter X
        d: float, optional
            Hardening cap parameter D
        w: float, optional
            Hardening cap parameter W
        r: float, optional
            Cap ellipticity R
        lamb: float, optional
            Failure surface parameter lambda
        theta: float, optional
            Failure surface parameter theta
        beta: float, optional
            Failure surface parameter beta
        alpha: float, optional
            Failure surface parameter alpha
        t: float, optional
            Tension cut-off (made negative if positive)
        tol: float, optional
            Yield tolerance.
            The ten optional values (x to tol) must all be given together, otherwise the OpenSees defaults are used.
            Note that the OpenSees parser (OPS_CapPlasticity) only reads them when exactly 10 arguments follow
            the tag, so with the full list they are currently ignored by the interpreter and the defaults are used.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.CapPlasticity(osi, ndm=3, rho=2.0, g_mod=1.0e10, k_mod=1.1e10)
        """
        self.osi = osi
        self.ndm = int(ndm)
        self.rho = float(rho)
        self.g_mod = float(g_mod)
        self.k_mod = float(k_mod)
        optional = [x, d, w, r, lamb, theta, beta, alpha, t, tol]
        n_given = len([v for v in optional if v is not None])
        if n_given not in (0, 10):
            raise ValueError('x, d, w, r, lamb, theta, beta, alpha, t and tol must be given together')
        self.x = None if x is None else float(x)
        self.d = None if d is None else float(d)
        self.w = None if w is None else float(w)
        self.r = None if r is None else float(r)
        self.lamb = None if lamb is None else float(lamb)
        self.theta = None if theta is None else float(theta)
        self.beta = None if beta is None else float(beta)
        self.alpha = None if alpha is None else float(alpha)
        self.t = None if t is None else float(t)
        self.tol = None if tol is None else float(tol)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ndm, self.rho, self.g_mod, self.k_mod]
        if n_given == 10:
            self._parameters += [self.x, self.d, self.w, self.r, self.lamb, self.theta, self.beta, self.alpha, self.t,
                                 self.tol]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TruncatedDP(NDMaterialBase):
    """
    The TruncatedDP NDMaterial Class

    This command is used to construct a Drucker-Prager material with a linear cap (truncated Drucker-Prager).
    OpenSees parses it with the same function as the LinearCap material (OPS_LinearCap).
    """
    op_type = 'TruncatedDP'

    def __init__(self, osi, ndm, rho, g_mod, k_mod, theta=None, alpha=None, t=None, tol=None):
        """
        Initial method for TruncatedDP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ndm: int
            Number of dimensions (2 or 3)
        rho: float
            Mass density
        g_mod: float
            Shear modulus
        k_mod: float
            Bulk modulus
        theta: float, optional
            Failure surface parameter theta (OpenSees default is 0.11)
        alpha: float, optional
            Failure surface parameter alpha (OpenSees default is 2.6614e7)
        t: float, optional
            Tension cut-off (OpenSees default is -2.0684e6)
        tol: float, optional
            Yield tolerance (OpenSees default is 1.0e-10).
            The optional values are positional in OpenSees, so giving a later value also sends the earlier
            ones with their defaults.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.TruncatedDP(osi, ndm=3, rho=2.0, g_mod=1.0e10, k_mod=1.1e10, theta=0.11, alpha=2.6614e7, t=-2.0684e6, tol=1.0e-10)
        """
        self.osi = osi
        self.ndm = int(ndm)
        self.rho = float(rho)
        self.g_mod = float(g_mod)
        self.k_mod = float(k_mod)
        self.theta = None if theta is None else float(theta)
        self.alpha = None if alpha is None else float(alpha)
        self.t = None if t is None else float(t)
        self.tol = None if tol is None else float(tol)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ndm, self.rho, self.g_mod, self.k_mod]
        optional = [self.theta, self.alpha, self.t, self.tol]
        defaults = [0.11, 2.6614e7, -2.0684e6, 1.0e-10]
        n_opt = max([i + 1 for i, v in enumerate(optional) if v is not None], default=0)
        for i in range(n_opt):
            self._parameters.append(defaults[i] if optional[i] is None else optional[i])
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class LinearElasticGGmax(NDMaterialBase):
    """
    The LinearElasticGGmax NDMaterial Class

    This command is used to construct a three-dimensional linear elastic material whose shear modulus is degraded
    with the maximum shear strain reached, following a G/Gmax curve (for equivalent-linear soil analyses).
    """
    op_type = 'LinearElasticGGmax'

    def __init__(self, osi, g_mod, k_or_nu, rho, curve_type, chi=None, params=None, strains=None, g_gmax=None):
        """
        Initial method for LinearElasticGGmax

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        g_mod: float
            Initial (small-strain) shear modulus
        k_or_nu: float
            Bulk modulus, or Poisson's ratio if the value is between -0.999 and 0.5
        rho: float
            Mass density
        curve_type: int
            G/Gmax curve type:
                * 0 = user defined curve (give strains and g_gmax)
                * 1 = Hardin-Drnevich (params=[reference shear strain])
                * 2 = Vucetic-Dobry (params=[plasticity index])
                * 3 = Darendeli (params=[plasticity index, mean effective stress in kPa, OCR])
        chi: float, optional
            Damping coefficient, the damping tangent is chi times the elastic tangent (OpenSees default is 0.0)
        params: list, optional
            Curve parameters for curve types 1 to 3 (up to 3 values). If given and chi is None, chi=0.0 is sent
            because OpenSees reads the first value as chi.
        strains: list, optional
            Shear strains of the user defined curve (curve_type=0, at least 2 points)
        g_gmax: list, optional
            G/Gmax values of the user defined curve (curve_type=0, same length as strains)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.LinearElasticGGmax(osi, g_mod=50000.0, k_or_nu=0.3, rho=1.8, curve_type=3, chi=0.0, params=[20.0, 100.0, 1.0])
        """
        self.osi = osi
        self.g_mod = float(g_mod)
        self.k_or_nu = float(k_or_nu)
        self.rho = float(rho)
        self.curve_type = int(curve_type)
        self.chi = None if chi is None else float(chi)
        self.params = None if params is None else [float(x) for x in params]
        self.strains = None if strains is None else [float(x) for x in strains]
        self.g_gmax = None if g_gmax is None else [float(x) for x in g_gmax]
        if self.curve_type == 0:
            if self.strains is None or self.g_gmax is None:
                raise ValueError('strains and g_gmax are required for curve_type=0')
            if len(self.strains) != len(self.g_gmax) or len(self.strains) < 2:
                raise ValueError('strains and g_gmax must have the same length (at least 2 points)')
            if self.params is not None:
                raise ValueError('params cannot be used with curve_type=0')
        else:
            if self.strains is not None or self.g_gmax is not None:
                raise ValueError('strains and g_gmax can only be used with curve_type=0')
            if self.params is not None and len(self.params) > 3:
                raise ValueError('params can have at most 3 values')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.g_mod, self.k_or_nu, self.rho, self.curve_type]
        if self.curve_type == 0:
            if self.chi is not None:
                self._parameters.append(self.chi)
            for strain, gg in zip(self.strains, self.g_gmax):
                self._parameters += [strain, gg]
        else:
            if self.chi is not None or self.params:
                self._parameters.append(0.0 if self.chi is None else self.chi)
            if self.params:
                self._parameters += self.params
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class UVCmultiaxial(NDMaterialBase):
    """
    The UVCmultiaxial NDMaterial Class

    This command is used to construct the multiaxial (three-dimensional) version of the Updated Voce-Chaboche (UVC)
    model, which combines Voce isotropic hardening with Chaboche nonlinear kinematic hardening (up to 8 backstresses).
    """
    op_type = 'UVCmultiaxial'

    def __init__(self, osi, e_mod, nu, fy, q_inf, b, d_inf, a, c_k, gamma_k):
        """
        Initial method for UVCmultiaxial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        fy: float
            Initial yield stress
        q_inf: float
            Maximum increase of the yield stress due to cyclic (isotropic) hardening
        b: float
            Saturation rate of q_inf (b > 0)
        d_inf: float
            Decrease of the initial yield stress due to discontinuous yielding (0.0 to neglect the updated model)
        a: float
            Saturation rate of d_inf (a > 0, any positive value if d_inf = 0)
        c_k: list
            Kinematic hardening parameters, one for each backstress (1 to 8 values)
        gamma_k: list
            Saturation rates of the kinematic hardening, one for each backstress (same length as c_k)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.UVCmultiaxial(osi, e_mod=191020.0, nu=0.3, fy=373.72, q_inf=141.47, b=15.20, d_inf=135.95, a=211.16, c_k=[25621.0, 942.18], gamma_k=[235.12, 3.16])
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.fy = float(fy)
        self.q_inf = float(q_inf)
        self.b = float(b)
        self.d_inf = float(d_inf)
        self.a = float(a)
        self.c_k = [float(x) for x in c_k]
        self.gamma_k = [float(x) for x in gamma_k]
        if len(self.c_k) != len(self.gamma_k):
            raise ValueError('c_k and gamma_k must have the same length')
        if not 1 <= len(self.c_k) <= 8:
            raise ValueError('The number of backstresses must be between 1 and 8')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.fy, self.q_inf, self.b, self.d_inf,
                            self.a, len(self.c_k)]
        for c, gamma in zip(self.c_k, self.gamma_k):
            self._parameters += [c, gamma]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class UVCplanestress(NDMaterialBase):
    """
    The UVCplanestress NDMaterial Class

    This command is used to construct the plane stress version of the Updated Voce-Chaboche (UVC) model, which
    combines Voce isotropic hardening with Chaboche nonlinear kinematic hardening (up to 8 backstresses). It is
    intended for plane stress elements and plate and shell sections.
    """
    op_type = 'UVCplanestress'

    def __init__(self, osi, e_mod, nu, fy, q_inf, b, d_inf, a, c_k, gamma_k):
        """
        Initial method for UVCplanestress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        nu: float
            Poisson's ratio
        fy: float
            Initial yield stress
        q_inf: float
            Maximum increase of the yield stress due to cyclic (isotropic) hardening
        b: float
            Saturation rate of q_inf (b > 0)
        d_inf: float
            Decrease of the initial yield stress due to discontinuous yielding (0.0 to neglect the updated model)
        a: float
            Saturation rate of d_inf (a > 0, any positive value if d_inf = 0)
        c_k: list
            Kinematic hardening parameters, one for each backstress (1 to 8 values)
        gamma_k: list
            Saturation rates of the kinematic hardening, one for each backstress (same length as c_k)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> o3.nd_material.UVCplanestress(osi, e_mod=191020.0, nu=0.3, fy=373.72, q_inf=141.47, b=15.20, d_inf=135.95, a=211.16, c_k=[25621.0, 942.18], gamma_k=[235.12, 3.16])
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.fy = float(fy)
        self.q_inf = float(q_inf)
        self.b = float(b)
        self.d_inf = float(d_inf)
        self.a = float(a)
        self.c_k = [float(x) for x in c_k]
        self.gamma_k = [float(x) for x in gamma_k]
        if len(self.c_k) != len(self.gamma_k):
            raise ValueError('c_k and gamma_k must have the same length')
        if not 1 <= len(self.c_k) <= 8:
            raise ValueError('The number of backstresses must be between 1 and 8')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.fy, self.q_inf, self.b, self.d_inf,
                            self.a, len(self.c_k)]
        for c, gamma in zip(self.c_k, self.gamma_k):
            self._parameters += [c, gamma]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class VonPapaDamage(NDMaterialBase):
    """
    The VonPapaDamage NDMaterial Class

    This command is used to construct a plane stress orthotropic damage material for fibre-reinforced composite
    plies, with separate tensile and compressive damage in the fibre, matrix and shear directions.
    """
    op_type = 'VonPapaDamage'

    def __init__(self, osi, e1, e2, nu12, nu21, g12, rho, xt, xc, yt, yc, s, c1, c2, c3, c4, c5, c6, c7, c8, c9, b):
        """
        Initial method for VonPapaDamage

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e1: float
            Elastic modulus in the fibre direction (1)
        e2: float
            Elastic modulus in the transverse direction (2)
        nu12: float
            Poisson's ratio 12
        nu21: float
            Poisson's ratio 21
        g12: float
            In-plane shear modulus
        rho: float
            Mass density
        xt: float
            Tensile strength in direction 1
        xc: float
            Compressive strength in direction 1
        yt: float
            Tensile strength in direction 2
        yc: float
            Compressive strength in direction 2
        s: float
            In-plane shear strength
        c1: float
            Damage evolution coefficient 1
        c2: float
            Damage evolution coefficient 2
        c3: float
            Damage evolution coefficient 3
        c4: float
            Damage evolution coefficient 4
        c5: float
            Damage evolution coefficient 5
        c6: float
            Damage evolution coefficient 6
        c7: float
            Damage evolution coefficient 7
        c8: float
            Damage evolution coefficient 8
        c9: float
            Damage evolution coefficient 9
        b: float
            Weighting of the compressive damage in the total damage of directions 1 and 2

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> o3.nd_material.VonPapaDamage(osi, e1=140000.0, e2=10000.0, nu12=0.3, nu21=0.0214, g12=5000.0, rho=1.6e-9, xt=2000.0, xc=1500.0, yt=50.0, yc=200.0, s=80.0, c1=0.5, c2=2.0, c3=0.1, c4=1.0, c5=2.0, c6=1.5, c7=0.5, c8=0.1, c9=0.05, b=0.2)
        """
        self.osi = osi
        self.e1 = float(e1)
        self.e2 = float(e2)
        self.nu12 = float(nu12)
        self.nu21 = float(nu21)
        self.g12 = float(g12)
        self.rho = float(rho)
        self.xt = float(xt)
        self.xc = float(xc)
        self.yt = float(yt)
        self.yc = float(yc)
        self.s = float(s)
        self.c1 = float(c1)
        self.c2 = float(c2)
        self.c3 = float(c3)
        self.c4 = float(c4)
        self.c5 = float(c5)
        self.c6 = float(c6)
        self.c7 = float(c7)
        self.c8 = float(c8)
        self.c9 = float(c9)
        self.b = float(b)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e1, self.e2, self.nu12, self.nu21, self.g12, self.rho,
                            self.xt, self.xc, self.yt, self.yc, self.s, self.c1, self.c2, self.c3, self.c4, self.c5,
                            self.c6, self.c7, self.c8, self.c9, self.b]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ASDConcrete3D(NDMaterialBase):
    """
    The ASDConcrete3D NDMaterial Class

    This command is used to construct an ASDConcrete3D material, a plastic-damage model for concrete and masonry
    like materials based on continuum-damage theory, with optional IMPL-EX integration (Petracca, Camata, ASDEA
    Software). The tensile and compressive hardening-softening laws are given as lists of total strain, stress and
    damage values.
    """
    op_type = 'ASDConcrete3D'

    def __init__(self, osi, e_mod, nu, te=None, ts=None, ce=None, cs=None, td=None, cd=None, rho=None, kc=None,
                 implex=False, implex_control=None, implex_alpha=None, eta=None, tangent=False,
                 auto_regularization=None, cdf=None, crack_planes=None, fc=None, ft=None):
        """
        Initial method for ASDConcrete3D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Young's modulus
        nu: float
            Poisson's ratio
        te: list, optional
            Total strain values of the tensile hardening-softening law (sent as -Te)
        ts: list, optional
            Stress values of the tensile hardening-softening law (sent as -Ts, same length as te)
        ce: list, optional
            Total strain values of the compressive hardening-softening law (sent as -Ce)
        cs: list, optional
            Stress values of the compressive hardening-softening law (sent as -Cs, same length as ce)
        td: list, optional
            Damage values of the tensile law (sent as -Td, same length as te, default no stiffness degradation)
        cd: list, optional
            Damage values of the compressive law (sent as -Cd, same length as ce, default no stiffness degradation)
        rho: float, optional
            Mass density
        kc: float, optional
            Shape coefficient of the failure surface in triaxial compression (2/3 <= kc <= 1, OpenSees default 2/3)
        implex: bool, optional
            If True, use the IMPL-EX integration scheme
        implex_control: list, optional
            [implexErrorTolerance, implexTimeReductionLimit], activates the control of the IMPL-EX error
            (suggested values [0.05, 0.01])
        implex_alpha: float, optional
            Coefficient of the explicit extrapolation of the internal variables in IMPL-EX (0 to 1, default 1)
        eta: float, optional
            Viscosity parameter, if given the rate-dependent model is used
        tangent: bool, optional
            If True, use the tangent constitutive matrix instead of the secant stiffness
        auto_regularization: float, optional
            Reference characteristic length lch_ref, activates the automatic regularization of the fracture energy
        cdf: float, optional
            Cross-damage-factor controlling the dilatancy (cdf >= 0, default 0)
        crack_planes: list, optional
            [nct, ncc, smoothingAngle], activates the anisotropy of the internal variables (suggested [4, 4, 45.0])
        fc: float, optional
            Compressive strength, used by OpenSees to generate the laws automatically when the lists are not given
            (not available in older OpenSees versions)
        ft: float, optional
            Tensile strength, used with fc (default 0.1 * fc)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> o3.nd_material.ASDConcrete3D(osi, e_mod=30000.0, nu=0.2, te=[0.0001, 0.0002, 0.001], ts=[3.0, 2.0, 0.1], td=[0.0, 0.4, 0.97], ce=[0.0005, 0.001, 0.002, 0.006], cs=[15.0, 30.0, 20.0, 3.0], cd=[0.0, 0.0, 0.3, 0.9])
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.te = None if te is None else [float(x) for x in te]
        self.ts = None if ts is None else [float(x) for x in ts]
        self.ce = None if ce is None else [float(x) for x in ce]
        self.cs = None if cs is None else [float(x) for x in cs]
        self.td = None if td is None else [float(x) for x in td]
        self.cd = None if cd is None else [float(x) for x in cd]
        self.rho = None if rho is None else float(rho)
        self.kc = None if kc is None else float(kc)
        self.implex = bool(implex)
        self.implex_control = None if implex_control is None else [float(x) for x in implex_control]
        self.implex_alpha = None if implex_alpha is None else float(implex_alpha)
        self.eta = None if eta is None else float(eta)
        self.tangent = bool(tangent)
        self.auto_regularization = None if auto_regularization is None else float(auto_regularization)
        self.cdf = None if cdf is None else float(cdf)
        if crack_planes is None:
            self.crack_planes = None
        else:
            if len(crack_planes) != 3:
                raise ValueError('crack_planes must have 3 values')
            self.crack_planes = [int(crack_planes[0]), int(crack_planes[1]), float(crack_planes[2])]
        self.fc = None if fc is None else float(fc)
        self.ft = None if ft is None else float(ft)
        if self.implex_control is not None and len(self.implex_control) != 2:
            raise ValueError('implex_control must have 2 values')
        if self.fc is None:
            if self.te is None or self.ts is None or self.ce is None or self.cs is None:
                raise ValueError('te, ts, ce and cs are required unless fc is given')
        if (self.te is None) != (self.ts is None) or (self.ce is None) != (self.cs is None):
            raise ValueError('te and ts (and ce and cs) must be given together')
        if self.te is not None and len(self.te) != len(self.ts):
            raise ValueError('te and ts must have the same length')
        if self.ce is not None and len(self.ce) != len(self.cs):
            raise ValueError('ce and cs must have the same length')
        if self.td is not None and (self.te is None or len(self.td) != len(self.te)):
            raise ValueError('td must have the same length as te')
        if self.cd is not None and (self.ce is None or len(self.cd) != len(self.ce)):
            raise ValueError('cd must have the same length as ce')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu]
        if self.rho is not None:
            self._parameters += ['-rho', self.rho]
        if self.fc is not None:
            self._parameters += ['-fc', self.fc]
        if self.ft is not None:
            self._parameters += ['-ft', self.ft]
        if self.te is not None:
            self._parameters += ['-Te', *self.te, '-Ts', *self.ts]
        if self.td is not None:
            self._parameters += ['-Td', *self.td]
        if self.ce is not None:
            self._parameters += ['-Ce', *self.ce, '-Cs', *self.cs]
        if self.cd is not None:
            self._parameters += ['-Cd', *self.cd]
        if self.implex:
            self._parameters.append('-implex')
        if self.implex_control is not None:
            self._parameters += ['-implexControl', *self.implex_control]
        if self.implex_alpha is not None:
            self._parameters += ['-implexAlpha', self.implex_alpha]
        if self.crack_planes is not None:
            self._parameters += ['-crackPlanes', *self.crack_planes]
        if self.eta is not None:
            self._parameters += ['-eta', self.eta]
        if self.tangent:
            self._parameters.append('-tangent')
        if self.auto_regularization is not None:
            self._parameters += ['-autoRegularization', self.auto_regularization]
        if self.kc is not None:
            self._parameters += ['-Kc', self.kc]
        if self.cdf is not None:
            self._parameters += ['-cdf', self.cdf]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


StressDensityModel = StressDensity
