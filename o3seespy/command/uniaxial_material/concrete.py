from o3seespy.command.uniaxial_material.base_material import UniaxialMaterialBase



class Concrete01(UniaxialMaterialBase):
    """
    The Concrete01 UniaxialMaterial Class
    
    This command is used to construct a uniaxial Kent-Scott-Park concrete material object with degraded linear
    unloading/reloading stiffness according to the work of Karsan-Jirsa and no tensile strength. (REF: Fedeas).
    """
    op_type = 'Concrete01'

    def __init__(self, osi, fpc, epsc0, fpcu, eps_u):
        """
        Initial method for Concrete01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc: float
            Concrete compressive strength at 28 days (compression is negative)
        epsc0: float
            Concrete strain at maximum strength
        fpcu: float
            Concrete crushing strength
        eps_u: float
            Concrete strain at crushing strength

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete01(osi, fpc=1.0, epsc0=1.0, fpcu=1.0, eps_u=1.0)
        """
        self.osi = osi
        self.fpc = float(fpc)
        self.epsc0 = float(epsc0)
        self.fpcu = float(fpcu)
        self.eps_u = float(eps_u)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc, self.epsc0, self.fpcu, self.eps_u]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_fc(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fc', value, ele, eles)

    def set_epsco(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'epsco', value, ele, eles)

    def set_fcu(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fcu', value, ele, eles)

    def set_epscu(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'epscu', value, ele, eles)


class Concrete02(UniaxialMaterialBase):
    """
    The Concrete02 UniaxialMaterial Class
    
    This command is used to construct a uniaxial Kent-Scott-Park concrete material object with degraded linear
    unloading/reloading stiffness according to the work of Karsan-Jirsa and no tensile strength. (REF: Fedeas).
    """
    op_type = 'Concrete02'

    def __init__(self, osi, fpc, epsc0, fpcu, eps_u, lamb, ft, ets):
        """
        Initial method for Concrete02

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc: float
            Concrete compressive strength at 28 days (compression is negative)
        epsc0: float
            Concrete strain at maximum strength
        fpcu: float
            Concrete crushing strength
        eps_u: float
            Concrete strain at crushing strength
        lamb: float
            Ratio between unloading slope at $epscu and initial slope
        ft: float
            Tensile strength
        ets: float
            Tension softening stiffness (absolute value) (slope of the linear tension softening branch)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete02(osi, fpc=1.0, epsc0=1.0, fpcu=1.0, eps_u=1.0, lamb=1.0, ft=1.0, ets=1.0)
        """
        self.osi = osi
        self.fpc = float(fpc)
        self.epsc0 = float(epsc0)
        self.fpcu = float(fpcu)
        self.eps_u = float(eps_u)
        self.lamb = float(lamb)
        self.ft = float(ft)
        self.ets = float(ets)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc, self.epsc0, self.fpcu, self.eps_u, self.lamb, self.ft, self.ets]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Concrete04(UniaxialMaterialBase):
    """
    The Concrete04 UniaxialMaterial Class
    
    This command is used to construct a uniaxial Popovics concrete material object with degraded linear
    unloading/reloading stiffness according to the work of Karsan-Jirsa and tensile strength with exponential decay.
    """
    op_type = 'Concrete04'

    def __init__(self, osi, fc, epsc, epscu, ec, fct, et, beta=None):
        """
        Initial method for Concrete04

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Floating point values defining concrete compressive strength at 28 days (compression is negative)
        epsc: float
            Floating point values defining concrete strain at maximum strength
        epscu: float
            Floating point values defining concrete strain at crushing strength
        ec: float
            Floating point values defining initial stiffness
        fct: float
            Floating point value defining the maximum tensile strength of concrete 
        et: float
            Floating point value defining ultimate tensile strain of concrete 
        beta: float
            Floating point value defining the exponential curve parameter to define the residual stress (as a factor of
            ft) at etu 

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete04(osi, fc=1.0, epsc=1.0, epscu=1.0, ec=1.0, fct=1.0, et=1.0, beta=1.0)
        """
        self.osi = osi
        self.fc = float(fc)
        self.epsc = float(epsc)
        self.epscu = float(epscu)
        self.ec = float(ec)
        self.fct = float(fct)
        self.et = float(et)
        self.beta = beta
        if beta is not None:
            self.beta = float(beta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.epsc, self.epscu, self.ec, self.fct, self.et]
        if self.beta is not None:
            self._parameters.append(self.beta)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Concrete06(UniaxialMaterialBase):
    """
    The Concrete06 UniaxialMaterial Class
    
    This command is used to construct a uniaxial concrete material object with tensile strength, nonlinear tension
    stiffening and compressive behavior based on Thorenfeldt curve.
    """
    op_type = 'Concrete06'

    def __init__(self, osi, fc, e0, n, k, alpha1, fcr, ecr, b, alpha2):
        r"""
        Initial method for Concrete06

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        e0: float
            Strain  at compressive strength
        n: float
            Compressive shape factor
        k: float
            Post-peak compressive shape factor
        alpha1: float
            :math:`\alpha_1` parameter for compressive plastic strain definition
        fcr: float
            Tensile strength
        ecr: float
            Tensile strain at peak stress (fcr)
        b: float
            Exponent of the tension stiffening curve
        alpha2: float
            :math:`\alpha_2` parameter for tensile plastic strain definition

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete06(osi, fc=1.0, e0=1.0, n=1.0, k=1.0, alpha1=1.0, fcr=1.0, ecr=1.0, b=1.0, alpha2=1.0)
        """
        self.osi = osi
        self.fc = float(fc)
        self.e0 = float(e0)
        self.n = float(n)
        self.k = float(k)
        self.alpha1 = float(alpha1)
        self.fcr = float(fcr)
        self.ecr = float(ecr)
        self.b = float(b)
        self.alpha2 = float(alpha2)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.e0, self.n, self.k, self.alpha1, self.fcr, self.ecr, self.b, self.alpha2]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Concrete07(UniaxialMaterialBase):
    """
    The Concrete07 UniaxialMaterial Class
    
    Concrete07 is an implementation of Chang & Mander's 1994 concrete model with simplified unloading and reloading
    curves. Additionally the tension envelope shift with respect to the origin proposed by Chang and Mander has been
    removed. The model requires eight input parameters to define the monotonic envelope of confined and unconfined
    concrete in the following form:
    """
    op_type = 'Concrete07'

    def __init__(self, osi, fc, epsc, ec, ft, et, xp, xn, r):
        """
        Initial method for Concrete07

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        epsc: float
            Concrete strain at maximum compressive strength
        ec: float
            Initial elastic modulus of the concrete
        ft: float
            Tensile strength of concrete (tension is positive)
        et: float
            Tensile strain at max tensile strength of concrete
        xp: float
            Non-dimensional term that defines the strain at which the straight line descent begins in tension
        xn: float
            Non-dimensional term that defines the strain at which the straight line descent begins in compression
        r: float
            Parameter that controls the nonlinear descending branch

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete07(osi, fc=1.0, epsc=1.0, ec=1.0, ft=1.0, et=1.0, xp=1.0, xn=1.0, r=1.0)
        """
        self.osi = osi
        self.fc = float(fc)
        self.epsc = float(epsc)
        self.ec = float(ec)
        self.ft = float(ft)
        self.et = float(et)
        self.xp = float(xp)
        self.xn = float(xn)
        self.r = float(r)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.epsc, self.ec, self.ft, self.et, self.xp, self.xn, self.r]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Concrete01WithSITC(UniaxialMaterialBase):
    """
    The Concrete01WithSITC UniaxialMaterial Class
    
    This command is used to construct a modified uniaxial Kent-Scott-Park concrete material object with degraded linear
    unloading/reloading stiffness according to the work of Karsan-Jirsa and no tensile strength. The modification is to
    model the effect of Stuff In The Cracks (SITC).
    """
    op_type = 'Concrete01WithSITC'

    def __init__(self, osi, fpc, epsc0, fpcu, eps_u, end_strain_sitc=0.01):
        """
        Initial method for Concrete01WithSITC

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc: float
            Concrete compressive strength at 28 days (compression is negative)
        epsc0: float
            Concrete strain at maximum strength
        fpcu: float
            Concrete crushing strength
        eps_u: float
            Concrete strain at crushing strength
        end_strain_sitc: float, optional
            Optional, default = 0.03

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete01WithSITC(osi, fpc=1.0, epsc0=1.0, fpcu=1.0, eps_u=1.0, end_strain_sitc=0.01)
        """
        self.osi = osi
        self.fpc = float(fpc)
        self.epsc0 = float(epsc0)
        self.fpcu = float(fpcu)
        self.eps_u = float(eps_u)
        self.end_strain_sitc = float(end_strain_sitc)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc, self.epsc0, self.fpcu, self.eps_u, self.end_strain_sitc]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConfinedConcrete01(UniaxialMaterialBase):
    """
    The ConfinedConcrete01 UniaxialMaterial Class
    
    
    """
    op_type = 'ConfinedConcrete01'

    def __init__(self, osi, sec_type, fpc, ec, epscu_type, epscu_val, nu, l1, l2, l3, phis, big_s, fyh, es0, ha_ratio, mu, phi_lon, internal_args: list=None, wrap_args: list=None, gravel=False, silica=False, tol: float=None, max_num_iter: int=None, epscu_limit: float=None, st_ratio=None):
        """
        Initial method for ConfinedConcrete01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        sec_type: str
            Object for the transverse reinforcement configuration. see image below.
        fpc: float
            Unconfined cylindrical strength of concrete specimen.
        ec: float
            Initial elastic modulus of unconfined concrete.
        epscu_type: str
            Method to define confined concrete ultimate strain strain to the peak strength of the confined concrete in
            the range [0, epsculimit] then epsculimit (optional, default: 0.05) will be assumed as ultimate strain.
        epscu_val: float
            Value for the definition of the concrete ultimate strain
        nu: str
            Or |list|                definition for poisson's ratio. - ``['-nu', <value of poisson's ratio>]`` strain by
            means of the expression proposed by braga et al. (2006) with the upper bound equal to 0.5 strain by means of the
            expression proposed by braga et al. (2006) without any upper bound.
        l1: float
            Length/diameter of square/circular core section measured respect to the hoop center line.
        l2: float
            Additional dimensions when multiple hoops are being used.
        l3: float
            Additional dimensions when multiple hoops are being used.
        phis: float
            Hoop diameter. if section arrangement has multiple hoops it refers to the external hoop.
        big_s: float
            Hoop spacing.
        fyh: float
            Yielding strength of the hoop steel.
        es0: float
            Elastic modulus of the hoop steel.
        ha_ratio: float
            Hardening ratio of the hoop steel.
        mu: float
            Ductility factor of the hoop steel.
        phi_lon: float
            Diameter of longitudinal bars.
        internal_args: list, optional
            ``internalargs= [phisi, si, fyhi, es0i, haratioi, mui]`` optional parameters for defining the internal
            transverse reinforcement. if they are not specified they will be assumed equal to the external ones
        wrap_args: list, optional
            ``wrapargs=[cover, am, sw, ful, es0w]`` optional parameters required when section is strengthened with frp
            wraps.
        gravel: bool
            Unknown
        silica: bool
            Unknown
        tol: float, optional
            Unknown
        max_num_iter: int, optional
            Unknown
        epscu_limit: float, optional
            Unknown
        st_ratio: None, optional
            

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConfinedConcrete01(osi, sec_type='R', fpc=1.0, ec=1.0, epscu_type=1, epscu_val=1.0, nu=1, l1=1.0, l2=1.0, l3=1.0, phis=1.0, big_s=1.0, fyh=1.0, es0=1.0, ha_ratio=1.0, mu=1.0, phi_lon=1.0, gravel=1, tol=1.0, max_num_iter=1, epscu_limit=1.0, st_ratio=1)
        """
        self.osi = osi
        self.sec_type = sec_type
        self.fpc = float(fpc)
        self.ec = float(ec)
        self.epscu_type = epscu_type
        self.epscu_val = float(epscu_val)
        self.nu = nu
        self.l1 = float(l1)
        self.l2 = float(l2)
        self.l3 = float(l3)
        self.phis = float(phis)
        self.big_s = float(big_s)
        self.fyh = float(fyh)
        self.es0 = float(es0)
        self.ha_ratio = float(ha_ratio)
        self.mu = float(mu)
        self.phi_lon = float(phi_lon)
        self.internal_args = internal_args
        self.wrap_args = wrap_args
        self.gravel = gravel
        self.silica = silica
        if tol is None:
            self.tol = None
        else:
            self.tol = float(tol)
        if max_num_iter is None:
            self.max_num_iter = None
        else:
            self.max_num_iter = int(max_num_iter)
        if epscu_limit is None:
            self.epscu_limit = None
        else:
            self.epscu_limit = float(epscu_limit)
        self.st_ratio = st_ratio
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.sec_type, self.fpc, self.ec, self.epscu_type, self.epscu_val, self.nu, self.l1, self.l2, self.l3, self.phis, self.big_s, self.fyh, self.es0, self.ha_ratio, self.mu, self.phi_lon]
        if getattr(self, 'internal_args') is not None:
            self._parameters += ['-internal', *self.internal_args]
        if getattr(self, 'wrap_args') is not None:
            self._parameters += ['-wrap', *self.wrap_args]
        if getattr(self, 'gravel'):
            self._parameters += ['-gravel']
        if getattr(self, 'silica'):
            self._parameters += ['-silica']
        if getattr(self, 'tol') is not None:
            self._parameters += ['-tol', self.tol]
        if getattr(self, 'max_num_iter') is not None:
            self._parameters += ['-maxNumIter', self.max_num_iter]
        if getattr(self, 'epscu_limit') is not None:
            self._parameters += ['-epscuLimit', self.epscu_limit]
        if getattr(self, 'st_ratio') is not None:
            self._parameters += ['-stRatio', self.st_ratio]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_fc(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fc', value, ele, eles)

    def set_epsco(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'epsco', value, ele, eles)

    def set_fcu(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fcu', value, ele, eles)

    def set_epscu(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'epscu', value, ele, eles)


class ConcreteD(UniaxialMaterialBase):
    """
    The ConcreteD UniaxialMaterial Class
    
    This command is used to construct a concrete material based on the Chinese design code.
    """
    op_type = 'ConcreteD'

    def __init__(self, osi, fc, epsc, ft, epst, ec, alphac, alphat, cesp=0.25, etap=1.15):
        """
        Initial method for ConcreteD

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength
        epsc: float
            Concrete strain at corresponding to compressive strength
        ft: float
            Concrete tensile strength
        epst: float
            Concrete strain at corresponding to tensile strength
        ec: float
            Concrete initial elastic modulus
        alphac: float
            Compressive descending parameter
        alphat: float
            Tensile descending parameter
        cesp: float, optional
            Plastic parameter, recommended values: 0.2~0.3
        etap: float, optional
            Plastic parameter, recommended values: 1.0~1.3

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteD(osi, fc=1.0, epsc=1.0, ft=1.0, epst=1.0, ec=1.0, alphac=1.0, alphat=1.0, cesp=0.25, etap=1.15)
        """
        self.osi = osi
        self.fc = float(fc)
        self.epsc = float(epsc)
        self.ft = float(ft)
        self.epst = float(epst)
        self.ec = float(ec)
        self.alphac = float(alphac)
        self.alphat = float(alphat)
        self.cesp = float(cesp)
        self.etap = float(etap)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.epsc, self.ft, self.epst, self.ec, self.alphac, self.alphat, self.cesp, self.etap]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class FRPConfinedConcrete(UniaxialMaterialBase):
    """
    The FRPConfinedConcrete UniaxialMaterial Class
    
    This command is used to construct a uniaxial Megalooikonomou-Monti-Santini concrete material object with degraded
    linear unloading/reloading stiffness according to the work of Karsan-Jirsa and no tensile strength.
    """
    op_type = 'FRPConfinedConcrete'

    def __init__(self, osi, fpc1, fpc2, epsc0, big_d, c, ej, sj, tj, eju, big_s, fyl, fyh, dlong, dtrans, es, nu0, k, use_buck):
        """
        Initial method for FRPConfinedConcrete

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc1: float
            Concrete core compressive strength.
        fpc2: float
            Concrete cover compressive strength.
        epsc0: float
            Strain corresponding to unconfined concrete strength.
        big_d: float
            Diameter of the circular section.
        c: float
            Dimension of concrete cover (until the outer edge of steel stirrups)
        ej: float
            Elastic modulus of the fiber reinforced polymer (frp) jacket.
        sj: float
            Clear spacing of the frp strips - zero if frp jacket is continuous.
        tj: float
            Total thickness of the frp jacket.
        eju: float
            Rupture strain of the frp jacket from tensile coupons.
        big_s: float
            Spacing of the steel spiral/stirrups.
        fyl: float
            Yielding strength of longitudinal steel bars.
        fyh: float
            Yielding strength of the steel spiral/stirrups.
        dlong: float
            Diameter of the longitudinal bars of the circular section.
        dtrans: float
            Diameter of the steel spiral/stirrups.
        es: float
            Elastic modulus of steel.
        nu0: float
            Initial poisson's coefficient for concrete.
        k: float
            Reduction factor for the rupture strain of the frp jacket, recommended values 0.5-0.8.
        use_buck: float
            Frp jacket failure criterion due to buckling of longitudinal compressive steel bars (0 = not                
                                       include it, 1= to include it).

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.FRPConfinedConcrete(osi, fpc1=1.0, fpc2=1.0, epsc0=1.0, big_d=1.0, c=1.0, ej=1.0, sj=1.0, tj=1.0, eju=1.0, big_s=1.0, fyl=1.0, fyh=1.0, dlong=1.0, dtrans=1.0, es=1.0, nu0=1.0, k=1.0, use_buck=1.0)
        """
        self.osi = osi
        self.fpc1 = float(fpc1)
        self.fpc2 = float(fpc2)
        self.epsc0 = float(epsc0)
        self.big_d = float(big_d)
        self.c = float(c)
        self.ej = float(ej)
        self.sj = float(sj)
        self.tj = float(tj)
        self.eju = float(eju)
        self.big_s = float(big_s)
        self.fyl = float(fyl)
        self.fyh = float(fyh)
        self.dlong = float(dlong)
        self.dtrans = float(dtrans)
        self.es = float(es)
        self.nu0 = float(nu0)
        self.k = float(k)
        self.use_buck = float(use_buck)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc1, self.fpc2, self.epsc0, self.big_d, self.c, self.ej, self.sj, self.tj, self.eju, self.big_s, self.fyl, self.fyh, self.dlong, self.dtrans, self.es, self.nu0, self.k, self.use_buck]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_fc1(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fc1', value, ele, eles)

    def set_fc2(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fc2', value, ele, eles)

    def set_epsco(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'epsco', value, ele, eles)

    def set_d(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'D', value, ele, eles)

    def set_c(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'c', value, ele, eles)

    def set_ej(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Ej', value, ele, eles)

    def set_sj(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Sj', value, ele, eles)

    def set_tj(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'tj', value, ele, eles)

    def set_eju(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'eju', value, ele, eles)

    def set_s(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'S', value, ele, eles)

    def set_fyl(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fyl', value, ele, eles)

    def set_fyh(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fyh', value, ele, eles)

    def set_dlong(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'dlong', value, ele, eles)

    def set_dtrans(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'dtrans', value, ele, eles)

    def set_es(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Es', value, ele, eles)

    def set_vo(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'vo', value, ele, eles)

    def set_k(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'k', value, ele, eles)

    def set_use_buck(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'useBuck', value, ele, eles)


class FRPConfinedConcrete02JacketC(UniaxialMaterialBase):
    """
    The FRPConfinedConcrete02JacketC UniaxialMaterial Class
    
    | DEVELOPED AND IMPLEMENTED BY:| Jin-Yu LU, Southeast University, Nanjing, China| Guan LIN (guanlin@polyu.edu.hk),
    Hong Kong Polytechnic University, Hong Kong, China.

    Figure 1 Hysteretic Stress-Strain Relation.. image::
    /_static/FRPConfinedConcrete02/Figure1.pngThis command is used to construct a uniaxial hysteretic
    stress-strain model for fiber-reinforced polymer (FRP)-confined concrete. The envelope
    compressive stress-strain response is described by a parabolic first portion and a
    linear second portion with smooth connection between them (Figure 1). The
    hysteretic rules of compression are based on Lam and Teng’s (2009)
    model. The cyclic linear tension model of Yassin (1994) for
    unconfined concrete (as adopted in Concrete02) is used
    with slight modifications to describe the tensile behavior of FRP-confined concrete (Teng et al. 2015).
    """
    op_type = 'FRPConfinedConcrete02'

    def __init__(self, osi, fc0, ec, ec0, tfrp, efrp, erup, big_r, ft, ets, unit):
        """
        Initial method for FRPConfinedConcrete02JacketC

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc0: float
            Compressive strength of unconfined concrete (compression is negative)
        ec: float
            Elastic modulus of unconfined concrete (=4730√(-$fc0(mpa)))
        ec0: float
            Axial strain corresponding to unconfined concrete strength (≈ 0.002)
        tfrp: float
            Thickness of an frp jacket
        efrp: float
            Tensile elastic modulus of an frp jacket
        erup: float
            Hoop rupture strain of an frp jacket
        big_r: float
            Radius of circular column section
        ft: float
            Tensile strength of unconfined concrete (=0.632√(-$fc0(mpa)))
        ets: float
            Stiffness of tensile softening (≈ 0.05 ec)
        unit: int
            Unit indicator, unit = 1 for si metric units; unit = 0 for us customary units
        """
        self.osi = osi
        self.fc0 = float(fc0)
        self.ec = float(ec)
        self.ec0 = float(ec0)
        self.tfrp = float(tfrp)
        self.efrp = float(efrp)
        self.erup = float(erup)
        self.big_r = float(big_r)
        self.ft = float(ft)
        self.ets = float(ets)
        self.unit = int(unit)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc0, self.ec, self.ec0, '-JacketC', self.tfrp, self.efrp, self.erup, self.big_r, self.ft, self.ets, self.unit]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

class FRPConfinedConcrete02Ultimate(UniaxialMaterialBase):
    """
    The FRPConfinedConcrete02Ultimate UniaxialMaterial Class
    
    | DEVELOPED AND IMPLEMENTED BY:| Jin-Yu LU, Southeast University, Nanjing, China| Guan LIN (guanlin@polyu.edu.hk),
    Hong Kong Polytechnic University, Hong Kong, China.

    Figure 1 Hysteretic Stress-Strain Relation.. image::
    /_static/FRPConfinedConcrete02/Figure1.pngThis command is used to construct a uniaxial hysteretic
    stress-strain model for fiber-reinforced polymer (FRP)-confined concrete. The envelope
    compressive stress-strain response is described by a parabolic first portion and a
    linear second portion with smooth connection between them (Figure 1). The
    hysteretic rules of compression are based on Lam and Teng’s (2009)
    model. The cyclic linear tension model of Yassin (1994) for
    unconfined concrete (as adopted in Concrete02) is used
    with slight modifications to describe the tensile behavior of FRP-confined concrete (Teng et al. 2015).
    """
    op_type = 'FRPConfinedConcrete02'

    def __init__(self, osi, fc0, ec, ec0, fcu, ecu, ft, ets, unit):
        """
        Initial method for FRPConfinedConcrete02Ultimate

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc0: float
            Compressive strength of unconfined concrete (compression is negative)
        ec: float
            Elastic modulus of unconfined concrete (=4730√(-$fc0(mpa)))
        ec0: float
            Axial strain corresponding to unconfined concrete strength (≈ 0.002)
        fcu: float
            Ultimate stress of frp-confined concrete ($fcu ≥ $fc0)
        ecu: float
            Ultimate strain of frp-confined concrete
        ft: float
            Tensile strength of unconfined concrete (=0.632√(-$fc0(mpa)))
        ets: float
            Stiffness of tensile softening (≈ 0.05 ec)
        unit: float
            Unit indicator, unit = 1 for si metric units; unit = 0 for us customary units
        """
        self.osi = osi
        self.fc0 = float(fc0)
        self.ec = float(ec)
        self.ec0 = float(ec0)
        self.fcu = float(fcu)
        self.ecu = float(ecu)
        self.ft = float(ft)
        self.ets = float(ets)
        self.unit = float(unit)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc0, self.ec, self.ec0, '-Ultimate', self.fcu, self.ecu, self.ft, self.ets, self.unit]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteCM(UniaxialMaterialBase):
    """
    The ConcreteCM UniaxialMaterial Class
    
    This command is used to construct a uniaxialMaterial ConcreteCM (Kolozvari et al., 2015), which is a uniaxial
    hysteretic constitutive model for concrete developed by Chang and Mander (1994).
    """
    op_type = 'ConcreteCM'

    def __init__(self, osi, fpcc, epcc, ec, rc, xcrn, ft, et, rt, xcrp, gap_close: int=None, mon: int=None):
        r"""
        Initial method for ConcreteCM

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpcc: float
            Compressive strength (:math:`f'_c`)
        epcc: float
            Strain at compressive strength (:math:`\epsilon'_c`)
        ec: float
            Initial tangent modulus (:math:`e_c`)
        rc: float
            Shape parameter in tsai's equation defined for compression (:math:`r_c`)
        xcrn: float
            Non-dimensional critical strain on compression envelope (:math:`\epsilon^{-}_{cr}`, where the envelope curve
            starts following a straight line)
        ft: float
            Tensile strength (:math:`f_t`)
        et: float
            Strain at tensile strength (:math:`\epsilon_t`)
        rt: float
            Shape parameter in tsai's equation defined for tension (:math:`r_t`)
        xcrp: float
            Non-dimensional critical strain on tension envelope (:math:`\epsilon^{+}_{cr}`, where the envelope curve
            starts following a straight line - large value [e.g., 10000] recommended when tension stiffening is considered)
        gap_close: int, optional
            Optional, gapclose = 0, less gradual gap closure (default); gapclose = 1, more gradual gap closure.
            Cannot be combined with mon
        mon: int, optional
            Optional, monotonic stress-strain relationship only:  mon=1 (invoked in FSAM only), mon=0 (no impact since
            monotonic). Cannot be combined with gap_close

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteCM(osi, fpcc=-30.0, epcc=-0.002, ec=30000.0, rc=2.0, xcrn=1.3, ft=3.0, et=0.0001, rt=1.2, xcrp=10000.0, gap_close=0)
        """
        self.osi = osi
        self.fpcc = float(fpcc)
        self.epcc = float(epcc)
        self.ec = float(ec)
        self.rc = float(rc)
        self.xcrn = float(xcrn)
        self.ft = float(ft)
        self.et = float(et)
        self.rt = float(rt)
        self.xcrp = float(xcrp)

        if gap_close is None:
            self.gap_close = None
        else:
            self.gap_close = int(gap_close)
            if self.gap_close not in (0, 1):
                raise ValueError('gap_close must be 0 or 1')
        if mon is None:
            self.mon = None
        else:
            self.mon = int(mon)
            if self.mon not in (0, 1):
                raise ValueError('mon must be 0 or 1')
        if self.gap_close is not None and self.mon is not None:
            raise ValueError('gap_close and mon cannot both be given')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpcc, self.epcc, self.ec, self.rc, self.xcrn, self.ft, self.et, self.rt, self.xcrp]
        if getattr(self, 'gap_close') is not None:
            self._parameters += ['-GapClose', self.gap_close]
        if getattr(self, 'mon') is not None:
            self._parameters += [self.mon]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TDConcrete(UniaxialMaterialBase):
    """
    The TDConcrete UniaxialMaterial Class
    
    This command is used to construct a uniaxial time-dependent concrete material object with linear behavior in
    compression, nonlinear behavior in tension (REF: Tamai et al., 1988) and creep and shrinkage according to ACI 209R-92.
    """
    op_type = 'TDConcrete'

    def __init__(self, osi, fc, fct, ec, beta, t_d, epsshu, psish, tcr, phiu, psicr1, psicr2, tcast):
        """
        Initial method for TDConcrete

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        fct: float
            Concrete tensile strength (tension is positive)
        ec: float
            Concrete modulus of elasticity
        beta: float
            Tension softening parameter (tension softening exponent)
        t_d: float
            Analysis time at initiation of drying (in days)
        epsshu: float
            Ultimate shrinkage strain as per aci 209r-92 (shrinkage is negative)
        psish: float
            Fitting parameter of the shrinkage time evolution function as per aci 209r-92
        tcr: float
            Creep model age (in days)
        phiu: float
            Ultimate creep coefficient as per aci 209r-92
        psicr1: float
            Fitting parameter of the creep time evolution function as per aci 209r-92
        psicr2: float
            Fitting parameter of the creep time evolution function as per aci 209r-92
        tcast: float
            Analysis time corresponding to concrete casting (in days; minimum value 2.0)
        """
        self.osi = osi
        self.fc = float(fc)
        self.fct = float(fct)
        self.ec = float(ec)
        self.beta = float(beta)
        self.t_d = float(t_d)
        self.epsshu = float(epsshu)
        self.psish = float(psish)
        self.tcr = float(tcr)
        self.phiu = float(phiu)
        self.psicr1 = float(psicr1)
        self.psicr2 = float(psicr2)
        self.tcast = float(tcast)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.fct, self.ec, self.beta, self.t_d, self.epsshu, self.psish, self.tcr, self.phiu, self.psicr1, self.psicr2, self.tcast]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TDConcreteEXP(UniaxialMaterialBase):
    """
    The TDConcreteEXP UniaxialMaterial Class
    
    This command is used to construct a uniaxial time-dependent concrete material object with linear behavior in
    compression, nonlinear behavior in tension (REF: Tamai et al., 1988) and creep and shrinkage according to ACI 209R-92.
    """
    op_type = 'TDConcreteEXP'

    def __init__(self, osi, fc, fct, ec, beta, t_d, epsshu, psish, tcr, epscru, sig_cr, psicr1, psicr2, tcast):
        """
        Initial method for TDConcreteEXP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        fct: float
            Concrete tensile strength (tension is positive)
        ec: float
            Concrete modulus of elasticity
        beta: float
            Tension softening parameter (tension softening exponent)
        t_d: float
            Analysis time at initiation of drying (in days)
        epsshu: float
            Ultimate shrinkage strain as per aci 209r-92 (shrinkage is negative)
        psish: float
            Fitting parameter of the shrinkage time evolution function as per aci 209r-92
        tcr: float
            Creep model age (in days)
        epscru: float
            Ultimate creep strain (e.g., taken from experimental measurements)
        sig_cr: float
            Concrete compressive stress (input as negative) associated with $epscru (e.g., experimentally applied)
        psicr1: float
            Fitting parameter of the creep time evolution function as per aci 209r-92
        psicr2: float
            Fitting parameter of the creep time evolution function as per aci 209r-92
        tcast: float
            Analysis time corresponding to concrete casting (in days; minimum value 2.0)
        """
        self.osi = osi
        self.fc = float(fc)
        self.fct = float(fct)
        self.ec = float(ec)
        self.beta = float(beta)
        self.t_d = float(t_d)
        self.epsshu = float(epsshu)
        self.psish = float(psish)
        self.tcr = float(tcr)
        self.epscru = float(epscru)
        self.sig_cr = float(sig_cr)
        self.psicr1 = float(psicr1)
        self.psicr2 = float(psicr2)
        self.tcast = float(tcast)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.fct, self.ec, self.beta, self.t_d, self.epsshu, self.psish, self.tcr, self.epscru, self.sig_cr, self.psicr1, self.psicr2, self.tcast]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TDConcreteMC10(UniaxialMaterialBase):
    """
    The TDConcreteMC10 UniaxialMaterial Class
    
    This command is used to construct a uniaxial time-dependent concrete material object with linear behavior in
    compression, nonlinear behavior in tension (REF: Tamai et al., 1988) and creep and shrinkage according to fib
    Model Code 2010.
    """
    op_type = 'TDConcreteMC10'

    def __init__(self, osi, fc, fct, ec, ecm, beta, t_d, epsba, epsbb, epsda, epsdb, phiba, phibb, phida, phidb, tcast, cem):
        """
        Initial method for TDConcreteMC10

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        fct: float
            Concrete tensile strength (tension is positive)
        ec: float
            Concrete modulus of elasticity at loading age
        ecm: float
            Concrete modulus of elasticity at 28 days
        beta: float
            Tension softening parameter (tension softening exponent)
        t_d: float
            Analysis time at initiation of drying (in days)
        epsba: float
            Ultimate basic shrinkage strain (input as negative) as per fib model code 2010
        epsbb: float
            Fitting parameter of the basic shrinkage time evolution function as per fib model code 2010
        epsda: float
            Product of ultimate drying shrinkage strain and relative humidity function as per fib model code 2010
        epsdb: float
            Fitting parameter of the basic shrinkage time evolution function as per fib model code 2010
        phiba: float
            Parameter for the effect of compressive strength on basic creep as per fib model code 2010
        phibb: float
            Fitting parameter of the basic creep time evolution function as per fib model code 2010
        phida: float
            Product of the effect of compressive strength and relative humidity on drying creep as per fib model code
            2010
        phidb: float
            Fitting parameter of the drying creep time evolution function as per fib model code 2010
        tcast: float
            Analysis time corresponding to concrete casting (in days; minimum value 2.0)
        cem: float
            Coefficient dependent on the type of cement as per fib model code 2010
        """
        self.osi = osi
        self.fc = float(fc)
        self.fct = float(fct)
        self.ec = float(ec)
        self.ecm = float(ecm)
        self.beta = float(beta)
        self.t_d = float(t_d)
        self.epsba = float(epsba)
        self.epsbb = float(epsbb)
        self.epsda = float(epsda)
        self.epsdb = float(epsdb)
        self.phiba = float(phiba)
        self.phibb = float(phibb)
        self.phida = float(phida)
        self.phidb = float(phidb)
        self.tcast = float(tcast)
        self.cem = float(cem)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.fct, self.ec, self.ecm, self.beta, self.t_d, self.epsba, self.epsbb, self.epsda, self.epsdb, self.phiba, self.phibb, self.phida, self.phidb, self.tcast, self.cem]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TDConcreteMC10NL(UniaxialMaterialBase):
    """
    The TDConcreteMC10NL UniaxialMaterial Class
    
    This command is used to construct a uniaxial time-dependent concrete material object with non-linear behavior in
    compression (REF: Concrete02), nonlinear behavior in tension (REF: Tamai et al., 1988) and creep and shrinkage
    according to fib Model Code 2010.
    """
    op_type = 'TDConcreteMC10NL'

    def __init__(self, osi, fc, fcu, epscu, fct, ec, ecm, beta, t_d, epsba, epsbb, epsda, epsdb, phiba, phibb, phida, phidb, tcast, cem):
        """
        Initial method for TDConcreteMC10NL

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        fcu: float
            Concrete crushing strength (compression is negative)
        epscu: float
            Concrete strain at crushing strength (input as negative)
        fct: float
            Concrete tensile strength (tension is positive)
        ec: float
            Concrete modulus of elasticity at loading age
        ecm: float
            Concrete modulus of elasticity at 28 days
        beta: float
            Tension softening parameter (tension softening exponent)
        t_d: float
            Analysis time at initiation of drying (in days)
        epsba: float
            Ultimate basic shrinkage strain (input as negative) as per fib model code 2010
        epsbb: float
            Fitting parameter of the basic shrinkage time evolution function as per fib model code 2010
        epsda: float
            Product of ultimate drying shrinkage strain and relative humidity function as per fib model code 2010
        epsdb: float
            Fitting parameter of the basic shrinkage time evolution function as per fib model code 2010
        phiba: float
            Parameter for the effect of compressive strength on basic creep as per fib model code 2010
        phibb: float
            Fitting parameter of the basic creep time evolution function as per fib model code 2010
        phida: float
            Product of the effect of compressive strength and relative humidity on drying creep as per fib model code
            2010
        phidb: float
            Fitting parameter of the drying creep time evolution function as per fib model code 2010
        tcast: float
            Analysis time corresponding to concrete casting (in days; minimum value 2.0)
        cem: float
            Coefficient dependent on the type of cement as per fib model code 2010
        """
        self.osi = osi
        self.fc = float(fc)
        self.fcu = float(fcu)
        self.epscu = float(epscu)
        self.fct = float(fct)
        self.ec = float(ec)
        self.ecm = float(ecm)
        self.beta = float(beta)
        self.t_d = float(t_d)
        self.epsba = float(epsba)
        self.epsbb = float(epsbb)
        self.epsda = float(epsda)
        self.epsdb = float(epsdb)
        self.phiba = float(phiba)
        self.phibb = float(phibb)
        self.phida = float(phida)
        self.phidb = float(phidb)
        self.tcast = float(tcast)
        self.cem = float(cem)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.fcu, self.epscu, self.fct, self.ec, self.ecm, self.beta, self.t_d, self.epsba, self.epsbb, self.epsda, self.epsdb, self.phiba, self.phibb, self.phida, self.phidb, self.tcast, self.cem]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ASDConcrete1D(UniaxialMaterialBase):
    """
    The ASDConcrete1D UniaxialMaterial Class

    This command is used to construct an ASDConcrete1D material object, a plastic-damage model for concrete and
    masonry like materials. To improve robustness and convergence of the simulation in case of strain-softening, this
    model optionally allows to use the IMPL-EX integration scheme (a mixed IMPLicit EXplicit integration scheme).
    """
    op_type = 'ASDConcrete1D'

    def __init__(self, osi, e, fc: float=None, ft: float=None, te: list=None, ts: list=None, td: list=None, ce: list=None, cs: list=None, cd: list=None, implex=False, implex_control: list=None, implex_alpha: float=None, eta: float=None, tangent=False, auto_regularization: float=None):
        """
        Initial method for ASDConcrete1D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e: float
            Young's modulus (strictly positive)
        fc: float, optional
            The concrete compressive strength (positive). If given, the tension and compression laws are generated
            automatically and override te, ts, td, ce, cs and cd
        ft: float, optional
            The concrete tension (rupture) strength (positive, default is 0.1 * fc when fc is given)
        te: list, optional
            List of total-strain values for the tensile hardening-softening law
        ts: list, optional
            List of stress values for the tensile hardening-softening law
        td: list, optional
            List of damage values for the tensile hardening-softening law (default: no stiffness degradation)
        ce: list, optional
            List of total-strain values for the compressive hardening-softening law
        cs: list, optional
            List of stress values for the compressive hardening-softening law
        cd: list, optional
            List of damage values for the compressive hardening-softening law (default: no stiffness degradation)
        implex: bool, optional
            If True, the IMPL-EX integration is used, otherwise the standard implicit integration is used (default)
        implex_control: list, optional
            [implex_error_tolerance, implex_time_reduction_limit], activates the control of the IMPL-EX error
            (suggested values: [0.05, 0.01])
        implex_alpha: float, optional
            The alpha coefficient (0 to 1) for the explicit extrapolation of the internal variables in the IMPL-EX
            algorithm (default=1)
        eta: float, optional
            The viscosity parameter, if defined the rate-dependent model is used (default is rate-independent)
        tangent: bool, optional
            If True, the tangent constitutive matrix is used instead of the secant stiffness (default)
        auto_regularization: float, optional
            The reference characteristic length lch_ref, activates the automatic regularization of the
            softening branches according to the characteristic length of the finite element

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ASDConcrete1D(osi, e=30000.0, fc=30.0, ft=3.0)
        """
        self.osi = osi
        self.e = float(e)
        if fc is None:
            self.fc = None
        else:
            self.fc = float(fc)
        if ft is None:
            self.ft = None
        else:
            self.ft = float(ft)
        self.te = None if te is None else [float(x) for x in te]
        self.ts = None if ts is None else [float(x) for x in ts]
        self.td = None if td is None else [float(x) for x in td]
        self.ce = None if ce is None else [float(x) for x in ce]
        self.cs = None if cs is None else [float(x) for x in cs]
        self.cd = None if cd is None else [float(x) for x in cd]
        self.implex = implex
        if implex_control is None:
            self.implex_control = None
        else:
            if len(implex_control) != 2:
                raise ValueError('implex_control must contain [implex_error_tolerance, implex_time_reduction_limit]')
            self.implex_control = [float(x) for x in implex_control]
        if implex_alpha is None:
            self.implex_alpha = None
        else:
            self.implex_alpha = float(implex_alpha)
        if eta is None:
            self.eta = None
        else:
            self.eta = float(eta)
        self.tangent = tangent
        if auto_regularization is None:
            self.auto_regularization = None
        else:
            self.auto_regularization = float(auto_regularization)
        if self.fc is None and (self.te is None or self.ts is None or self.ce is None or self.cs is None):
            raise ValueError('Either fc, or all of te, ts, ce and cs must be given')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e]
        if self.fc is not None:
            self._parameters += ['-fc', self.fc]
        if self.ft is not None:
            self._parameters += ['-ft', self.ft]
        if self.te is not None:
            self._parameters += ['-Te', *self.te]
        if self.ts is not None:
            self._parameters += ['-Ts', *self.ts]
        if self.td is not None:
            self._parameters += ['-Td', *self.td]
        if self.ce is not None:
            self._parameters += ['-Ce', *self.ce]
        if self.cs is not None:
            self._parameters += ['-Cs', *self.cs]
        if self.cd is not None:
            self._parameters += ['-Cd', *self.cd]
        if self.implex:
            self._parameters += ['-implex']
        if self.implex_control is not None:
            self._parameters += ['-implexControl', *self.implex_control]
        if self.implex_alpha is not None:
            self._parameters += ['-implexAlpha', self.implex_alpha]
        if self.eta is not None:
            self._parameters += ['-eta', self.eta]
        if self.tangent:
            self._parameters += ['-tangent']
        if self.auto_regularization is not None:
            self._parameters += ['-autoRegularization', self.auto_regularization]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcretewBeta(UniaxialMaterialBase):
    """
    The ConcretewBeta UniaxialMaterial Class

    This command is used to construct a uniaxial concrete material with a multi-linear compressive envelope and a
    multi-linear tensile envelope, with an optional beta (compression softening) modifier and optional confinement.
    """
    op_type = 'ConcretewBeta'

    def __init__(self, osi, fpc, ec0, fcint, ecint, fcres, ecres, ft, ftint, etint, ftres, etres, lamb: float=None, alpha: float=None, beta: list=None, m: float=None, e: float=None, conf: list=None):
        """
        Initial method for ConcretewBeta

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc: float
            Concrete compressive strength (compression is negative)
        ec0: float
            Concrete strain at maximum strength (negative)
        fcint: float
            Compressive stress at the intermediate point of the softening branch (negative)
        ecint: float
            Compressive strain at the intermediate point of the softening branch (negative)
        fcres: float
            Residual compressive stress (negative)
        ecres: float
            Strain at the start of the residual compressive stress (negative)
        ft: float
            Tensile strength (positive)
        ftint: float
            Tensile stress at the intermediate point of the tension softening branch (positive)
        etint: float
            Tensile strain at the intermediate point of the tension softening branch (positive)
        ftres: float
            Residual tensile stress (positive)
        etres: float
            Tensile strain at the start of the residual tensile stress (positive)
        lamb: float, optional
            Unloading stiffness parameter, 0 to 1 (OpenSees default=0.5)
        alpha: float, optional
            Compression-softening (beta) exponent (OpenSees default=1.0)
        beta: list, optional
            [bint, ebint, bres, ebres], the beta values and the corresponding strains at the intermediate and
            residual points (OpenSees default=[1, 0, 1, 0])
        m: float, optional
            Optional parameter M (OpenSees default=0, must not be negative)
        e: float, optional
            Initial modulus of elasticity (OpenSees default=0, which means it is computed from the envelope)
        conf: list, optional
            [fcc, ecc], the confined compressive strength and the corresponding strain (both negative, fcc must be
            more negative than fpc, ecc more negative than ec0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcretewBeta(osi, fpc=-30.0, ec0=-0.002, fcint=-20.0, ecint=-0.004, fcres=-6.0, ecres=-0.01, ft=3.0, ftint=1.5, etint=0.0003, ftres=0.3, etres=0.001)
        """
        self.osi = osi
        self.fpc = float(fpc)
        self.ec0 = float(ec0)
        self.fcint = float(fcint)
        self.ecint = float(ecint)
        self.fcres = float(fcres)
        self.ecres = float(ecres)
        self.ft = float(ft)
        self.ftint = float(ftint)
        self.etint = float(etint)
        self.ftres = float(ftres)
        self.etres = float(etres)
        if lamb is None:
            self.lamb = None
        else:
            self.lamb = float(lamb)
        if alpha is None:
            self.alpha = None
        else:
            self.alpha = float(alpha)
        if beta is None:
            self.beta = None
        else:
            if len(beta) != 4:
                raise ValueError('beta must contain [bint, ebint, bres, ebres]')
            self.beta = [float(x) for x in beta]
        if m is None:
            self.m = None
        else:
            self.m = float(m)
        if e is None:
            self.e = None
        else:
            self.e = float(e)
        if conf is None:
            self.conf = None
        else:
            if len(conf) != 2:
                raise ValueError('conf must contain [fcc, ecc]')
            self.conf = [float(x) for x in conf]
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc, self.ec0, self.fcint, self.ecint, self.fcres, self.ecres, self.ft, self.ftint, self.etint, self.ftres, self.etres]
        if self.lamb is not None:
            self._parameters += ['-lambda', self.lamb]
        if self.alpha is not None:
            self._parameters += ['-alpha', self.alpha]
        if self.beta is not None:
            self._parameters += ['-beta', *self.beta]
        if self.m is not None:
            self._parameters += ['-M', self.m]
        if self.e is not None:
            self._parameters += ['-E', self.e]
        if self.conf is not None:
            self._parameters += ['-conf', *self.conf]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConfinedConcrete(UniaxialMaterialBase):
    """
    The ConfinedConcrete UniaxialMaterial Class

    This command is used to construct a confined concrete material (Braga, Gigliotti and Laterza; implemented by
    D'Amato). It is the alias 'ConfinedConcrete' of ConfinedConcrete01 and uses the same parser, but this class has
    arguments that follow the parser: the ultimate-strain and Poisson-ratio options are selected with keyword arguments.
    The model has no tensile strength, and degraded linear unloading and reloading, according to Karsan and Jirsa.
    """
    op_type = 'ConfinedConcrete'

    def __init__(self, osi, sec_type, fpc, ec, l1, phis, big_s, fyh, es0, ha_ratio, mu, phi_lon, epscu: float=None, scott=False, gamma: float=None, nu: float=None, var_ub=False, var_no_ub=False, l2: float=None, l3: float=None, internal_args: list=None, wrap_args: list=None, gravel=False, silica=False, tol: float=None, max_num_iter: int=None, epscu_limit: float=None, st_ratio: float=None):
        """
        Initial method for ConfinedConcrete

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        sec_type: str
            Transverse reinforcement configuration: 'S1', 'S2', 'S3', 'S4a', 'S4b', 'S5' (square), 'C' (circular) or
            'R' (rectangular)
        fpc: float
            Unconfined cylinder strength of the concrete
        ec: float
            Initial elastic modulus of the unconfined concrete
        l1: float
            Dimension of the core, to the centerline of the hoops (diameter for 'C')
        phis: float
            Diameter of the (external) hoops
        big_s: float
            Spacing of the hoops
        fyh: float
            Yield strength of the hoop steel
        es0: float
            Elastic modulus of the hoop steel
        ha_ratio: float
            Hardening ratio of the hoop steel
        mu: float
            Ductility factor of the hoop steel
        phi_lon: float
            Diameter of the longitudinal bars
        epscu: float, optional
            Ultimate strain of the confined concrete (exactly one of epscu, scott and gamma is required)
        scott: bool, optional
            If True, the ultimate strain is computed from Scott et al. (1982)
        gamma: float, optional
            Ultimate strain at which the stress is gamma times the peak confined strength
        nu: float, optional
            Constant Poisson ratio (exactly one of nu, var_ub and var_no_ub is required)
        var_ub: bool, optional
            If True, the Poisson ratio varies with the axial strain with an upper bound of 0.5
        var_no_ub: bool, optional
            If True, the Poisson ratio varies with the axial strain with no upper bound
        l2: float, optional
            Second core dimension (required for sec_type 'S4a', 'S4b' and 'R')
        l3: float, optional
            Third core dimension (required for sec_type 'S4a')
        internal_args: list, optional
            [phisi, si, fyhi, es0i, ha_ratioi, mui] of the internal transverse reinforcement
        wrap_args: list, optional
            [cover, am, sw, ful, es0w] of the FRP wrap
        gravel: bool, optional
            If True, the aggregate is gravel (default is crushed aggregate)
        silica: bool, optional
            If True, the concrete contains silica fume
        tol: float, optional
            Tolerance of the iterations (OpenSees default=1.0e-6)
        max_num_iter: int, optional
            Maximum number of iterations (OpenSees default=500)
        epscu_limit: float, optional
            Limit of the ultimate strain, used with gamma (OpenSees default=0.05)
        st_ratio: float, optional
            Ratio of the in-situ to the cylinder strength of the unconfined concrete, 0 to 1 (OpenSees default=1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConfinedConcrete(osi, sec_type='C', fpc=-30.0, ec=25000.0, l1=400.0, phis=10.0, big_s=100.0, fyh=400.0, es0=200000.0, ha_ratio=0.01, mu=10.0, phi_lon=20.0, epscu=0.01, nu=0.2)
        """
        self.osi = osi
        self.sec_type = str(sec_type)
        self.fpc = float(fpc)
        self.ec = float(ec)
        self.l1 = float(l1)
        self.phis = float(phis)
        self.big_s = float(big_s)
        self.fyh = float(fyh)
        self.es0 = float(es0)
        self.ha_ratio = float(ha_ratio)
        self.mu = float(mu)
        self.phi_lon = float(phi_lon)
        if len([x for x in (epscu, gamma) if x is not None]) + int(bool(scott)) != 1:
            raise ValueError('Exactly one of epscu, scott and gamma must be given')
        if len([x for x in (nu,) if x is not None]) + int(bool(var_ub)) + int(bool(var_no_ub)) != 1:
            raise ValueError('Exactly one of nu, var_ub and var_no_ub must be given')
        sec_lower = self.sec_type.lower()
        if sec_lower in ('s4a', 's4b', 'r') and l2 is None:
            raise ValueError(f'l2 is required for sec_type {self.sec_type}')
        if sec_lower == 's4a' and l3 is None:
            raise ValueError(f'l3 is required for sec_type {self.sec_type}')
        self.epscu = None if epscu is None else float(epscu)
        self.scott = scott
        self.gamma = None if gamma is None else float(gamma)
        self.nu = None if nu is None else float(nu)
        self.var_ub = var_ub
        self.var_no_ub = var_no_ub
        self.l2 = None if l2 is None else float(l2)
        self.l3 = None if l3 is None else float(l3)
        self.internal_args = internal_args
        self.wrap_args = wrap_args
        self.gravel = gravel
        self.silica = silica
        self.tol = None if tol is None else float(tol)
        self.max_num_iter = None if max_num_iter is None else int(max_num_iter)
        self.epscu_limit = None if epscu_limit is None else float(epscu_limit)
        self.st_ratio = None if st_ratio is None else float(st_ratio)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.sec_type, self.fpc, self.ec]
        if self.epscu is not None:
            self._parameters += ['-epscu', self.epscu]
        elif self.scott:
            self._parameters += ['-scott']
        else:
            self._parameters += ['-gamma', self.gamma]
        if self.nu is not None:
            self._parameters += ['-nu', self.nu]
        elif self.var_ub:
            self._parameters += ['-varUB']
        else:
            self._parameters += ['-varNoUB']
        self._parameters += [self.l1]
        if self.l2 is not None and sec_lower in ('s4a', 's4b', 'r'):
            self._parameters += [self.l2]
        if self.l3 is not None and sec_lower == 's4a':
            self._parameters += [self.l3]
        self._parameters += [self.phis, self.big_s, self.fyh, self.es0, self.ha_ratio, self.mu, self.phi_lon]
        if self.internal_args is not None:
            self._parameters += ['-internal', *self.internal_args]
        if self.wrap_args is not None:
            self._parameters += ['-wrap', *self.wrap_args]
        if self.gravel:
            self._parameters += ['-gravel']
        if self.silica:
            self._parameters += ['-silica']
        if self.tol is not None:
            self._parameters += ['-tol', self.tol]
        if self.max_num_iter is not None:
            self._parameters += ['-maxNumIter', self.max_num_iter]
        if self.epscu_limit is not None:
            self._parameters += ['-epscuLimit', self.epscu_limit]
        if self.st_ratio is not None:
            self._parameters += ['-stRatio', self.st_ratio]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class CreepShrinkageACI209(UniaxialMaterialBase):
    """
    The CreepShrinkageACI209 UniaxialMaterial Class

    This command is used to construct a uniaxial time-dependent material object that wraps around an existing base
    material to simulate creep and shrinkage under sustained loads. The creep and shrinkage evolution equations follow
    ACI 209R-92. The wrapper subtracts the computed creep and shrinkage strains from the total applied strain before
    passing the resulting mechanical strain to the base material.
    """
    op_type = 'CreepShrinkageACI209'

    def __init__(self, osi, other, t_d, epsshu, psish, tcr, phiu, psicr1, psicr2, tcast):
        """
        Initial method for CreepShrinkageACI209

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the base material to wrap
        t_d: float
            Analysis time at initiation of drying (in days)
        epsshu: float
            Ultimate shrinkage strain as per ACI 209R-92 (shrinkage is negative)
        psish: float
            Shrinkage time-evolution parameter f as per ACI 209R-92 (e.g. 35 for moist-cured 7 days, 55 for
            steam-cured)
        tcr: float
            Reference concrete age at loading (in days) for which phiu is defined
        phiu: float
            Ultimate creep coefficient as per ACI 209R-92 (standard value is 2.35)
        psicr1: float
            Creep time-evolution parameter (psi) as per ACI 209R-92
        psicr2: float
            Creep time-evolution parameter (d) as per ACI 209R-92
        tcast: float
            Analysis time corresponding to concrete casting (in days)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Elastic(osi, e_mod=30000.0)
        >>> o3.uniaxial_material.CreepShrinkageACI209(osi, other=other, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, phiu=2.35, psicr1=0.6, psicr2=10.0, tcast=2.0)
        """
        self.osi = osi
        self.other = other
        self.t_d = float(t_d)
        self.epsshu = float(epsshu)
        self.psish = float(psish)
        self.tcr = float(tcr)
        self.phiu = float(phiu)
        self.psicr1 = float(psicr1)
        self.psicr2 = float(psicr2)
        self.tcast = float(tcast)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.t_d, self.epsshu, self.psish, self.tcr, self.phiu, self.psicr1, self.psicr2, self.tcast]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Creep(UniaxialMaterialBase):
    """
    The Creep UniaxialMaterial Class

    This command is used to construct a uniaxial time-dependent material object that wraps around an existing base
    material to simulate creep and shrinkage under sustained loads (ACI 209R-92). It is the earlier name of
    CreepShrinkageACI209 and takes the same wrapped-material arguments.
    """
    op_type = 'Creep'

    def __init__(self, osi, other, t_d, epsshu, psish, tcr, phiu, psicr1, psicr2, tcast):
        """
        Initial method for Creep

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the base material to wrap
        t_d: float
            Analysis time at initiation of drying (in days)
        epsshu: float
            Ultimate shrinkage strain as per ACI 209R-92 (shrinkage is negative)
        psish: float
            Shrinkage time-evolution parameter as per ACI 209R-92
        tcr: float
            Reference concrete age at loading (in days)
        phiu: float
            Ultimate creep coefficient as per ACI 209R-92
        psicr1: float
            Creep time-evolution parameter (psi) as per ACI 209R-92
        psicr2: float
            Creep time-evolution parameter (d) as per ACI 209R-92
        tcast: float
            Analysis time corresponding to concrete casting (in days)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Elastic(osi, e_mod=30000.0)
        >>> o3.uniaxial_material.Creep(osi, other=other, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, phiu=2.35, psicr1=0.6, psicr2=10.0, tcast=2.0)
        """
        self.osi = osi
        self.other = other
        self.t_d = float(t_d)
        self.epsshu = float(epsshu)
        self.psish = float(psish)
        self.tcr = float(tcr)
        self.phiu = float(phiu)
        self.psicr1 = float(psicr1)
        self.psicr2 = float(psicr2)
        self.tcast = float(tcast)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.t_d, self.epsshu, self.psish, self.tcr, self.phiu, self.psicr1, self.psicr2, self.tcast]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Concrete02IS(UniaxialMaterialBase):
    """
    The Concrete02IS UniaxialMaterial Class

    This command is used to construct a uniaxial concrete material with the same compressive envelope and
    tension/cyclic behaviour as Concrete02, but with a user-defined initial stiffness e0.
    """
    op_type = 'Concrete02IS'

    def __init__(self, osi, e0, fpc, epsc0, fpcu, eps_u, lamb: float=None, ft: float=None, ets: float=None):
        """
        Initial method for Concrete02IS

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e0: float
            Initial (elastic) stiffness
        fpc: float
            Concrete compressive strength at 28 days (compression is negative)
        epsc0: float
            Concrete strain at maximum strength (negative)
        fpcu: float
            Concrete crushing strength (negative)
        eps_u: float
            Concrete strain at crushing strength (negative)
        lamb: float, optional
            Ratio between unloading slope at eps_u and initial slope
        ft: float, optional
            Tensile strength
        ets: float, optional
            Tension softening stiffness (absolute value)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete02IS(osi, e0=30000.0, fpc=-30.0, epsc0=-0.002, fpcu=-6.0, eps_u=-0.0035)
        """
        self.osi = osi
        self.e0 = float(e0)
        self.fpc = float(fpc)
        self.epsc0 = float(epsc0)
        self.fpcu = float(fpcu)
        self.eps_u = float(eps_u)
        if lamb is None:
            self.lamb = None
        else:
            self.lamb = float(lamb)
        if ft is None:
            self.ft = None
        else:
            self.ft = float(ft)
        if ets is None:
            self.ets = None
        else:
            self.ets = float(ets)
        if len([x for x in (self.lamb, self.ft, self.ets) if x is not None]) not in (0, 3):
            raise ValueError('lamb, ft, ets must either all be given or all be omitted')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e0, self.fpc, self.epsc0, self.fpcu, self.eps_u]
        if self.lamb is not None:
            self._parameters += [self.lamb]
        if self.ft is not None:
            self._parameters += [self.ft]
        if self.ets is not None:
            self._parameters += [self.ets]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Concrete02Thermal(UniaxialMaterialBase):
    """
    The Concrete02Thermal UniaxialMaterial Class

    This command is used to construct a uniaxial concrete material with linear tension softening for use in thermal
    (fire) analyses. It has the same input as Concrete02, with the thermal behaviour driven by the element temperature.
    """
    op_type = 'Concrete02Thermal'

    def __init__(self, osi, fpc, epsc0, fpcu, eps_u, lamb: float=None, ft: float=None, ets: float=None):
        """
        Initial method for Concrete02Thermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc: float
            Concrete compressive strength at 28 days (compression is negative)
        epsc0: float
            Concrete strain at maximum strength (negative)
        fpcu: float
            Concrete crushing strength (negative)
        eps_u: float
            Concrete strain at crushing strength (negative)
        lamb: float, optional
            Ratio between unloading slope at eps_u and initial slope
        ft: float, optional
            Tensile strength
        ets: float, optional
            Tension softening stiffness (absolute value)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Concrete02Thermal(osi, fpc=-30.0, epsc0=-0.002, fpcu=-6.0, eps_u=-0.0035)
        """
        self.osi = osi
        self.fpc = float(fpc)
        self.epsc0 = float(epsc0)
        self.fpcu = float(fpcu)
        self.eps_u = float(eps_u)
        if lamb is None:
            self.lamb = None
        else:
            self.lamb = float(lamb)
        if ft is None:
            self.ft = None
        else:
            self.ft = float(ft)
        if ets is None:
            self.ets = None
        else:
            self.ets = float(ets)
        if len([x for x in (self.lamb, self.ft, self.ets) if x is not None]) not in (0, 3):
            raise ValueError('lamb, ft, ets must either all be given or all be omitted')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc, self.epsc0, self.fpcu, self.eps_u]
        if self.lamb is not None:
            self._parameters += [self.lamb]
        if self.ft is not None:
            self._parameters += [self.ft]
        if self.ets is not None:
            self._parameters += [self.ets]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteSakaiKawashima(UniaxialMaterialBase):
    """
    The ConcreteSakaiKawashima UniaxialMaterial Class

    This command is used to construct a uniaxial concrete material with the compressive envelope and cyclic
    unloading/reloading rules of Sakai and Kawashima (2006).
    """
    op_type = 'ConcreteSakaiKawashima'

    def __init__(self, osi, e0, sig_cc, eps_cc):
        """
        Initial method for ConcreteSakaiKawashima

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e0: float
            Initial modulus of elasticity
        sig_cc: float
            Peak stress (compression is negative)
        eps_cc: float
            Strain at peak stress (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteSakaiKawashima(osi, e0=30000.0, sig_cc=-30.0, eps_cc=-0.002)
        """
        self.osi = osi
        self.e0 = float(e0)
        self.sig_cc = float(sig_cc)
        self.eps_cc = float(eps_cc)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e0, self.sig_cc, self.eps_cc]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteL01(UniaxialMaterialBase):
    """
    The ConcreteL01 UniaxialMaterial Class

    This command is used to construct a uniaxial concrete material (Lu) intended for use in reinforced concrete
    plane-stress (membrane) materials. Compression parameters are converted to negative internally.
    """
    op_type = 'ConcreteL01'

    def __init__(self, osi, fpc, epsc0):
        """
        Initial method for ConcreteL01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc: float
            Concrete compressive strength (compression is negative)
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        """
        self.osi = osi
        self.fpc = float(fpc)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteZ01(UniaxialMaterialBase):
    """
    The ConcreteZ01 UniaxialMaterial Class

    This command is used to construct a uniaxial concrete material (Zhong) intended for use in reinforced concrete
    plane-stress (membrane) materials. Compression parameters are converted to negative internally.
    """
    op_type = 'ConcreteZ01'

    def __init__(self, osi, fpc, epsc0):
        """
        Initial method for ConcreteZ01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpc: float
            Concrete compressive strength (compression is negative)
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteZ01(osi, fpc=-30.0, epsc0=-0.002)
        """
        self.osi = osi
        self.fpc = float(fpc)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpc, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SmoothPSConcrete(UniaxialMaterialBase):
    """
    The SmoothPSConcrete UniaxialMaterial Class

    This command is used to construct a uniaxial concrete material with a Popovics-Saenz compressive envelope,
    no tension and smooth (transition curve) unloading/reloading (Quan Gu and Michele Barbato).
    """
    op_type = 'SmoothPSConcrete'

    def __init__(self, osi, fc, fu, ec, eps0: float=None, epsu: float=None, eta: float=None):
        """
        Initial method for SmoothPSConcrete

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        fu: float
            Concrete crushing strength (negative)
        ec: float
            Initial modulus of elasticity
        eps0: float, optional
            Strain at maximum strength (OpenSees default 0.002)
        epsu: float, optional
            Strain at crushing strength (OpenSees default 0.005)
        eta: float, optional
            Ratio controlling the size of the unloading/reloading transition zone (OpenSees default 0.2)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SmoothPSConcrete(osi, fc=-30.0, fu=-6.0, ec=30000.0)
        """
        self.osi = osi
        self.fc = float(fc)
        self.fu = float(fu)
        self.ec = float(ec)
        if eps0 is None:
            self.eps0 = None
        else:
            self.eps0 = float(eps0)
        if epsu is None:
            self.epsu = None
        else:
            self.epsu = float(epsu)
        if eta is None:
            self.eta = None
        else:
            self.eta = float(eta)
        given = [x is not None for x in (self.eps0, self.epsu, self.eta,)]
        if given != sorted(given, reverse=True):
            raise ValueError('optional arguments (eps0, epsu, eta) must be given in order, without gaps')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.fu, self.ec]
        if self.eps0 is not None:
            self._parameters += [self.eps0]
        if self.epsu is not None:
            self._parameters += [self.epsu]
        if self.eta is not None:
            self._parameters += [self.eta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteZBH_fitted(UniaxialMaterialBase):
    """
    The ConcreteZBH_fitted UniaxialMaterial Class

    This command is used to construct a uniaxial constitutive model for concrete simultaneously confined by FRP and
    steel (Zignago, Barbato and Hu, 2018), using fitted (rational polynomial) envelope curves.
    """
    op_type = 'ConcreteZBH_fitted'

    def __init__(self, osi, fc0, ec0, ec, fccs, eccs, rs, e1, e2, e3, e4, e5, e6, e7, e8, e9, eps_cy, eps_ccuf, sig_ccuf, eps_ccus, sig_ccus, beta: float=None):
        """
        Initial method for ConcreteZBH_fitted

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc0: float
            Unconfined concrete compressive strength (compression is negative)
        ec0: float
            Strain at unconfined compressive strength (negative)
        ec: float
            Initial modulus of elasticity of the concrete
        fccs: float
            Peak strength of the steel-confined concrete (negative)
        eccs: float
            Strain at the peak strength of the steel-confined concrete (negative)
        rs: float
            Shape parameter of the steel-confined stress-strain curve
        e1: float
            Fitting coefficient 1 of the first branch (numerator, cubic term)
        e2: float
            Fitting coefficient 2 of the first branch (numerator, quadratic term)
        e3: float
            Fitting coefficient 3 of the first branch (denominator, quadratic term)
        e4: float
            Fitting coefficient 4 of the first branch (denominator, linear term)
        e5: float
            Fitting coefficient 5 of the second branch (numerator, cubic term)
        e6: float
            Fitting coefficient 6 of the second branch (numerator, quadratic term)
        e7: float
            Fitting coefficient 7 of the second branch (numerator, linear term)
        e8: float
            Fitting coefficient 8 of the second branch (denominator, quadratic term)
        e9: float
            Fitting coefficient 9 of the second branch (denominator, linear term)
        eps_cy: float
            Normalised strain (strain / ec0) at the transition between the first and second branch
        eps_ccuf: float
            Normalised strain (strain / ec0) at the end of the FRP-and-steel confined curve
        sig_ccuf: float
            Normalised stress (stress / fc0) at eps_ccuf
        eps_ccus: float
            Normalised strain (strain / ec0) at the end of the steel-confined curve
        sig_ccus: float
            Normalised stress (stress / fc0) at eps_ccus
        beta: float, optional
            Optional dilation (lateral strain) parameter; if not given, it is computed internally

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteZBH_fitted(osi, fc0=-30.0, ec0=-0.002, ec=25000.0, fccs=-45.0, eccs=-0.005, rs=1.5625, e1=-0.5, e2=0.5, e3=0.5, e4=0.1, e5=0.1, e6=-0.2, e7=0.3, e8=0.2, e9=0.1, eps_cy=1.0, eps_ccuf=3.0, sig_ccuf=1.2, eps_ccus=6.0, sig_ccus=1.5)
        """
        self.osi = osi
        self.fc0 = float(fc0)
        self.ec0 = float(ec0)
        self.ec = float(ec)
        self.fccs = float(fccs)
        self.eccs = float(eccs)
        self.rs = float(rs)
        self.e1 = float(e1)
        self.e2 = float(e2)
        self.e3 = float(e3)
        self.e4 = float(e4)
        self.e5 = float(e5)
        self.e6 = float(e6)
        self.e7 = float(e7)
        self.e8 = float(e8)
        self.e9 = float(e9)
        self.eps_cy = float(eps_cy)
        self.eps_ccuf = float(eps_ccuf)
        self.sig_ccuf = float(sig_ccuf)
        self.eps_ccus = float(eps_ccus)
        self.sig_ccus = float(sig_ccus)
        if beta is None:
            self.beta = None
        else:
            self.beta = float(beta)
        given = [x is not None for x in (self.beta,)]
        if given != sorted(given, reverse=True):
            raise ValueError('optional arguments (beta) must be given in order, without gaps')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc0, self.ec0, self.ec, self.fccs, self.eccs, self.rs, self.e1, self.e2, self.e3, self.e4, self.e5, self.e6, self.e7, self.e8, self.e9, self.eps_cy, self.eps_ccuf, self.sig_ccuf, self.eps_ccus, self.sig_ccus]
        if self.beta is not None:
            self._parameters += [self.beta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteZBH_original(UniaxialMaterialBase):
    """
    The ConcreteZBH_original UniaxialMaterial Class

    This command is used to construct a uniaxial constitutive model for concrete simultaneously confined by FRP and
    steel (Zignago, Barbato and Hu, 2018), using the original (Spoelstra-Monti based) envelope.
    """
    op_type = 'ConcreteZBH_original'

    def __init__(self, osi, fc0, ec0, ec, es, fy, eults, s, as_t, ef, eultf, tf, big_d, big_ds, as_l, kg_f, ks_s, ks_f, type_reinf, beta: float=None):
        """
        Initial method for ConcreteZBH_original

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc0: float
            Unconfined concrete compressive strength (compression is negative)
        ec0: float
            Strain at unconfined compressive strength (negative)
        ec: float
            Initial modulus of elasticity of the concrete
        es: float
            Elastic modulus of the transverse steel
        fy: float
            Yield strength of the transverse steel
        eults: float
            Ultimate strain of the transverse steel
        s: float
            Spacing of the transverse steel
        as_t: float
            Cross-sectional area of the transverse steel bar
        ef: float
            Elastic modulus of the FRP jacket
        eultf: float
            Ultimate (rupture) strain of the FRP jacket
        tf: float
            Thickness of the FRP jacket
        big_d: float
            Diameter of the FRP-confined section
        big_ds: float
            Diameter of the steel-confined core
        as_l: float
            Total cross-sectional area of the longitudinal steel
        kg_f: float
            Geometric effectiveness coefficient of the FRP confinement
        ks_s: float
            Shape effectiveness coefficient of the steel confinement
        ks_f: float
            Shape effectiveness coefficient of the FRP confinement
        type_reinf: float
            Exponent of the arching-action effectiveness of the transverse steel (e.g. 2.0 for circular hoops)
        beta: float, optional
            Optional dilation (lateral strain) parameter; if not given, it is computed internally (Spoelstra-Monti)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteZBH_original(osi, fc0=-30.0, ec0=-0.002, ec=25000.0, es=200000.0, fy=400.0, eults=0.1, s=100.0, as_t=78.5, ef=80000.0, eultf=0.015, tf=1.0, big_d=300.0, big_ds=270.0, as_l=1257.0, kg_f=1.0, ks_s=1.0, ks_f=1.0, type_reinf=2.0)
        """
        self.osi = osi
        self.fc0 = float(fc0)
        self.ec0 = float(ec0)
        self.ec = float(ec)
        self.es = float(es)
        self.fy = float(fy)
        self.eults = float(eults)
        self.s = float(s)
        self.as_t = float(as_t)
        self.ef = float(ef)
        self.eultf = float(eultf)
        self.tf = float(tf)
        self.big_d = float(big_d)
        self.big_ds = float(big_ds)
        self.as_l = float(as_l)
        self.kg_f = float(kg_f)
        self.ks_s = float(ks_s)
        self.ks_f = float(ks_f)
        self.type_reinf = float(type_reinf)
        if beta is None:
            self.beta = None
        else:
            self.beta = float(beta)
        given = [x is not None for x in (self.beta,)]
        if given != sorted(given, reverse=True):
            raise ValueError('optional arguments (beta) must be given in order, without gaps')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc0, self.ec0, self.ec, self.es, self.fy, self.eults, self.s, self.as_t, self.ef, self.eultf, self.tf, self.big_d, self.big_ds, self.as_l, self.kg_f, self.ks_s, self.ks_f, self.type_reinf]
        if self.beta is not None:
            self._parameters += [self.beta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteZBH_smoothed(UniaxialMaterialBase):
    """
    The ConcreteZBH_smoothed UniaxialMaterial Class

    This command is used to construct a uniaxial constitutive model for concrete simultaneously confined by FRP and
    steel (Zignago, Barbato and Hu, 2018), using a smoothed envelope.
    """
    op_type = 'ConcreteZBH_smoothed'

    def __init__(self, osi, fc0, ec0, ec, es, fy, eults, s, as_t, ef, eultf, tf, big_d, big_ds, as_l, kg_f, ks_s, ks_f, type_reinf, beta: float=None):
        """
        Initial method for ConcreteZBH_smoothed

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc0: float
            Unconfined concrete compressive strength (compression is negative)
        ec0: float
            Strain at unconfined compressive strength (negative)
        ec: float
            Initial modulus of elasticity of the concrete
        es: float
            Elastic modulus of the transverse steel
        fy: float
            Yield strength of the transverse steel
        eults: float
            Ultimate strain of the transverse steel
        s: float
            Spacing of the transverse steel
        as_t: float
            Cross-sectional area of the transverse steel bar
        ef: float
            Elastic modulus of the FRP jacket
        eultf: float
            Ultimate (rupture) strain of the FRP jacket
        tf: float
            Thickness of the FRP jacket
        big_d: float
            Diameter of the FRP-confined section
        big_ds: float
            Diameter of the steel-confined core
        as_l: float
            Total cross-sectional area of the longitudinal steel
        kg_f: float
            Geometric effectiveness coefficient of the FRP confinement
        ks_s: float
            Shape effectiveness coefficient of the steel confinement
        ks_f: float
            Shape effectiveness coefficient of the FRP confinement
        type_reinf: float
            Exponent of the arching-action effectiveness of the transverse steel (e.g. 2.0 for circular hoops)
        beta: float, optional
            Optional dilation (lateral strain) parameter; if not given, it is computed internally (Spoelstra-Monti)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ConcreteZBH_smoothed(osi, fc0=-30.0, ec0=-0.002, ec=25000.0, es=200000.0, fy=400.0, eults=0.1, s=100.0, as_t=78.5, ef=80000.0, eultf=0.015, tf=1.0, big_d=300.0, big_ds=270.0, as_l=1257.0, kg_f=1.0, ks_s=1.0, ks_f=1.0, type_reinf=2.0)
        """
        self.osi = osi
        self.fc0 = float(fc0)
        self.ec0 = float(ec0)
        self.ec = float(ec)
        self.es = float(es)
        self.fy = float(fy)
        self.eults = float(eults)
        self.s = float(s)
        self.as_t = float(as_t)
        self.ef = float(ef)
        self.eultf = float(eultf)
        self.tf = float(tf)
        self.big_d = float(big_d)
        self.big_ds = float(big_ds)
        self.as_l = float(as_l)
        self.kg_f = float(kg_f)
        self.ks_s = float(ks_s)
        self.ks_f = float(ks_f)
        self.type_reinf = float(type_reinf)
        if beta is None:
            self.beta = None
        else:
            self.beta = float(beta)
        given = [x is not None for x in (self.beta,)]
        if given != sorted(given, reverse=True):
            raise ValueError('optional arguments (beta) must be given in order, without gaps')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc0, self.ec0, self.ec, self.es, self.fy, self.eults, self.s, self.as_t, self.ef, self.eultf, self.tf, self.big_d, self.big_ds, self.as_l, self.kg_f, self.ks_s, self.ks_f, self.type_reinf]
        if self.beta is not None:
            self._parameters += [self.beta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TDConcreteNL(UniaxialMaterialBase):
    """
    The TDConcreteNL UniaxialMaterial Class

    This command is used to construct a uniaxial time-dependent concrete material object with nonlinear behavior in
    compression and tension and creep and shrinkage according to ACI 209R-92 (Knaack and Kurama, University of Notre Dame).
    """
    op_type = 'TDConcreteNL'

    def __init__(self, osi, fc, fcu, epscu, ft, ec, beta, t_d, epsshu, psish, tcr, epscru, psicr1, psicr2, tcast):
        """
        Initial method for TDConcreteNL

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Concrete compressive strength (compression is negative)
        fcu: float
            Concrete crushing strength (negative)
        epscu: float
            Concrete strain at crushing strength (negative)
        ft: float
            Concrete tensile strength (tension is positive)
        ec: float
            Concrete modulus of elasticity
        beta: float
            Tension softening parameter
        t_d: float
            Analysis time at initiation of drying (in days)
        epsshu: float
            Ultimate shrinkage strain as per ACI 209R-92 (shrinkage is negative)
        psish: float
            Fitting parameter of the shrinkage time evolution function as per ACI 209R-92
        tcr: float
            Creep model age (in days)
        epscru: float
            Ultimate creep strain
        psicr1: float
            Fitting parameter of the creep time evolution function as per ACI 209R-92
        psicr2: float
            Fitting parameter of the creep time evolution function as per ACI 209R-92
        tcast: float
            Analysis time corresponding to concrete casting (in days; minimum value 2.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.TDConcreteNL(osi, fc=-30.0, fcu=-6.0, epscu=-0.008, ft=3.0, ec=30000.0, beta=0.4, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, epscru=0.0008, psicr1=0.6, psicr2=10.0, tcast=2.0)
        """
        self.osi = osi
        self.fc = float(fc)
        self.fcu = float(fcu)
        self.epscu = float(epscu)
        self.ft = float(ft)
        self.ec = float(ec)
        self.beta = float(beta)
        self.t_d = float(t_d)
        self.epsshu = float(epsshu)
        self.psish = float(psish)
        self.tcr = float(tcr)
        self.epscru = float(epscru)
        self.psicr1 = float(psicr1)
        self.psicr2 = float(psicr2)
        self.tcast = float(tcast)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.fcu, self.epscu, self.ft, self.ec, self.beta, self.t_d, self.epsshu, self.psish, self.tcr, self.epscru, self.psicr1, self.psicr2, self.tcast]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class FRCC(UniaxialMaterialBase):
    """
    The FRCC UniaxialMaterial Class

    This command is used to construct a uniaxial fibre-reinforced cementitious composite (FRCC) material with
    strain-hardening in tension and a regularised cyclic response (Khlef).
    """
    op_type = 'FRCC'

    def __init__(self, osi, ec, et1, ft1, et2, ft2, etu, ftu, stu, para_t1, para_t2, para_t3, para_t4, para_t5, para_t6, ecp, fcp, ecu, para_c1, para_c2, para_c3, para_c4, para_c5, para_c6, rc):
        """
        Initial method for FRCC

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ec: float
            Initial modulus of elasticity
        et1: float
            Tensile strain at first cracking
        ft1: float
            Tensile stress at first cracking
        et2: float
            Tensile strain at the end of the strain-hardening branch
        ft2: float
            Tensile stress at the end of the strain-hardening branch
        etu: float
            Tensile strain at the start of the crack-opening (softening) branch
        ftu: float
            Tensile stress at the start of the crack-opening (softening) branch
        stu: float
            Slope magnitude of the tail of the tensile softening branch
        para_t1: float
            Tension cyclic parameter 1
        para_t2: float
            Tension cyclic parameter 2
        para_t3: float
            Tension cyclic parameter 3
        para_t4: float
            Tension cyclic parameter 4
        para_t5: float
            Tension cyclic parameter 5
        para_t6: float
            Tension cyclic parameter 6
        ecp: float
            Compressive strain at peak stress (negative)
        fcp: float
            Compressive peak stress (negative)
        ecu: float
            Ultimate compressive strain (negative)
        para_c1: float
            Compression cyclic parameter 1
        para_c2: float
            Compression cyclic parameter 2
        para_c3: float
            Compression cyclic parameter 3
        para_c4: float
            Compression cyclic parameter 4
        para_c5: float
            Compression cyclic parameter 5
        para_c6: float
            Compression cyclic parameter 6
        rc: float
            Shape parameter of the compressive envelope

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.FRCC(osi, ec=25000.0, et1=0.00012, ft1=3.0, et2=0.004, ft2=4.5, etu=0.006, ftu=4.0, stu=500.0, para_t1=0.5, para_t2=0.2, para_t3=0.3, para_t4=0.4, para_t5=0.5, para_t6=0.3, ecp=-0.003, fcp=-40.0, ecu=-0.006, para_c1=0.5, para_c2=0.2, para_c3=0.3, para_c4=0.4, para_c5=0.5, para_c6=0.3, rc=2.0)
        """
        self.osi = osi
        self.ec = float(ec)
        self.et1 = float(et1)
        self.ft1 = float(ft1)
        self.et2 = float(et2)
        self.ft2 = float(ft2)
        self.etu = float(etu)
        self.ftu = float(ftu)
        self.stu = float(stu)
        self.para_t1 = float(para_t1)
        self.para_t2 = float(para_t2)
        self.para_t3 = float(para_t3)
        self.para_t4 = float(para_t4)
        self.para_t5 = float(para_t5)
        self.para_t6 = float(para_t6)
        self.ecp = float(ecp)
        self.fcp = float(fcp)
        self.ecu = float(ecu)
        self.para_c1 = float(para_c1)
        self.para_c2 = float(para_c2)
        self.para_c3 = float(para_c3)
        self.para_c4 = float(para_c4)
        self.para_c5 = float(para_c5)
        self.para_c6 = float(para_c6)
        self.rc = float(rc)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ec, self.et1, self.ft1, self.et2, self.ft2, self.etu, self.ftu, self.stu, self.para_t1, self.para_t2, self.para_t3, self.para_t4, self.para_t5, self.para_t6, self.ecp, self.fcp, self.ecu, self.para_c1, self.para_c2, self.para_c3, self.para_c4, self.para_c5, self.para_c6, self.rc]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class GMGCyclicReinforcedConcrete(UniaxialMaterialBase):
    """
    The GMGCyclicReinforcedConcrete UniaxialMaterial Class

    This command is used to construct a uniaxial material object for simulating the cyclic behavior of reinforced
    concrete members (Ghorbani et al., 2022), e.g. as a rotational or shear zero-length spring.
    """
    op_type = 'GMG_CyclicReinforcedConcrete'

    def __init__(self, osi, ke_pos, ke_neg, my_pos, my_neg, mc_pos, mc_neg, theta_c_pos, theta_c_neg, kd_pos, kd_neg, mr_pos, mr_neg, theta_u_pos, theta_u_neg, alpha_er_h, beta_er_h, alpha_er_c, beta_er_c, er_max_h, er_max_c, alpha_kunl_h, alpha_kunl_c, beta_krel_h, beta_krel_c, mu, gamma, c1, c2, c3, nu_h, nu_d):
        """
        Initial method for GMGCyclicReinforcedConcrete

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ke_pos: float
            Elastic stiffness of the spring in the first quadrant
        ke_neg: float
            Elastic stiffness of the spring in the third quadrant
        my_pos: float
            Yielding strength of the spring in the first quadrant
        my_neg: float
            Yielding strength of the spring in the third quadrant
        mc_pos: float
            Capping strength of the spring in the first quadrant
        mc_neg: float
            Capping strength of the spring in the third quadrant
        theta_c_pos: float
            Capping deformation of the spring in the first quadrant
        theta_c_neg: float
            Capping deformation of the spring in the third quadrant
        kd_pos: float
            Stiffness of the degrading branch in the first quadrant
        kd_neg: float
            Stiffness of the degrading branch in the third quadrant
        mr_pos: float
            Residual strength of the spring in the first quadrant
        mr_neg: float
            Residual strength of the spring in the third quadrant
        theta_u_pos: float
            Ultimate deformation of the spring in the first quadrant
        theta_u_neg: float
            Ultimate deformation of the spring in the third quadrant
        alpha_er_h: float
            Constant coefficient for adjusting ER in the hardening range
        beta_er_h: float
            Constant coefficient for adjusting ER in the hardening range
        alpha_er_c: float
            Constant coefficient for adjusting ER in the post-capping range
        beta_er_c: float
            Constant coefficient for adjusting ER in the post-capping range
        er_max_h: float
            Maximum energy ratio in the hardening range
        er_max_c: float
            Maximum energy ratio in the post-capping range
        alpha_kunl_h: float
            Constant coefficient for adjusting the unloading slope in the hardening range
        alpha_kunl_c: float
            Constant coefficient for adjusting the unloading slope in the post-capping range
        beta_krel_h: float
            Constant coefficient for adjusting the reloading slope in the hardening range
        beta_krel_c: float
            Constant coefficient for adjusting the reloading slope in the post-capping range
        mu: float
            Coefficient controlling the rate and the maximum values for the reloading-stiffness damage index
        gamma: float
            Coefficient adjusting the reference energy for the reloading-stiffness damage
        c1: float
            Constant parameter for scaling cyclic energy for strength damage
        c2: float
            Constant parameter for scaling cyclic energy for strength damage
        c3: float
            Constant parameter for scaling cyclic energy for strength damage
        nu_h: float
            Coefficient adjusting the rate of strength damage due to cycling in the hardening branch
        nu_d: float
            Coefficient adjusting the rate of strength damage due to cycling in the degrading branch

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.GMGCyclicReinforcedConcrete(osi, ke_pos=442032.89, ke_neg=442032.9, my_pos=3302.7, my_neg=-3302.7, mc_pos=3824.2, mc_neg=-3824.2, theta_c_pos=0.042, theta_c_neg=-0.042, kd_pos=-44203.2, kd_neg=-44203.2, mr_pos=627.4, mr_neg=-627.4, theta_u_pos=0.8, theta_u_neg=-0.8, alpha_er_h=0.2, beta_er_h=-0.21, alpha_er_c=0.2, beta_er_c=-0.21, er_max_h=0.6, er_max_c=0.3, alpha_kunl_h=32.4, alpha_kunl_c=25.4, beta_krel_h=1.4, beta_krel_c=1.0, mu=0.1, gamma=20.0, c1=0.75, c2=0.8, c3=1.0, nu_h=0.12, nu_d=0.55)
        """
        self.osi = osi
        self.ke_pos = float(ke_pos)
        self.ke_neg = float(ke_neg)
        self.my_pos = float(my_pos)
        self.my_neg = float(my_neg)
        self.mc_pos = float(mc_pos)
        self.mc_neg = float(mc_neg)
        self.theta_c_pos = float(theta_c_pos)
        self.theta_c_neg = float(theta_c_neg)
        self.kd_pos = float(kd_pos)
        self.kd_neg = float(kd_neg)
        self.mr_pos = float(mr_pos)
        self.mr_neg = float(mr_neg)
        self.theta_u_pos = float(theta_u_pos)
        self.theta_u_neg = float(theta_u_neg)
        self.alpha_er_h = float(alpha_er_h)
        self.beta_er_h = float(beta_er_h)
        self.alpha_er_c = float(alpha_er_c)
        self.beta_er_c = float(beta_er_c)
        self.er_max_h = float(er_max_h)
        self.er_max_c = float(er_max_c)
        self.alpha_kunl_h = float(alpha_kunl_h)
        self.alpha_kunl_c = float(alpha_kunl_c)
        self.beta_krel_h = float(beta_krel_h)
        self.beta_krel_c = float(beta_krel_c)
        self.mu = float(mu)
        self.gamma = float(gamma)
        self.c1 = float(c1)
        self.c2 = float(c2)
        self.c3 = float(c3)
        self.nu_h = float(nu_h)
        self.nu_d = float(nu_d)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ke_pos, self.ke_neg, self.my_pos, self.my_neg, self.mc_pos, self.mc_neg, self.theta_c_pos, self.theta_c_neg, self.kd_pos, self.kd_neg, self.mr_pos, self.mr_neg, self.theta_u_pos, self.theta_u_neg, self.alpha_er_h, self.beta_er_h, self.alpha_er_c, self.beta_er_c, self.er_max_h, self.er_max_c, self.alpha_kunl_h, self.alpha_kunl_c, self.beta_krel_h, self.beta_krel_c, self.mu, self.gamma, self.c1, self.c2, self.c3, self.nu_h, self.nu_d]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Masonry(UniaxialMaterialBase):
    """
    The Masonry UniaxialMaterial Class

    This command is used to construct a uniaxial hysteretic constitutive model for masonry struts developed by
    Crisafulli (1997) and modified by Torrisi (2012). The strut area varies with the axial deformation.
    """
    op_type = 'Masonry'

    def __init__(self, osi, fm, ft, um, uult, ucl, emo, length, a1, a2, d1, d2, ach, are, ba, bch, gun, gplu, gplr, exp1, exp2, ienv):
        """
        Initial method for Masonry

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fm: float
            Compression strength of masonry (fm < 0)
        ft: float
            Tension strength of masonry (ft > 0)
        um: float
            Strain at maximum strength (um < 0)
        uult: float
            Maximum compression strain (uult < 0)
        ucl: float
            Crack closing strain (ucl > 0)
        emo: float
            Initial elastic modulus
        length: float
            Initial length (just use 1.0)
        a1: float
            Initial strut area as a ratio of the initial area (=1)
        a2: float
            Ratio of residual strut area to the initial strut area (final area / initial area)
        d1: float
            Strain where strut degradation starts (d1 < 0); for strain > d1, area / initial area = a1
        d2: float
            Strain where strut degradation ends (d2 < 0); for strain < d2, area / initial area = a2
        ach: float
            Hysteresis parameter (0.3 to 0.6), see Crisafulli thesis
        are: float
            Strain reloading factor (0.2 to 0.4), see Crisafulli thesis
        ba: float
            Hysteresis parameter (1.5 to 2.0), see Crisafulli thesis
        bch: float
            Hysteresis parameter, see Crisafulli thesis
        gun: float
            Stiffness unloading factor (1.5 to 2.5), see Crisafulli thesis
        gplu: float
            Hysteresis parameter (0.5 to 0.7), see Crisafulli thesis
        gplr: float
            Hysteresis parameter (1.1 to 1.5), see Crisafulli thesis
        exp1: float
            Hysteresis parameter (1.5 to 2.0), see Crisafulli thesis
        exp2: float
            Hysteresis parameter (1.0 to 1.5), see Crisafulli thesis
        ienv: int
            Envelope type: 0 = Sargin descending branch, 1 = parabolic descending branch

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Masonry(osi, fm=-3.0, ft=0.15, um=-0.002, uult=-0.02, ucl=0.0001, emo=2500.0, length=1.0, a1=1.0, a2=0.5, d1=-0.002, d2=-0.01, ach=0.4, are=0.3, ba=1.8, bch=0.7, gun=2.0, gplu=0.6, gplr=1.3, exp1=1.8, exp2=1.2, ienv=1)
        """
        self.osi = osi
        self.fm = float(fm)
        self.ft = float(ft)
        self.um = float(um)
        self.uult = float(uult)
        self.ucl = float(ucl)
        self.emo = float(emo)
        self.length = float(length)
        self.a1 = float(a1)
        self.a2 = float(a2)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.ach = float(ach)
        self.are = float(are)
        self.ba = float(ba)
        self.bch = float(bch)
        self.gun = float(gun)
        self.gplu = float(gplu)
        self.gplr = float(gplr)
        self.exp1 = float(exp1)
        self.exp2 = float(exp2)
        self.ienv = int(ienv)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fm, self.ft, self.um, self.uult, self.ucl, self.emo, self.length, self.a1, self.a2, self.d1, self.d2, self.ach, self.are, self.ba, self.bch, self.gun, self.gplu, self.gplr, self.exp1, self.exp2, self.ienv]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Masonryt(UniaxialMaterialBase):
    """
    The Masonryt UniaxialMaterial Class

    This command is used to construct a variant of the Masonry uniaxial material (Crisafulli, 1997; Torrisi, 2012).
    It takes the same arguments as Masonry.
    """
    op_type = 'Masonryt'

    def __init__(self, osi, fm, ft, um, uult, ucl, emo, length, a1, a2, d1, d2, ach, are, ba, bch, gun, gplu, gplr, exp1, exp2, ienv):
        """
        Initial method for Masonryt

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fm: float
            Compression strength of masonry (fm < 0)
        ft: float
            Tension strength of masonry (ft > 0)
        um: float
            Strain at maximum strength (um < 0)
        uult: float
            Maximum compression strain (uult < 0)
        ucl: float
            Crack closing strain (ucl > 0)
        emo: float
            Initial elastic modulus
        length: float
            Initial length (just use 1.0)
        a1: float
            Initial strut area as a ratio of the initial area (=1)
        a2: float
            Ratio of residual strut area to the initial strut area (final area / initial area)
        d1: float
            Strain where strut degradation starts (d1 < 0); for strain > d1, area / initial area = a1
        d2: float
            Strain where strut degradation ends (d2 < 0); for strain < d2, area / initial area = a2
        ach: float
            Hysteresis parameter (0.3 to 0.6), see Crisafulli thesis
        are: float
            Strain reloading factor (0.2 to 0.4), see Crisafulli thesis
        ba: float
            Hysteresis parameter (1.5 to 2.0), see Crisafulli thesis
        bch: float
            Hysteresis parameter, see Crisafulli thesis
        gun: float
            Stiffness unloading factor (1.5 to 2.5), see Crisafulli thesis
        gplu: float
            Hysteresis parameter (0.5 to 0.7), see Crisafulli thesis
        gplr: float
            Hysteresis parameter (1.1 to 1.5), see Crisafulli thesis
        exp1: float
            Hysteresis parameter (1.5 to 2.0), see Crisafulli thesis
        exp2: float
            Hysteresis parameter (1.0 to 1.5), see Crisafulli thesis
        ienv: int
            Envelope type: 0 = Sargin descending branch, 1 = parabolic descending branch

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Masonryt(osi, fm=-3.0, ft=0.15, um=-0.002, uult=-0.02, ucl=0.0001, emo=2500.0, length=1.0, a1=1.0, a2=0.5, d1=-0.002, d2=-0.01, ach=0.4, are=0.3, ba=1.8, bch=0.7, gun=2.0, gplu=0.6, gplr=1.3, exp1=1.8, exp2=1.2, ienv=1)
        """
        self.osi = osi
        self.fm = float(fm)
        self.ft = float(ft)
        self.um = float(um)
        self.uult = float(uult)
        self.ucl = float(ucl)
        self.emo = float(emo)
        self.length = float(length)
        self.a1 = float(a1)
        self.a2 = float(a2)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.ach = float(ach)
        self.are = float(are)
        self.ba = float(ba)
        self.bch = float(bch)
        self.gun = float(gun)
        self.gplu = float(gplu)
        self.gplr = float(gplr)
        self.exp1 = float(exp1)
        self.exp2 = float(exp2)
        self.ienv = int(ienv)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fm, self.ft, self.um, self.uult, self.ucl, self.emo, self.length, self.a1, self.a2, self.d1, self.d2, self.ach, self.are, self.ba, self.bch, self.gun, self.gplu, self.gplr, self.exp1, self.exp2, self.ienv]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)
