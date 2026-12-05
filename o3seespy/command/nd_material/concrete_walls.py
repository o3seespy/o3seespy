from o3seespy.command.nd_material.base_material import NDMaterialBase


class PlaneStressUserMaterial(NDMaterialBase):
    """
    The PlaneStressUserMaterial NDMaterial Class
    
    This command is used to create the multi-dimensional concrete material model that is based on the damage mechanism
    and smeared crack model.
    """
    op_type = 'PlaneStressUserMaterial'

    def __init__(self, osi, nstatevs, nprops, fc, ft, fcu, epsc0, epscu, epstu, stc):
        """
        Initial method for PlaneStressUserMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        nstatevs: None
            
        nprops: int
            Number of material properties (usually 7)
        fc: float
            Concrete compressive strength at 28 days (positive)
        ft: float
            Concrete tensile strength (positive)
        fcu: float
            Concrete crushing strength (negative)
        epsc0: float
            Concrete strain at maximum strength (negative)
        epscu: float
            Concrete strain at crushing strength (negative)
        epstu: float
            Ultimate tensile strain (positive)
        stc: float
            Shear retention factor

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.PlaneStressUserMaterial(osi, nstatevs=1, nprops=1, fc=1.0, ft=1.0, fcu=1.0, epsc0=1.0, epscu=1.0, epstu=1.0, stc=1.0)
        """
        self.osi = osi
        self.nstatevs = nstatevs
        self.nprops = int(nprops)
        self.fc = float(fc)
        self.ft = float(ft)
        self.fcu = float(fcu)
        self.epsc0 = float(epsc0)
        self.epscu = float(epscu)
        self.epstu = float(epstu)
        self.stc = float(stc)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.nstatevs, self.nprops, self.fc, self.ft, self.fcu, self.epsc0, self.epscu, self.epstu, self.stc]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PlateFromPlaneStress(NDMaterialBase):
    """
    The PlateFromPlaneStress NDMaterial Class
    
    This command is used to create the multi-dimensional concrete material model that is based on the damage mechanism
    and smeared crack model.
    """
    op_type = 'PlateFromPlaneStress'

    def __init__(self, osi, pre_def_mat, outof_plane_modulus):
        """
        Initial method for PlateFromPlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        pre_def_mat: obj
            Integer object identifying planestress material
        outof_plane_modulus: float
            Shear modulus for out of plane stresses

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
        >>> o3.nd_material.PlateFromPlaneStress(osi, pre_def_mat=mat, outof_plane_modulus=1.0)
        """
        self.osi = osi
        self.pre_def_mat = pre_def_mat
        self.outof_plane_modulus = float(outof_plane_modulus)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.pre_def_mat.tag, self.outof_plane_modulus]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PlateRebar(NDMaterialBase):
    """
    The PlateRebar NDMaterial Class
    
    This command is used to create the multi-dimensional reinforcement material.
    """
    op_type = 'PlateRebar'

    def __init__(self, osi, pre_def_mat, sita):
        """
        Initial method for PlateRebar

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        pre_def_mat: obj
            Integer object identifying uniaxial material
        sita: float
            Define the angle of reinforcement layer, 90 (longitudinal), 0 (tranverse)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> mat = o3.uniaxial_material.Elastic(osi, 1.0)
        >>> o3.nd_material.PlateRebar(osi, pre_def_mat=mat, sita=1.0)
        """
        self.osi = osi
        self.pre_def_mat = pre_def_mat
        self.sita = float(sita)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.pre_def_mat.tag, self.sita]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PlasticDamageConcretePlaneStress(NDMaterialBase):
    """
    The PlasticDamageConcretePlaneStress NDMaterial Class

    This command is used to construct a plane-stress plastic-damage model for concrete, combining plasticity with
    separate tensile and compressive damage.
    """
    op_type = 'PlasticDamageConcretePlaneStress'

    def __init__(self, osi, e_mod, nu, ft, fc, beta=None, ap=None, an=None, bn=None):
        """
        Initial method for PlasticDamageConcretePlaneStress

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
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> o3.nd_material.PlasticDamageConcretePlaneStress(osi, e_mod=30000.0, nu=0.2, ft=3.0, fc=30.0, beta=0.6, ap=0.5, an=2.0, bn=0.75)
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


class ConcreteMcftNonlinear5(NDMaterialBase):
    """
    The ConcreteMcftNonlinear5 NDMaterial Class

    This command is used to construct a plane-stress reinforced concrete material based on the Modified Compression
    Field Theory (MCFT), with smeared transverse reinforcement.
    """
    op_type = 'ConcreteMcftNonlinear5'

    def __init__(self, osi, fcu, ecu, ec, fcr, esv, fyv, alpha_v, ro_v):
        """
        Initial method for ConcreteMcftNonlinear5

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fcu: float
            Concrete compressive strength (negative)
        ecu: float
            Concrete strain at maximum strength (negative)
        ec: float
            Initial elastic modulus of the concrete
        fcr: float
            Concrete cracking strength (positive)
        esv: float
            Elastic modulus of the transverse reinforcement
        fyv: float
            Yield strength of the transverse reinforcement
        alpha_v: float
            Angle of the transverse reinforcement
        ro_v: float
            Reinforcement ratio of the transverse reinforcement

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.ConcreteMcftNonlinear5(osi, fcu=-30.0, ecu=-0.002, ec=30000.0, fcr=2.0, esv=200000.0, fyv=400.0, alpha_v=1.5708, ro_v=0.01)
        """
        self.osi = osi
        self.fcu = float(fcu)
        self.ecu = float(ecu)
        self.ec = float(ec)
        self.fcr = float(fcr)
        self.esv = float(esv)
        self.fyv = float(fyv)
        self.alpha_v = float(alpha_v)
        self.ro_v = float(ro_v)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fcu, self.ecu, self.ec, self.fcr, self.esv, self.fyv, self.alpha_v, self.ro_v]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteMcftNonlinear7(NDMaterialBase):
    """
    The ConcreteMcftNonlinear7 NDMaterial Class

    This command is used to construct a plane-stress reinforced concrete material based on the Modified Compression
    Field Theory (MCFT), with smeared transverse reinforcement (variant 7 of the material).
    """
    op_type = 'ConcreteMcftNonlinear7'

    def __init__(self, osi, fcu, ecu, ec, fcr, esv, fyv, alpha_v, ro_v):
        """
        Initial method for ConcreteMcftNonlinear7

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fcu: float
            Concrete compressive strength (negative)
        ecu: float
            Concrete strain at maximum strength (negative)
        ec: float
            Initial elastic modulus of the concrete
        fcr: float
            Concrete cracking strength (positive)
        esv: float
            Elastic modulus of the transverse reinforcement
        fyv: float
            Yield strength of the transverse reinforcement
        alpha_v: float
            Angle of the transverse reinforcement
        ro_v: float
            Reinforcement ratio of the transverse reinforcement

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.ConcreteMcftNonlinear7(osi, fcu=-30.0, ecu=-0.002, ec=30000.0, fcr=2.0, esv=200000.0, fyv=400.0, alpha_v=1.5708, ro_v=0.01)
        """
        self.osi = osi
        self.fcu = float(fcu)
        self.ecu = float(ecu)
        self.ec = float(ec)
        self.fcr = float(fcr)
        self.esv = float(esv)
        self.fyv = float(fyv)
        self.alpha_v = float(alpha_v)
        self.ro_v = float(ro_v)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fcu, self.ecu, self.ec, self.fcr, self.esv, self.fyv, self.alpha_v, self.ro_v]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ConcreteS(NDMaterialBase):
    """
    The ConcreteS NDMaterial Class

    This command is used to construct a plane-stress concrete material with smeared cracking and a smeared steel
    contribution.
    """
    op_type = 'ConcreteS'

    def __init__(self, osi, e_mod, nu, fc, ft, es):
        """
        Initial method for ConcreteS

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Initial elastic modulus of the concrete
        nu: float
            Poisson's ratio
        fc: float
            Concrete compressive strength (sign is ignored)
        ft: float
            Concrete tensile strength
        es: float
            Elastic modulus of the steel (sign is ignored)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.ConcreteS(osi, e_mod=30000.0, nu=0.2, fc=30.0, ft=3.0, es=200000.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.nu = float(nu)
        self.fc = float(fc)
        self.ft = float(ft)
        self.es = float(es)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.nu, self.fc, self.ft, self.es]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class OrthotropicRAConcrete(NDMaterialBase):
    """
    The OrthotropicRAConcrete NDMaterial Class

    This command is used to construct an orthotropic concrete layer (plane stress) 2D material with a rotating angle
    and tangent formulation for cyclic or reversed loading with damage. The concrete in each principal strain
    direction is represented by a uniaxial concrete material.
    """
    op_type = 'OrthotropicRAConcrete'

    def __init__(self, osi, conc, ecr, ec, rho, damage_cte1=None, damage_cte2=None):
        """
        Initial method for OrthotropicRAConcrete

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        conc: obj
            Uniaxial concrete material
        ecr: float
            Strain at tension cracking of the concrete
        ec: float
            Strain at the compression strength of the concrete
        rho: float
            Density
        damage_cte1: float, optional
            Damage constant 1 (default is 0.14)
        damage_cte2: float, optional
            Damage constant 2 (default is 0.6)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> conc = o3.uniaxial_material.Concrete02(osi, fpc=-30.0, epsc0=-0.002, fpcu=-6.0, eps_u=-0.006, lamb=0.1, ft=3.0, ets=3000.0)
        >>> o3.nd_material.OrthotropicRAConcrete(osi, conc=conc, ecr=0.00008, ec=-0.002, rho=0.0)
        """
        self.osi = osi
        self.conc = conc
        self.ecr = float(ecr)
        self.ec = float(ec)
        self.rho = float(rho)
        if damage_cte1 is None:
            self.damage_cte1 = None
        else:
            self.damage_cte1 = float(damage_cte1)
        if damage_cte2 is None:
            self.damage_cte2 = None
        else:
            self.damage_cte2 = float(damage_cte2)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.conc.tag, self.ecr, self.ec, self.rho]
        if getattr(self, 'damage_cte1') is not None:
            self._parameters += ['-damageCte1', self.damage_cte1]
        if getattr(self, 'damage_cte2') is not None:
            self._parameters += ['-damageCte2', self.damage_cte2]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SmearedSteelDoubleLayer(NDMaterialBase):
    """
    The SmearedSteelDoubleLayer NDMaterial Class

    This command is used to construct a double perpendicular smeared steel layer (plane stress) 2D material with a
    tangent formulation. Each layer works only in the direction of the bars, so a uniaxial material is used for the
    reinforcing steel in each direction.
    """
    op_type = 'SmearedSteelDoubleLayer'

    def __init__(self, osi, s1, s2, ratio_steel_layer1, ratio_steel_layer2, orientation_embedded_steel):
        """
        Initial method for SmearedSteelDoubleLayer

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        s1: obj
            Uniaxial material simulating the horizontal reinforcement
        s2: obj
            Uniaxial material simulating the vertical reinforcement
        ratio_steel_layer1: float
            Reinforcing ratio in the horizontal direction of the smeared steel
        ratio_steel_layer2: float
            Reinforcing ratio in the vertical direction of the smeared steel
        orientation_embedded_steel: float
            Orientation of the smeared steel layers (radians)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> s1 = o3.uniaxial_material.Steel01(osi, fy=400.0, e0=200000.0, b=0.01)
        >>> s2 = o3.uniaxial_material.Steel01(osi, fy=400.0, e0=200000.0, b=0.01)
        >>> o3.nd_material.SmearedSteelDoubleLayer(osi, s1=s1, s2=s2, ratio_steel_layer1=0.01, ratio_steel_layer2=0.01, orientation_embedded_steel=0.0)
        """
        self.osi = osi
        self.s1 = s1
        self.s2 = s2
        self.ratio_steel_layer1 = float(ratio_steel_layer1)
        self.ratio_steel_layer2 = float(ratio_steel_layer2)
        self.orientation_embedded_steel = float(orientation_embedded_steel)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.s1.tag, self.s2.tag, self.ratio_steel_layer1, self.ratio_steel_layer2, self.orientation_embedded_steel]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class MaterialCMM(NDMaterialBase):
    """
    The MaterialCMM NDMaterial Class

    This command is used to construct the CMM (Cyclic Multi-axial Model) concrete material. The material source code is
    restricted, so the constitutive routine is only available in builds that include it.
    """
    op_type = 'MaterialCMM'

    def __init__(self, osi, layer, mat_pars):
        """
        Initial method for MaterialCMM

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        layer: int
            Layer number
        mat_pars: list
            The 71 material parameters

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.nd_material.MaterialCMM(osi, layer=1, mat_pars=[0.1 * (i + 1) for i in range(71)])
        """
        self.osi = osi
        self.layer = int(layer)
        self.mat_pars = [float(x) for x in mat_pars]
        if len(self.mat_pars) != 71:
            raise ValueError('MaterialCMM requires 71 material parameters, got %i' % len(self.mat_pars))
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.layer, *self.mat_pars]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class FAFourSteelPCPlaneStress(NDMaterialBase):
    """
    The FAFourSteelPCPlaneStress NDMaterial Class

    This command is used to construct a fixed angle, four-layer (two tendon and two steel layers) prestressed
    concrete plane-stress material (Hsu and Mo).
    """
    op_type = 'FAFourSteelPCPlaneStress'

    def __init__(self, osi, rho, t1, t2, s1, s2, c1, c2, angle1, angle2, angle3, angle4, rou1, rou2, rou3, rou4, pstrain1, pstrain2, fpc, fy1, fy2, e0, epsc0):
        """
        Initial method for FAFourSteelPCPlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        t1: obj
            Uniaxial tendon material for prestressing layer 1 (e.g. TendonL01)
        t2: obj
            Uniaxial tendon material for prestressing layer 2 (e.g. TendonL01)
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        s2: obj
            Uniaxial steel material for reinforcement layer 2 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        angle3: float
            Angle of steel layer 3 with respect to the x-axis, in degrees
        angle4: float
            Angle of steel layer 4 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        rou3: float
            Reinforcement ratio of steel layer 3
        rou4: float
            Reinforcement ratio of steel layer 4
        pstrain1: float
            Initial prestrain of tendon layer 1
        pstrain2: float
            Initial prestrain of tendon layer 2
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy1: float
            Yield strength of the bare steel bar 1
        fy2: float
            Yield strength of the bare steel bar 2
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
        >>> t2 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.FAFourSteelPCPlaneStress(osi, rho=2.4e-9, t1=t1, t2=t2, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, pstrain1=0.005, pstrain2=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.t1 = t1
        self.t2 = t2
        self.s1 = s1
        self.s2 = s2
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.angle3 = float(angle3)
        self.angle4 = float(angle4)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.rou3 = float(rou3)
        self.rou4 = float(rou4)
        self.pstrain1 = float(pstrain1)
        self.pstrain2 = float(pstrain2)
        self.fpc = float(fpc)
        self.fy1 = float(fy1)
        self.fy2 = float(fy2)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.t1.tag, self.t2.tag, self.s1.tag, self.s2.tag, self.c1.tag, self.c2.tag, self.angle1, self.angle2, self.angle3, self.angle4, self.rou1, self.rou2, self.rou3, self.rou4, self.pstrain1, self.pstrain2, self.fpc, self.fy1, self.fy2, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class FAFourSteelRCPlaneStress(NDMaterialBase):
    """
    The FAFourSteelRCPlaneStress NDMaterial Class

    This command is used to construct a fixed angle, four-steel-layer reinforced concrete plane-stress material (Hsu
    and Mo).
    """
    op_type = 'FAFourSteelRCPlaneStress'

    def __init__(self, osi, rho, s1, s2, s3, s4, c1, c2, angle1, angle2, angle3, angle4, rou1, rou2, rou3, rou4, fpc, fy, e0, epsc0):
        """
        Initial method for FAFourSteelRCPlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        s2: obj
            Uniaxial steel material for reinforcement layer 2 (e.g. SteelZ01)
        s3: obj
            Uniaxial steel material for reinforcement layer 3 (e.g. SteelZ01)
        s4: obj
            Uniaxial steel material for reinforcement layer 4 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        angle3: float
            Angle of steel layer 3 with respect to the x-axis, in degrees
        angle4: float
            Angle of steel layer 4 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        rou3: float
            Reinforcement ratio of steel layer 3
        rou4: float
            Reinforcement ratio of steel layer 4
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy: float
            Yield strength of the bare steel bar
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s3 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s4 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.FAFourSteelRCPlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, s3=s3, s4=s4, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.s1 = s1
        self.s2 = s2
        self.s3 = s3
        self.s4 = s4
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.angle3 = float(angle3)
        self.angle4 = float(angle4)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.rou3 = float(rou3)
        self.rou4 = float(rou4)
        self.fpc = float(fpc)
        self.fy = float(fy)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.s1.tag, self.s2.tag, self.s3.tag, self.s4.tag, self.c1.tag, self.c2.tag, self.angle1, self.angle2, self.angle3, self.angle4, self.rou1, self.rou2, self.rou3, self.rou4, self.fpc, self.fy, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class FAPrestressedConcretePlaneStress(NDMaterialBase):
    """
    The FAPrestressedConcretePlaneStress NDMaterial Class

    This command is used to construct a fixed angle prestressed concrete plane-stress material (Hsu and Mo).
    """
    op_type = 'FAPrestressedConcretePlaneStress'

    def __init__(self, osi, rho, t1, s1, c1, c2, angle1, angle2, rou1, rou2, pstrain, fpc, fy1, fy2, e0, epsc0):
        """
        Initial method for FAPrestressedConcretePlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        t1: obj
            Uniaxial tendon material for prestressing layer 1 (e.g. TendonL01)
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        pstrain: float
            Initial prestrain of the tendon
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy1: float
            Yield strength of the bare steel bar 1
        fy2: float
            Yield strength of the bare steel bar 2
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.01, epsp=0.005)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.FAPrestressedConcretePlaneStress(osi, rho=2.4e-9, t1=t1, s1=s1, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, pstrain=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.t1 = t1
        self.s1 = s1
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.pstrain = float(pstrain)
        self.fpc = float(fpc)
        self.fy1 = float(fy1)
        self.fy2 = float(fy2)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.t1.tag, self.s1.tag, self.c1.tag, self.c2.tag, self.angle1, self.angle2, self.rou1, self.rou2, self.pstrain, self.fpc, self.fy1, self.fy2, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class FAReinforceConcretePlaneStress(NDMaterialBase):
    """
    The FAReinforceConcretePlaneStress NDMaterial Class

    This command is used to construct a fixed angle reinforced concrete plane-stress material (Hsu and Mo).
    """
    op_type = 'FAReinforceConcretePlaneStress'

    def __init__(self, osi, rho, s1, s2, c1, c2, angle1, angle2, rou1, rou2, fpc, fy, e0, epsc0):
        """
        Initial method for FAReinforceConcretePlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        s2: obj
            Uniaxial steel material for reinforcement layer 2 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy: float
            Yield strength of the bare steel bar
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
        >>> s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.FAReinforceConcretePlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.s1 = s1
        self.s2 = s2
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.fpc = float(fpc)
        self.fy = float(fy)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.s1.tag, self.s2.tag, self.c1.tag, self.c2.tag, self.angle1, self.angle2, self.rou1, self.rou2, self.fpc, self.fy, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


FAReinforcedConcretePlaneStress = FAReinforceConcretePlaneStress



class PrestressedConcretePlaneStress(NDMaterialBase):
    """
    The PrestressedConcretePlaneStress NDMaterial Class

    This command is used to construct a rotating angle prestressed concrete plane-stress material (Hsu and Mo).
    """
    op_type = 'PrestressedConcretePlaneStress'

    def __init__(self, osi, rho, t1, s1, c1, c2, angle1, angle2, rou1, rou2, pstrain, fpc, fy1, fy2, e0, epsc0):
        """
        Initial method for PrestressedConcretePlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        t1: obj
            Uniaxial tendon material for prestressing layer 1 (e.g. TendonL01)
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        pstrain: float
            Initial prestrain of the tendon
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy1: float
            Yield strength of the bare steel bar 1
        fy2: float
            Yield strength of the bare steel bar 2
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.01, epsp=0.005)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.PrestressedConcretePlaneStress(osi, rho=2.4e-9, t1=t1, s1=s1, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, pstrain=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.t1 = t1
        self.s1 = s1
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.pstrain = float(pstrain)
        self.fpc = float(fpc)
        self.fy1 = float(fy1)
        self.fy2 = float(fy2)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        # The OpenSees parser reads six integers after rho (the four material tags plus two more) but
        # only uses the first four, so two placeholder integers are needed to keep the remaining
        # arguments aligned.
        self._parameters = [self.op_type, self._tag, self.rho, self.t1.tag, self.s1.tag, self.c1.tag, self.c2.tag, 0, 0, self.angle1, self.angle2, self.rou1, self.rou2, self.pstrain, self.fpc, self.fy1, self.fy2, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class RAFourSteelPCPlaneStress(NDMaterialBase):
    """
    The RAFourSteelPCPlaneStress NDMaterial Class

    This command is used to construct a rotating angle, four-layer (two tendon and two steel layers) prestressed
    concrete plane-stress material (Hsu and Mo).
    """
    op_type = 'RAFourSteelPCPlaneStress'

    def __init__(self, osi, rho, t1, t2, s1, s2, c1, c2, angle1, angle2, angle3, angle4, rou1, rou2, rou3, rou4, pstrain1, pstrain2, fpc, fy1, fy2, e0, epsc0):
        """
        Initial method for RAFourSteelPCPlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        t1: obj
            Uniaxial tendon material for prestressing layer 1 (e.g. TendonL01)
        t2: obj
            Uniaxial tendon material for prestressing layer 2 (e.g. TendonL01)
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        s2: obj
            Uniaxial steel material for reinforcement layer 2 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        angle3: float
            Angle of steel layer 3 with respect to the x-axis, in degrees
        angle4: float
            Angle of steel layer 4 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        rou3: float
            Reinforcement ratio of steel layer 3
        rou4: float
            Reinforcement ratio of steel layer 4
        pstrain1: float
            Initial prestrain of tendon layer 1
        pstrain2: float
            Initial prestrain of tendon layer 2
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy1: float
            Yield strength of the bare steel bar 1
        fy2: float
            Yield strength of the bare steel bar 2
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
        >>> t2 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.RAFourSteelPCPlaneStress(osi, rho=2.4e-9, t1=t1, t2=t2, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, pstrain1=0.005, pstrain2=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.t1 = t1
        self.t2 = t2
        self.s1 = s1
        self.s2 = s2
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.angle3 = float(angle3)
        self.angle4 = float(angle4)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.rou3 = float(rou3)
        self.rou4 = float(rou4)
        self.pstrain1 = float(pstrain1)
        self.pstrain2 = float(pstrain2)
        self.fpc = float(fpc)
        self.fy1 = float(fy1)
        self.fy2 = float(fy2)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.t1.tag, self.t2.tag, self.s1.tag, self.s2.tag, self.c1.tag, self.c2.tag, self.angle1, self.angle2, self.angle3, self.angle4, self.rou1, self.rou2, self.rou3, self.rou4, self.pstrain1, self.pstrain2, self.fpc, self.fy1, self.fy2, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class RAFourSteelRCPlaneStress(NDMaterialBase):
    """
    The RAFourSteelRCPlaneStress NDMaterial Class

    This command is used to construct a rotating angle, four-steel-layer reinforced concrete plane-stress material
    (Hsu and Mo).
    """
    op_type = 'RAFourSteelRCPlaneStress'

    def __init__(self, osi, rho, s1, s2, s3, s4, c1, c2, angle1, angle2, angle3, angle4, rou1, rou2, rou3, rou4, fpc, fy, e0, epsc0):
        """
        Initial method for RAFourSteelRCPlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        s2: obj
            Uniaxial steel material for reinforcement layer 2 (e.g. SteelZ01)
        s3: obj
            Uniaxial steel material for reinforcement layer 3 (e.g. SteelZ01)
        s4: obj
            Uniaxial steel material for reinforcement layer 4 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        angle3: float
            Angle of steel layer 3 with respect to the x-axis, in degrees
        angle4: float
            Angle of steel layer 4 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        rou3: float
            Reinforcement ratio of steel layer 3
        rou4: float
            Reinforcement ratio of steel layer 4
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy: float
            Yield strength of the bare steel bar
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s3 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> s4 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.RAFourSteelRCPlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, s3=s3, s4=s4, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.s1 = s1
        self.s2 = s2
        self.s3 = s3
        self.s4 = s4
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.angle3 = float(angle3)
        self.angle4 = float(angle4)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.rou3 = float(rou3)
        self.rou4 = float(rou4)
        self.fpc = float(fpc)
        self.fy = float(fy)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.s1.tag, self.s2.tag, self.s3.tag, self.s4.tag, self.c1.tag, self.c2.tag, self.angle1, self.angle2, self.angle3, self.angle4, self.rou1, self.rou2, self.rou3, self.rou4, self.fpc, self.fy, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class ReinforceConcretePlaneStress(NDMaterialBase):
    """
    The ReinforceConcretePlaneStress NDMaterial Class

    This command is used to construct a rotating angle reinforced concrete plane-stress material (Hsu and Mo).
    """
    op_type = 'ReinforceConcretePlaneStress'

    def __init__(self, osi, rho, s1, s2, c1, c2, angle1, angle2, rou1, rou2, fpc, fy, e0, epsc0):
        """
        Initial method for ReinforceConcretePlaneStress

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        rho: float
            Density
        s1: obj
            Uniaxial steel material for reinforcement layer 1 (e.g. SteelZ01)
        s2: obj
            Uniaxial steel material for reinforcement layer 2 (e.g. SteelZ01)
        c1: obj
            Uniaxial concrete material for principal direction 1 (e.g. ConcreteL01 or ConcreteZ01)
        c2: obj
            Uniaxial concrete material for principal direction 2 (e.g. ConcreteL01 or ConcreteZ01)
        angle1: float
            Angle of steel layer 1 with respect to the x-axis, in degrees
        angle2: float
            Angle of steel layer 2 with respect to the x-axis, in degrees
        rou1: float
            Reinforcement ratio of steel layer 1
        rou2: float
            Reinforcement ratio of steel layer 2
        fpc: float
            Concrete compressive strength (sign is ignored)
        fy: float
            Yield strength of the bare steel bar
        e0: float
            Initial elastic modulus of the steel
        epsc0: float
            Concrete strain at maximum strength (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
        >>> s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
        >>> c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
        >>> o3.nd_material.ReinforceConcretePlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)
        """
        self.osi = osi
        self.rho = float(rho)
        self.s1 = s1
        self.s2 = s2
        self.c1 = c1
        self.c2 = c2
        self.angle1 = float(angle1)
        self.angle2 = float(angle2)
        self.rou1 = float(rou1)
        self.rou2 = float(rou2)
        self.fpc = float(fpc)
        self.fy = float(fy)
        self.e0 = float(e0)
        self.epsc0 = float(epsc0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.rho, self.s1.tag, self.s2.tag, self.c1.tag, self.c2.tag, self.angle1, self.angle2, self.rou1, self.rou2, self.fpc, self.fy, self.e0, self.epsc0]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


ReinforcedConcretePlaneStress = ReinforceConcretePlaneStress
