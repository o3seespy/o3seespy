from o3seespy.command.uniaxial_material.base_material import UniaxialMaterialBase



class Elastic(UniaxialMaterialBase):
    """
    The Elastic UniaxialMaterial Class
    
    This command is used to construct an elastic uniaxial material object.
    """
    op_type = 'Elastic'

    def __init__(self, osi, e_mod, eta=0.0, eneg: float=None):
        """
        Initial method for Elastic

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Tangent
        eta: float, optional
            Damping tangent (optional, default=0.0)
        eneg: float (default=True), optional
            Tangent in compression (optional, default=e)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.eta = float(eta)
        if eneg is None:
            self.eneg = None
        else:
            self.eneg = float(eneg)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.eta]
        special_pms = ['eneg']
        packets = [False]
        for i, pm in enumerate(special_pms):
            if getattr(self, pm) is not None:
                if packets[i]:
                    self._parameters += [*getattr(self, pm)]
                else:
                    self._parameters += [getattr(self, pm)]
            else:
                break
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)

    def set_epos(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Epos', value, ele, eles)

    def set_eneg(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Eneg', value, ele, eles)

    def set_eta(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'eta', value, ele, eles)


class ElasticPP(UniaxialMaterialBase):
    """
    The ElasticPP UniaxialMaterial Class
    
    This command is used to construct an elastic perfectly-plastic uniaxial material object.
    """
    op_type = 'ElasticPP'

    def __init__(self, osi, e_mod, epsy_p, epsy_n: float=None, eps0=0.0):
        """
        Initial method for ElasticPP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Tangent
        epsy_p: float
            Strain or deformation at which material reaches plastic state in tension
        epsy_n: float (default=True), optional
            Strain or deformation at which material reaches plastic state in compression. (optional, default is tension
            value)
        eps0: float, optional
            Initial strain (optional, default: zero)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ElasticPP(osi, e_mod=1.0, epsy_p=1.0, epsy_n=None, eps0=0.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.epsy_p = float(epsy_p)
        if epsy_n is None:
            self.epsy_n = None
        else:
            self.epsy_n = float(epsy_n)
        self.eps0 = float(eps0)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.epsy_p]
        special_pms = ['epsy_n', 'eps0']
        packets = [False, False]
        for i, pm in enumerate(special_pms):
            if getattr(self, pm) is not None:
                if packets[i]:
                    self._parameters += [*getattr(self, pm)]
                else:
                    self._parameters += [getattr(self, pm)]
            else:
                break
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_fy(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Fy', value, ele, eles)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)

    def set_ep(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'ep', value, ele, eles)


class ElasticPPGap(UniaxialMaterialBase):
    """
    The ElasticPPGap UniaxialMaterial Class
    
    This command is used to construct an elastic perfectly-plastic gap uniaxial material object.
    """
    op_type = 'ElasticPPGap'

    def __init__(self, osi, e_mod, fy, gap, eta=0.0, damage='noDamage'):
        """
        Initial method for ElasticPPGap

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Tangent
        fy: float
            Stress or force at which material reaches plastic state
        gap: float
            Initial gap (strain or deformation)
        eta: float, optional
            Hardening ratio (=eh/e), which can be negative
        damage: str, optional
            An optional string to specify whether to accumulate damage or not in the material. with the default
            re-center on load reversal. is provided this recentering will not occur and gap will grow.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ElasticPPGap(osi, e_mod=1.0, fy=1.0, gap=1.0, eta=0.0, damage='noDamage')
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.fy = float(fy)
        self.gap = float(gap)
        self.eta = float(eta)
        self.damage = damage
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.fy, self.gap, self.eta, self.damage]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ENT(UniaxialMaterialBase):
    """
    The ENT UniaxialMaterial Class
    
    This command is used to construct a uniaxial elastic-no tension material object.
    """
    op_type = 'ENT'

    def __init__(self, osi, e_mod):
        """
        Initial method for ENT

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Tangent

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ENT(osi, e_mod=1.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)


class Parallel(UniaxialMaterialBase):
    """
    The Parallel UniaxialMaterial Class
    
    This command is used to construct a parallel material object made up of an arbitrary number of
    previously-constructed UniaxialMaterial objects.
    """
    op_type = 'Parallel'

    def __init__(self, osi, mats, factor_args: list=None):
        """
        Initial method for Parallel

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mats: list
            Identification objects of materials making up the material model
        factor_args: list, optional
            Factors to create a linear combination of the specified materials. factors can be negative to subtract one
            material from an other. (optional, default = 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None),
        >>>         o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)]
        >>> factor_args = [1.0, 1.0]
        >>> o3.uniaxial_material.Parallel(osi, mats=mats, factor_args=factor_args)
        """
        self.osi = osi
        self.mats = [x.tag for x in mats]
        self.factor_args = factor_args
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, *self.mats]
        if getattr(self, 'factor_args') is not None:
            self._parameters += ['-factors', *self.factor_args]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Series(UniaxialMaterialBase):
    """
    The Series UniaxialMaterial Class

    This command is used to construct a series material object made up of an arbitrary number of previously-constructed
    UniaxialMaterial objects.
    """
    op_type = 'Series'

    def __init__(self, osi, mats):
        """
        Initial method for Series

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mats: list
            Identification objects of materials making up the material model

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None),
        >>>         o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)]
        >>> o3.uniaxial_material.Series(osi, mats=mats)
        """
        self.osi = osi
        self.mats = mats
        self.mat_tags = [x.tag for x in mats]
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, *self.mat_tags]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class Elastic2(UniaxialMaterialBase):
    """
    The Elastic2 UniaxialMaterial Class

    This command is used to construct an elastic uniaxial material object whose tangent is the same in tension and
    compression.
    """
    op_type = 'Elastic2'

    def __init__(self, osi, e_mod, eta=0.0):
        """
        Initial method for Elastic2

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Tangent
        eta: float, optional
            Damping tangent (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Elastic2(osi, e_mod=200000.0, eta=0.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.eta = float(eta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.eta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ElasticPowerFunc(UniaxialMaterialBase):
    """
    The ElasticPowerFunc UniaxialMaterial Class

    This command is used to construct a uniaxial elastic power function material, where the stress is the sum of
    terms of the form coefficient * sign(strain) * abs(strain) ** exponent.
    """
    op_type = 'ElasticPowerFunc'

    def __init__(self, osi, coeffs, exps, eta=None):
        """
        Initial method for ElasticPowerFunc

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        coeffs: list
            Coefficients of the power function terms (at least one)
        exps: list
            Exponents of the power function terms (same length as coeffs)
        eta: float, optional
            Damping tangent (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ElasticPowerFunc(osi, coeffs=[1000.0, 200.0], exps=[1.0, 0.5], eta=None)
        """
        self.osi = osi
        self.coeffs = [float(x) for x in coeffs]
        self.exps = [float(x) for x in exps]
        if len(self.coeffs) == 0 or len(self.coeffs) != len(self.exps):
            raise ValueError('coeffs and exps must have the same non-zero length')
        if eta is None:
            self.eta = None
        else:
            self.eta = float(eta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag]
        if self.eta is not None:
            self._parameters += [self.eta]
        self._parameters += ['-coeff', *self.coeffs, '-exp', *self.exps]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ElasticThermal(UniaxialMaterialBase):
    """
    The ElasticThermal UniaxialMaterial Class

    This command is used to construct an elastic uniaxial material object with a thermal expansion coefficient (for
    thermal analysis).
    """
    op_type = 'ElasticThermal'

    def __init__(self, osi, e_mod, alpha, soft_type=None, eta=None, eneg=None):
        """
        Initial method for ElasticThermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Tangent
        alpha: float
            Thermal expansion coefficient
        soft_type: str, optional
            Temperature-dependent softening of the modulus, one of '-SteelSoft' or '-ConcreteSoft'. The OpenSees
            parser only reads eta and eneg when this flag is given.
        eta: float, optional
            Damping tangent (only used with soft_type, default=0.0)
        eneg: float, optional
            Tangent in compression (only used with soft_type, default=e_mod)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ElasticThermal(osi, e_mod=200000.0, alpha=1.2e-5, soft_type='-SteelSoft', eta=0.0, eneg=None)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.alpha = float(alpha)
        self.soft_type = soft_type
        if eta is None:
            self.eta = None
        else:
            self.eta = float(eta)
        if eneg is None:
            self.eneg = None
        else:
            self.eneg = float(eneg)
        if soft_type is None and (self.eta is not None or self.eneg is not None):
            raise ValueError('eta and eneg can only be set together with soft_type')
        if self.eneg is not None and self.eta is None:
            self.eta = 0.0
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.alpha]
        if self.soft_type is not None:
            self._parameters += [self.soft_type]
            if self.eta is not None:
                self._parameters += [self.eta]
                if self.eneg is not None:
                    self._parameters += [self.eneg]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Backbone(UniaxialMaterialBase):
    """
    The Backbone UniaxialMaterial Class

    This command is used to construct a uniaxial material that wraps a hystereticBackbone object, giving a
    nonlinear elastic response along the backbone curve.
    """
    op_type = 'Backbone'

    def __init__(self, osi, backbone, multiplier=None):
        """
        Initial method for Backbone

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        backbone: obj
            Hysteretic backbone object (created with the OpenSees `hystereticBackbone` command), only its tag is used
        multiplier: float, optional
            Factor applied to the backbone (optional, default=1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> bb = ...  # a hystereticBackbone object with a .tag
        >>> o3.uniaxial_material.Backbone(osi, backbone=bb, multiplier=None)
        """
        self.osi = osi
        self.backbone = backbone
        if multiplier is None:
            self.multiplier = None
        else:
            self.multiplier = float(multiplier)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.backbone.tag]
        if self.multiplier is not None:
            self._parameters += [self.multiplier]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Continuum(UniaxialMaterialBase):
    """
    The Continuum UniaxialMaterial Class

    This command is used to construct a uniaxial material from a three-dimensional nD material, by imposing zero
    stress in the transverse directions (the nD material must support the 'ThreeDimensional' stress state).
    """
    op_type = 'Continuum'

    def __init__(self, osi, nd_mat):
        """
        Initial method for Continuum

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        nd_mat: o3seespy.nd_material.NDMaterialBase
            The nD material to wrap (only its tag is used)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> nd_mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e6, nu=0.3, rho=0.0)
        >>> o3.uniaxial_material.Continuum(osi, nd_mat=nd_mat)
        """
        self.osi = osi
        self.nd_mat = nd_mat
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.nd_mat.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Multiplier(UniaxialMaterialBase):
    """
    The Multiplier UniaxialMaterial Class

    This command is used to construct a uniaxial material that multiplies the stress and tangent of another
    previously-constructed uniaxial material by a factor.
    """
    op_type = 'Multiplier'

    def __init__(self, osi, other_mat, multiplier):
        """
        Initial method for Multiplier

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other_mat: o3seespy.uniaxial_material.UniaxialMaterialBase
            The uniaxial material to wrap
        multiplier: float
            Factor applied to the stress and tangent

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other_mat = o3.uniaxial_material.Elastic(osi, e_mod=1000.0)
        >>> o3.uniaxial_material.Multiplier(osi, other_mat=other_mat, multiplier=0.8)
        """
        self.osi = osi
        self.other_mat = other_mat
        self.multiplier = float(multiplier)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other_mat.tag, self.multiplier]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TensionOnly(UniaxialMaterialBase):
    """
    The TensionOnly UniaxialMaterial Class

    This command is used to construct a uniaxial material that wraps another uniaxial material and gives zero stress
    in compression.
    """
    op_type = 'TensionOnly'

    def __init__(self, osi, other_mat):
        """
        Initial method for TensionOnly

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other_mat: o3seespy.uniaxial_material.UniaxialMaterialBase
            The uniaxial material to wrap

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other_mat = o3.uniaxial_material.Elastic(osi, e_mod=1000.0)
        >>> o3.uniaxial_material.TensionOnly(osi, other_mat=other_mat)
        """
        self.osi = osi
        self.other_mat = other_mat
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other_mat.tag]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Penalty(UniaxialMaterialBase):
    """
    The Penalty UniaxialMaterial Class

    This command is used to construct a uniaxial material that adds a small penalty stiffness to another uniaxial
    material, which can avoid a singular stiffness due to perfect plasticity.
    """
    op_type = 'Penalty'

    def __init__(self, osi, other_mat, penalty, no_stress=False):
        """
        Initial method for Penalty

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other_mat: o3seespy.uniaxial_material.UniaxialMaterialBase
            The uniaxial material to wrap
        penalty: float
            Penalty stiffness added to the wrapped material
        no_stress: bool, optional
            If True the penalty stiffness is added to the tangent only and no stress is added (flag '-noStress')

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other_mat = o3.uniaxial_material.ElasticPP(osi, e_mod=1000.0, epsy_p=0.01)
        >>> o3.uniaxial_material.Penalty(osi, other_mat=other_mat, penalty=1.0, no_stress=False)
        """
        self.osi = osi
        self.other_mat = other_mat
        self.penalty = float(penalty)
        self.no_stress = bool(no_stress)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other_mat.tag, self.penalty]
        if self.no_stress:
            self._parameters += ['-noStress']
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class OriginCentered(UniaxialMaterialBase):
    """
    The OriginCentered UniaxialMaterial Class

    This command is used to construct an origin-centered hysteretic uniaxial material defined by three force-strain
    points, the response always targeting the origin on unloading.
    """
    op_type = 'OriginCentered'

    def __init__(self, osi, f1, e1, f2, e2, f3, e3):
        """
        Initial method for OriginCentered

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        f1: float
            Force at the first point of the backbone
        e1: float
            Strain at the first point
        f2: float
            Force at the second point
        e2: float
            Strain at the second point (greater than e1)
        f3: float
            Force at the third point
        e3: float
            Strain at the third point (greater than e2)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.OriginCentered(osi, f1=100.0, e1=0.002, f2=150.0, e2=0.01, f3=160.0, e3=0.05)
        """
        self.osi = osi
        self.f1 = float(f1)
        self.e1 = float(e1)
        self.f2 = float(f2)
        self.e2 = float(e2)
        self.f3 = float(f3)
        self.e3 = float(e3)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.f1, self.e1, self.f2, self.e2, self.f3, self.e3]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class FlagShape(UniaxialMaterialBase):
    """
    The FlagShape UniaxialMaterial Class

    This command is used to construct a uniaxial flag-shaped (self-centring) material.
    """
    op_type = 'FlagShape'

    def __init__(self, osi, e_mod, fy, eh, beta=None):
        """
        Initial method for FlagShape

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Initial stiffness
        fy: float
            Yield force
        eh: float
            Plastic (hardening) stiffness
        beta: float, optional
            Parameter controlling flag behaviour, from 0 to 1. beta=0 gives bilinear elastic response, beta=1 gives
            bilinear hysteretic response (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.FlagShape(osi, e_mod=100.0, fy=100.0, eh=10.0, beta=0.5)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.fy = float(fy)
        self.eh = float(eh)
        if beta is None:
            self.beta = None
        else:
            self.beta = float(beta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.fy, self.eh]
        if self.beta is not None:
            self._parameters += [self.beta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class GNG(UniaxialMaterialBase):
    """
    The GNG UniaxialMaterial Class

    This command is used to construct a 'Grip n Grab' ratcheting, tension-only device material.
    """
    op_type = 'GNG'

    def __init__(self, osi, e_mod, sig_y, p, eta=None):
        """
        Initial method for GNG

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus (if zero, sig_y / 0.002 is used)
        sig_y: float
            Yield stress
        p: float
            Ratchet (engagement) parameter of the device, see GNGMaterial.cpp
        eta: float, optional
            Hardening ratio, -1 < eta < 1 (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.GNG(osi, e_mod=200000.0, sig_y=300.0, p=0.005, eta=None)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.sig_y = float(sig_y)
        self.p = float(p)
        if eta is None:
            self.eta = None
        else:
            self.eta = float(eta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.sig_y, self.p]
        if self.eta is not None:
            self._parameters += [self.eta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Ratchet(UniaxialMaterialBase):
    """
    The Ratchet UniaxialMaterial Class

    This command is used to construct a ratchet uniaxial material, which is engaged in tension but generates no
    force under compressive motion.
    """
    op_type = 'Ratchet'

    def __init__(self, osi, e_mod, f_travel, f_travel_init, rat_type):
        """
        Initial method for Ratchet

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus (must be positive)
        f_travel: float
            Free travel or pitch size (strain) before engaging in tension
        f_travel_init: float
            Free travel at the initial stage (0 means the ratchet is initially engaged)
        rat_type: int
            Type of ratchet. 1 is pitch-based (f_travel is the pitch size), 2 is friction-based (f_travel is the free
            travel)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Ratchet(osi, e_mod=1000.0, f_travel=0.01, f_travel_init=0.005, rat_type=1)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.f_travel = float(f_travel)
        self.f_travel_init = float(f_travel_init)
        self.rat_type = int(rat_type)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.f_travel, self.f_travel_init, self.rat_type]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)
