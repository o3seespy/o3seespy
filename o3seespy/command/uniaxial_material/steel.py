from o3seespy.command.uniaxial_material.base_material import UniaxialMaterialBase



class Steel01(UniaxialMaterialBase):
    """
    The Steel01 UniaxialMaterial Class

    This command is used to construct a uniaxial bilinear steel material object with kinematic hardening and optional
    isotropic hardening described by a non-linear evolution equation (REF: Fedeas).
    """
    op_type = "Steel01"

    def __init__(self, osi, fy: float, e0: float, b: float, a1=None, a2=None, a3=None, a4=None):
        """
        Initial method for Steel01

        Parameters
        ----------
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        a1: float
            Isotropic hardening parameter, increase of compression yield envelope as proportion of yield strength after
            a plastic strain of :math:`a_2*(f_y/e_0)` (optional)
        a2: float
            Isotropic hardening parameter
        a3: float
            Isotropic hardening parameter, increase of tension yield envelope as proportion of yield strength after a
            plastic strain of :math:`a_4*(f_y/e_0)`. (optional)
        a4: float
            Isotropic hardening parameter (see explanation
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.a_values = [a1, a2, a3, a4]
        self.a1 = a1
        self.a2 = a2
        self.a3 = a3
        self.a4 = a4
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self.tag, self.fy, self.e0, self.b]
        for a in self.a_values:
            if a is None:
                break
            self._parameters.append(a)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_fy(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Fy', value, ele, eles)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)

    def set_b(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'b', value, ele, eles)

    def set_a1(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a1', value, ele, eles)

    def set_a2(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a2', value, ele, eles)

    def set_a3(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a3', value, ele, eles)

    def set_a4(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a4', value, ele, eles)



class Steel02(UniaxialMaterialBase):
    """
    The Steel02 UniaxialMaterial Class
    
    This command is used to construct a uniaxial Giuffre-Menegotto-Pinto steel material object with isotropic strain
    hardening.
    """
    op_type = 'Steel02'

    def __init__(self, osi, fy, e0, b, params, a1: float=None, a2=1.0, a3: float=None, a4=1.0, sig_init=0.0):
        r"""
        Initial method for Steel02

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        params: list
            Parameters to control the transition from elastic to plastic branches. ``params=[r0,cr1,cr2]``. recommended
            values: r0=between 10 and 20, cr1=0.925, cr2=0.15
        a1: float (default=True), optional
            Isotropic hardening parameter, increase of compression yield envelope as proportion of yield strength after
            a plastic strain of :math:`a_2*(f_y/e_0)` 
        a2: float, optional
            Isotropic hardening parameter
        a3: float (default=True), optional
            Isotropic hardening parameter, increase of tension yield envelope as proportion of yield strength after a
            plastic strain of :math:`a_4*(f_y/e_0)`. 
        a4: float, optional
            Isotropic hardening parameter (see explanation
        sig_init: float, optional
            Initial stress value (optional, default: 0.0) the strain is calculated from ``epsp=siginit/e`` :: if
            (siginit!= 0.0) { double epsinit = siginit/e; eps = trialstrain+epsinit; } else { eps = trialstrain; }

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Steel02(osi, fy=1.0, e0=1.0, b=1.0, params=[15, 0.925, 0.15])
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.params = params
        if a1 is None:
            self.a1 = None
        else:
            self.a1 = float(a1)
        self.a2 = float(a2)
        if a3 is None:
            self.a3 = None
        else:
            self.a3 = float(a3)
        self.a4 = float(a4)
        self.sig_init = float(sig_init)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.b, *self.params]
        special_pms = ['a1', 'a2', 'a3', 'a4', 'sig_init']
        packets = [False, False, False, False, False]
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

    def set_b(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'b', value, ele, eles)

    def set_a1(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a1', value, ele, eles)

    def set_a2(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a2', value, ele, eles)

    def set_a3(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a3', value, ele, eles)

    def set_a4(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a4', value, ele, eles)


class Hysteretic(UniaxialMaterialBase):
    """
    The Hysteretic UniaxialMaterial Class

    This command is used to construct a uniaxial bilinear hysteretic material object with pinching of force and
    deformation, damage due to ductility and energy, and degraded unloading stiffness based on ductility.
    """
    op_type = 'Hysteretic'

    def __init__(self, osi, p1, p2, p3=None, n1=None, n2=None, n3=None, pinch_x=1.0, pinch_y=1.0, damage1=0.0,
                 damage2=0.0, beta=0.0):
        """
        Initial method for Hysteretic

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        p1: list
            ``p1=[s1p, e1p]``, stress and strain (or force & deformation) at first point of the envelope in the positive
            direction
        p2: list
            ``p2=[s2p, e2p]``, stress and strain (or force & deformation) at second point of the envelope in the
            positive direction
        p3: list (default=True), optional
            ``p3=[s3p, e3p]``, stress and strain (or force & deformation) at third point of the envelope in the positive
            direction
        n1: list
            ``n1=[s1n, e1n]``, stress and strain (or force & deformation) at first point of the envelope in the negative
            direction
        n2: list
            ``n2=[s2n, e2n]``, stress and strain (or force & deformation) at second point of the envelope in the
            negative direction
        n3: list (default=True), optional
            ``n3=[s3n, e3n]``, stress and strain (or force & deformation) at third point of the envelope in the negative
            direction
        pinch_x: float
            Pinching factor for strain (or deformation) during reloading
        pinch_y: float
            Pinching factor for stress (or force) during reloading
        damage1: float
            Damage due to ductility: d1(mu-1)
        damage2: float
            Damage due to energy: d2(eii/eult)
        beta: float, optional
            Power used to determine the degraded unloading stiffness based on ductility, mu-beta (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> p1 = [0.5, 0.5]
        >>> p2 = [1.0, 1.0]
        >>> p3 = [0, 1.5]
        >>> n1 = [-0.5, -0.5]
        >>> n2 = [-1.0, -1.0]
        >>> n3 = [0, -1.5]
        >>> o3.uniaxial_material.Hysteretic(osi, p1=p1, p2=p2, p3=p3, n1=n1, n2=n2, n3=n3, pinch_x=1, pinch_y=0, damage1=0, damage2=0)
        """
        self.osi = osi
        self.p1 = p1
        self.p2 = p2
        self.p3 = p3
        if n1 is None:
            self.n1 = [-p1[0], -p1[1]]
        else:
            self.n1 = n1
        if n2 is None:
            self.n2 = [-p2[0], -p2[1]]
        else:
            self.n2 = n2
        if n3 is None:
            if p3 is None:
                self.n3 = None
            else:
                self.n3 = [-p3[0], -p3[1]]
        else:
            self.n3 = n3
        self.pinch_x = float(pinch_x)
        self.pinch_y = float(pinch_y)
        self.damage1 = float(damage1)
        self.damage2 = float(damage2)
        self.beta = float(beta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        if self.p3 is None:
            self._parameters = [self.op_type, self._tag, *self.p1, *self.p2, *self.n1, *self.n2]
        else:
            self._parameters = [self.op_type, self._tag, *self.p1, *self.p2, *self.p3, *self.n1, *self.n2, *self.n3]
        self._parameters += [self.pinch_x, self.pinch_y, self.damage1, self.damage2, self.beta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)



class ReinforcingSteelGABuck(UniaxialMaterialBase):
    """
    The ReinforcingSteelGABuck UniaxialMaterial Class
    
    This command is used to construct a ReinforcingSteel uniaxial material object. This object is intended to be used in
    a reinforced concrete fiber section as the steel reinforcing material.
    """
    op_type = 'ReinforcingSteel'

    def __init__(self, osi, fy, fu, es, esh, eps_sh, eps_ult, lsr, beta, r, gamma):
        """
        Initial method for ReinforcingSteelGABuck

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield stress in tension
        fu: float
            Ultimate stress in tension
        es: float
            Initial elastic tangent
        esh: float
            Tangent at initial strain hardening
        eps_sh: float
            Strain corresponding to initial strain hardening
        eps_ult: float
            Strain at peak stress
        lsr: float
            Slenderness ratio
        beta: float
            Amplification factor for the buckled stress strain curve.
        r: float
            Buckling reduction factor r can be a real number between [0.0 and 1.0] r=1.0 full reduction (no buckling)
            r=0.0 no reduction 0.0<r<1.0 linear interpolation between buckled and unbuckled curves
        gamma: float
            Buckling constant

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ReinforcingSteelGABuck(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, lsr=1.0, beta=1.0, r=1.0, gamma=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fu = float(fu)
        self.es = float(es)
        self.esh = float(esh)
        self.eps_sh = float(eps_sh)
        self.eps_ult = float(eps_ult)
        self.lsr = float(lsr)
        self.beta = float(beta)
        self.r = float(r)
        self.gamma = float(gamma)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fu, self.es, self.esh, self.eps_sh, self.eps_ult, '-GABuck', self.lsr, self.beta, self.r, self.gamma]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ReinforcingSteel(UniaxialMaterialBase):
    """
    The ReinforcingSteelDMBuck UniaxialMaterial Class

    This command is used to construct a ReinforcingSteel uniaxial material object. This object is intended to be used in
    a reinforced concrete fiber section as the steel reinforcing material.
    """
    op_type = 'ReinforcingSteel'

    def __init__(self, osi, fy, fu, e_mod, e_mod_sh, eps_sh, eps_ult, buck=None, cm_fatigue=None, mp_curve=None):
        """
        Initial method for ReinforcingSteelDMBuck

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield stress in tension
        fu: float
            Ultimate stress in tension
        e_mod: float
            Initial elastic tangent
        e_mod_sh: float
            Tangent at initial strain hardening
        eps_sh: float
            Strain corresponding to initial strain hardening
        eps_ult: float
            Strain at peak stress
        lsr: float
            Slenderness ratio
        alpha: float, optional
            Coffin-manson constant a

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ReinforcingSteelDMBuck(osi, fy=1.0, fu=1.0, e_mod=1.0, e_mod_sh=1.0, eps_sh=1.0, eps_ult=1.0, lsr_2=1, alpha=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fu = float(fu)
        self.e_mod = float(e_mod)
        self.e_mod_sh = float(e_mod_sh)
        self.eps_sh = float(eps_sh)
        self.eps_ult = float(eps_ult)
        if buck is None:
            self.buck_pms = []
        else:
            self.buck_pms = []  # TODO:
        if cm_fatigue is None:
            self.cm_fatigue = None
            self.cm_params = []
        else:
            self.cm_fatigue = cm_fatigue
            self.cm_params = ['-CMFatigue', cm_fatigue['cf'], cm_fatigue['alpha'], cm_fatigue['cd']]
        if mp_curve is None:
            self.mp_curve = None
            self.mp_params = []
        else:
            self.mp_curve = mp_curve
            r1 = self.mp_curve.setdefault('r1', 0.333)
            r2 = self.mp_curve.setdefault('r2', 18)
            r3 = self.mp_curve.setdefault('r3', 4)
            self.mp_params = ['-MPCurveParams', r1, r2, r3]

        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fu, self.e_mod, self.e_mod_sh, self.eps_sh,
                            self.eps_ult, *self.buck_pms, *self.cm_params, *self.mp_params]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ReinforcingSteelDMBuck(UniaxialMaterialBase):
    """
    The ReinforcingSteelDMBuck UniaxialMaterial Class
    
    This command is used to construct a ReinforcingSteel uniaxial material object. This object is intended to be used in
    a reinforced concrete fiber section as the steel reinforcing material.
    """
    op_type = 'ReinforcingSteel'

    def __init__(self, osi, fy, fu, e_mod, e_mod_sh, eps_sh, eps_ult, lsr, alpha=1.0, cm_fatigue=None, mp_curve=None):
        """
        Initial method for ReinforcingSteelDMBuck

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield stress in tension
        fu: float
            Ultimate stress in tension
        e_mod: float
            Initial elastic tangent
        e_mod_sh: float
            Tangent at initial strain hardening
        eps_sh: float
            Strain corresponding to initial strain hardening
        eps_ult: float
            Strain at peak stress
        lsr: float
            Slenderness ratio
        alpha: float, optional
            Coffin-manson constant a

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ReinforcingSteelDMBuck(osi, fy=1.0, fu=1.0, e_mod=1.0, e_mod_sh=1.0, eps_sh=1.0, eps_ult=1.0, lsr=1, alpha=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fu = float(fu)
        self.e_mod = float(e_mod)
        self.e_mod_sh = float(e_mod_sh)
        self.eps_sh = float(eps_sh)
        self.eps_ult = float(eps_ult)
        self.lsr = float(lsr)
        self.alpha = float(alpha)
        if cm_fatigue is None:
            self.cm_fatigue = None
            self.cm_params = []
        else:
            self.cm_fatigue = cm_fatigue
            self.cm_params = ['-CMFatigue', cm_fatigue['cf'], cm_fatigue['alpha'], cm_fatigue['cd']]
        if mp_curve is None:
            self.mp_curve = None
            self.mp_params = []
        else:
            self.mp_curve = mp_curve
            r1 = self.mp_curve.setdefault('r1', 0.333)
            r2 = self.mp_curve.setdefault('r2', 18)
            r3 = self.mp_curve.setdefault('r3', 4)
            self.mp_params = ['-MPCurveParams', r1, r2, r3]

        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fu, self.e_mod, self.e_mod_sh, self.eps_sh, self.eps_ult, '-DMBuck', self.lsr, self.alpha, *self.cm_params, *self.mp_params]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

class ReinforcingSteelCMFatigue(UniaxialMaterialBase):
    """
    The ReinforcingSteelCMFatigue UniaxialMaterial Class
    
    This command is used to construct a ReinforcingSteel uniaxial material object. This object is intended to be used in
    a reinforced concrete fiber section as the steel reinforcing material.
    """
    op_type = 'ReinforcingSteel'

    def __init__(self, osi, fy, fu, es, esh, eps_sh, eps_ult, cf, alpha_2, cd):
        """
        Initial method for ReinforcingSteelCMFatigue

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield stress in tension
        fu: float
            Ultimate stress in tension
        es: float
            Initial elastic tangent
        esh: float
            Tangent at initial strain hardening
        eps_sh: float
            Strain corresponding to initial strain hardening
        eps_ult: float
            Strain at peak stress
        cf: float
            Coffin-manson constant c
        alpha_2: None
            
        cd: float
            Cyclic strength reduction constant

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ReinforcingSteelCMFatigue(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, cf=1.0, alpha_2=1, cd=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fu = float(fu)
        self.es = float(es)
        self.esh = float(esh)
        self.eps_sh = float(eps_sh)
        self.eps_ult = float(eps_ult)
        self.cf = float(cf)
        self.alpha_2 = alpha_2
        self.cd = float(cd)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fu, self.es, self.esh, self.eps_sh, self.eps_ult, '-CMFatigue', self.cf, self.alpha_2, self.cd]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

class ReinforcingSteelIsoHard(UniaxialMaterialBase):
    """
    The ReinforcingSteelIsoHard UniaxialMaterial Class
    
    This command is used to construct a ReinforcingSteel uniaxial material object. This object is intended to be used in
    a reinforced concrete fiber section as the steel reinforcing material.
    """
    op_type = 'ReinforcingSteel'

    def __init__(self, osi, fy, fu, es, esh, eps_sh, eps_ult, a1=4.3, limit=1.0):
        """
        Initial method for ReinforcingSteelIsoHard

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield stress in tension
        fu: float
            Ultimate stress in tension
        es: float
            Initial elastic tangent
        esh: float
            Tangent at initial strain hardening
        eps_sh: float
            Strain corresponding to initial strain hardening
        eps_ult: float
            Strain at peak stress
        a1: float, optional
            Hardening constant (default = 4.3)
        limit: float, optional
            Limit for the reduction of the yield plateau. % of original plateau length to remain (0.01 < limit < 1.0 )
            limit =1.0, then no reduction takes place (default =0.01)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ReinforcingSteelIsoHard(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, a1=4.3, limit=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fu = float(fu)
        self.es = float(es)
        self.esh = float(esh)
        self.eps_sh = float(eps_sh)
        self.eps_ult = float(eps_ult)
        self.a1 = float(a1)
        self.limit = float(limit)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fu, self.es, self.esh, self.eps_sh, self.eps_ult, '-IsoHard', self.a1, self.limit]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

class ReinforcingSteelMPCurveParams(UniaxialMaterialBase):
    """
    The ReinforcingSteelMPCurveParams UniaxialMaterial Class
    
    This command is used to construct a ReinforcingSteel uniaxial material object. This object is intended to be used in
    a reinforced concrete fiber section as the steel reinforcing material.
    """
    op_type = 'ReinforcingSteel'

    def __init__(self, osi, fy, fu, es, esh, eps_sh, eps_ult, r1=0.333, r2=18.0, r3=4.0):
        """
        Initial method for ReinforcingSteelMPCurveParams

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield stress in tension
        fu: float
            Ultimate stress in tension
        es: float
            Initial elastic tangent
        esh: float
            Tangent at initial strain hardening
        eps_sh: float
            Strain corresponding to initial strain hardening
        eps_ult: float
            Strain at peak stress
        r1: float, optional
            (default = 0.333)
        r2: float, optional
            (default = 18)
        r3: float, optional
            (default = 4)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ReinforcingSteelMPCurveParams(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, r1=0.333, r2=18.0, r3=4.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fu = float(fu)
        self.es = float(es)
        self.esh = float(esh)
        self.eps_sh = float(eps_sh)
        self.eps_ult = float(eps_ult)
        self.r1 = float(r1)
        self.r2 = float(r2)
        self.r3 = float(r3)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fu, self.es, self.esh, self.eps_sh, self.eps_ult, '-MPCurveParams', self.r1, self.r2, self.r3]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class DoddRestrepo(UniaxialMaterialBase):
    """
    The DoddRestrepo UniaxialMaterial Class
    
    This command is used to construct a Dodd-Restrepo steel material
    """
    op_type = 'Dodd_Restrepo'

    def __init__(self, osi, fy, fsu, esh, esu, youngs, eshi, fshi, omega_fac=1.0, conv=None):
        """
        Initial method for DoddRestrepo

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        fsu: float
            Ultimate tensile strength (uts)
        esh: float
            Tensile strain at initiation of strain hardening
        esu: float
            Tensile strain at the uts
        youngs: float
            Modulus of elasticity
        eshi: float
            Tensile strain for a point on strain hardening curve, recommended range of values for eshi: [ (esu +
            5*esh)/6, (esu + 3*esh)/4]
        fshi: float
            Tensile stress at point on strain hardening curve corresponding to eshi
        omega_fac: float, optional
            Roundedness factor for bauschinger curve in cycle reversals from the strain hardening curve. range: [0.75,
            1.15]. largest value tends to near a bilinear bauschinger curve. default = 1.0.
        conv: float, optional
            Strain conversion factor used for the natural strain, ``log(1 + e / conv)`` (default = 1.0, which is used
            when it is not given). Not documented in the OpenSees manual, but read by the parser as a 10th argument.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.DoddRestrepo(osi, fy=300.0, fsu=450.0, esh=0.008, esu=0.12, youngs=200000.0, eshi=0.0267, fshi=420.0, omega_fac=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fsu = float(fsu)
        self.esh = float(esh)
        self.esu = float(esu)
        self.youngs = float(youngs)
        self.eshi = float(eshi)
        self.fshi = float(fshi)
        self.omega_fac = float(omega_fac)
        if conv is None:
            self.conv = None
        else:
            self.conv = float(conv)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fsu, self.esh, self.esu, self.youngs, self.eshi, self.fshi, self.omega_fac]
        if self.conv is not None:
            self._parameters.append(self.conv)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class RambergOsgoodSteel(UniaxialMaterialBase):
    """
    The RambergOsgoodSteel UniaxialMaterial Class
    
    This command is used to construct a Ramberg-Osgood steel material object.
    """
    op_type = 'RambergOsgoodSteel'

    def __init__(self, osi, fy, e0, a, n):
        """
        Initial method for RambergOsgoodSteel

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        a: float
            "yield offset" and the commonly used value for a is 0.002
        n: float
            Parameters to control the transition from elastic to plastic branches. and controls the hardening of the
            material by increasing the "n" hardening ratio will be decreased. commonly used values for n are ~5 or greater.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.RambergOsgoodSteel(osi, fy=1.0, e0=1.0, a=1.0, n=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.a = float(a)
        self.n = float(n)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.a, self.n]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SteelMPF(UniaxialMaterialBase):
    """
    The SteelMPF UniaxialMaterial Class
    
    This command is used to construct a uniaxialMaterial SteelMPF (Kolozvari et al., 2015), which represents the
    well-known uniaxial constitutive nonlinear hysteretic material model for steel proposed by Menegotto and Pinto
    (1973), and extended by Filippou et al. (1983) to include isotropic strain hardening effects.
    """
    op_type = 'SteelMPF'

    def __init__(self, osi, fyp, fyn, e0, bp, bn, params, a1=0.0, a2=1.0, a3=0.0, a4=1.0):
        """
        Initial method for SteelMPF

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fyp: float
            Yield strength in tension (positive loading direction)
        fyn: float
            Yield strength in compression (negative loading direction)
        e0: float
            Initial tangent modulus
        bp: float
            Strain hardening ratio in tension (positive loading direction)
        bn: float
            Strain hardening ratio in compression (negative loading direction)
        params: list
            Parameters to control the transition from elastic to plastic branches. ``params=[r0,cr1,cr2]``. recommended
            values: ``r0=20``, ``cr1=0.925``, ``cr2=0.15`` or ``cr2=0.0015``
        a1: float, optional
            Isotropic hardening in compression parameter (optional, default = 0.0). shifts compression yield envelope by
            a proportion of compressive yield strength after a maximum plastic tensile strain of a2(fyp/e0)
        a2: float, optional
            Isotropic hardening in compression parameter (optional, default = 1.0).
        a3: float, optional
            Isotropic hardening in tension parameter (optional, default = 0.0). shifts tension yield envelope by a
            proportion of tensile yield strength after a maximum plastic compressive strain of a3(fyn/e0).
        a4: float, optional
            Isotropic hardening in tension parameter (optional, default = 1.0). see explanation of a3.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SteelMPF(osi, fyp=1.0, fyn=1.0, e0=1.0, bp=1.0, bn=1.0, params=[1.0, 1.0, 1.0], a1=0.0, a2=1.0, a3=0.0, a4=1.0)
        """
        self.osi = osi
        self.fyp = float(fyp)
        self.fyn = float(fyn)
        self.e0 = float(e0)
        self.bp = float(bp)
        self.bn = float(bn)
        self.params = params
        self.a1 = float(a1)
        self.a2 = float(a2)
        self.a3 = float(a3)
        self.a4 = float(a4)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fyp, self.fyn, self.e0, self.bp, self.bn, *self.params, self.a1, self.a2, self.a3, self.a4]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Steel01Thermal(UniaxialMaterialBase):
    """
    The Steel01Thermal UniaxialMaterial Class
    
    
    """
    op_type = 'Steel01Thermal'

    def __init__(self, osi, fy, e0, b, a1, a2, a3, a4):
        r"""
        Initial method for Steel01Thermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        a1: float
            Isotropic hardening parameter, increase of compression yield envelope as proportion of yield strength after
            a plastic strain of :math:`a_2*(f_y/e_0)` 
        a2: float
            Isotropic hardening parameter
        a3: float
            Isotropic hardening parameter, increase of tension yield envelope as proportion of yield strength after a
            plastic strain of :math:`a_4*(f_y/e_0)`. 
        a4: float
            Isotropic hardening parameter (see explanation

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Steel01Thermal(osi, fy=1.0, e0=1.0, b=1.0, a1=1.0, a2=1.0, a3=1.0, a4=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.a1 = float(a1)
        self.a2 = float(a2)
        self.a3 = float(a3)
        self.a4 = float(a4)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.b, self.a1, self.a2, self.a3, self.a4]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_fy(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'fy', value, ele, eles)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)

    def set_b(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'b', value, ele, eles)

    def set_a1(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a1', value, ele, eles)

    def set_a2(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a2', value, ele, eles)

    def set_a3(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a3', value, ele, eles)

    def set_a4(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'a4', value, ele, eles)


def _steel02_optional_args(params, a1, a2, a3, a4, sig_init=None):
    """
    Build the optional trailing arguments ``<R0 cR1 cR2 <a1 a2 a3 a4 <sigInit>>>`` used by the Steel02 family.

    The OpenSees parsers only accept 0, 3, 7 or 8 optional values, so each group requires the one before it.
    """
    a_vals = [a1, a2, a3, a4]
    n_a = len([a for a in a_vals if a is not None])
    if n_a not in (0, 4):
        raise ValueError('a1, a2, a3 and a4 must be given together')
    if params is not None and len(params) != 3:
        raise ValueError('params must contain three values: [r0, cr1, cr2]')
    if n_a == 4 and params is None:
        raise ValueError('params must be given when a1, a2, a3 and a4 are given')
    if sig_init is not None and n_a == 0:
        raise ValueError('a1, a2, a3 and a4 must be given when sig_init is given')
    out = []
    if params is not None:
        out += [float(x) for x in params]
    if n_a == 4:
        out += [float(a) for a in a_vals]
    if sig_init is not None:
        out.append(float(sig_init))
    return out


class ASDSteel1D(UniaxialMaterialBase):
    """
    The ASDSteel1D UniaxialMaterial Class

    This command is used to construct a uniaxial material that models the nonlinear response of reinforcing steel bars
    under monotonic and cyclic loading. It combines kinematic hardening plasticity, damage mechanics, buckling and a
    bond-slip mechanism, with an optional IMPL-EX integration scheme.
    """
    op_type = 'ASDSteel1D'

    def __init__(self, osi, e_mod, sy, su, eu, implex=False, implex_control=None, auto_regularization=False,
                 lch=None, r_buck=None, fracture=False, r_frac=None, slip=None, r_slip=None, k_alpha=None,
                 max_iter=None, tol_u=None, tol_r=None):
        """
        Initial method for ASDSteel1D

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Young's modulus
        sy: float
            Yield stress
        su: float
            Ultimate stress (must be larger than sy)
        eu: float
            Ultimate strain
        implex: bool, optional
            If True, the IMPL-EX integration is used (``-implex``), otherwise the standard implicit integration is used
        implex_control: list, optional
            ``[implex_error_tolerance, implex_time_reduction_limit]`` (``-implexControl``)
        auto_regularization: bool, optional
            If True, activates automatic regularization based on the characteristic length of the element
            (``-auto_regularization``)
        lch: float, optional
            Characteristic length, enables buckling (``-buckling``)
        r_buck: float, optional
            Section radius given with ``-buckling`` (only used if lch is given). If the radius is given in more than
            one place (buckling, fracture, slip) the values must be identical.
        fracture: bool, optional
            If True, activates fracture modelling (``-fracture``)
        r_frac: float, optional
            Section radius given with ``-fracture`` (only used if fracture is True)
        slip: obj, optional
            Uniaxial material object for the slip model, activates slip modelling (``-slip``)
        r_slip: float, optional
            Section radius given with ``-slip`` (only used if slip is given)
        k_alpha: float, optional
            Weight between the consistent elastoplastic tangent and the elastic modulus (``-K_alpha``, default=0.5)
        max_iter: float, optional
            Maximum number of iterations of the global Newton-Raphson loop used in the RVE (``-max_iter``, default=100)
        tol_u: float, optional
            Tolerance on the displacement increment convergence (``-tolU``, default=1e-6)
        tol_r: float, optional
            Tolerance on the residual force convergence (``-tolR``, default=1e-6)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ASDSteel1D(osi, e_mod=200000.0, sy=420.0, su=600.0, eu=0.06)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.sy = float(sy)
        self.su = float(su)
        self.eu = float(eu)
        self.implex = bool(implex)
        self.implex_control = implex_control
        self.auto_regularization = bool(auto_regularization)
        self.lch = None if lch is None else float(lch)
        self.r_buck = None if r_buck is None else float(r_buck)
        self.fracture = bool(fracture)
        self.r_frac = None if r_frac is None else float(r_frac)
        self.slip = slip
        self.r_slip = None if r_slip is None else float(r_slip)
        self.k_alpha = None if k_alpha is None else float(k_alpha)
        self.max_iter = None if max_iter is None else float(max_iter)
        self.tol_u = None if tol_u is None else float(tol_u)
        self.tol_r = None if tol_r is None else float(tol_r)
        if self.implex_control is not None and len(self.implex_control) != 2:
            raise ValueError('implex_control must contain two values: [error_tolerance, time_reduction_limit]')
        if self.r_buck is not None and self.lch is None:
            raise ValueError('lch must be given when r_buck is given')
        if self.r_frac is not None and not self.fracture:
            raise ValueError('fracture must be True when r_frac is given')
        if self.r_slip is not None and self.slip is None:
            raise ValueError('slip must be given when r_slip is given')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.sy, self.su, self.eu]
        if self.implex:
            self._parameters.append('-implex')
        if self.implex_control is not None:
            self._parameters += ['-implexControl', *[float(x) for x in self.implex_control]]
        if self.auto_regularization:
            self._parameters.append('-auto_regularization')
        if self.lch is not None:
            self._parameters += ['-buckling', self.lch]
            if self.r_buck is not None:
                self._parameters.append(self.r_buck)
        if self.fracture:
            self._parameters.append('-fracture')
            if self.r_frac is not None:
                self._parameters.append(self.r_frac)
        if self.slip is not None:
            self._parameters += ['-slip', self.slip.tag]
            if self.r_slip is not None:
                self._parameters.append(self.r_slip)
        if self.k_alpha is not None:
            self._parameters += ['-K_alpha', self.k_alpha]
        if self.max_iter is not None:
            self._parameters += ['-max_iter', self.max_iter]
        if self.tol_u is not None:
            self._parameters += ['-tolU', self.tol_u]
        if self.tol_r is not None:
            self._parameters += ['-tolR', self.tol_r]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Steel02Fatigue(UniaxialMaterialBase):
    """
    The Steel02Fatigue UniaxialMaterial Class

    This command is used to construct a uniaxial Giuffre-Menegotto-Pinto steel material object with isotropic strain
    hardening, wrapped with a Coffin-Manson fatigue model that removes the material when the damage index reaches one.
    """
    op_type = 'Steel02Fatigue'

    def __init__(self, osi, fy, e0, b, cd, cf, alpha, beta, min_strain, max_strain, params=None, a1=None, a2=None,
                 a3=None, a4=None, sig_init=None):
        """
        Initial method for Steel02Fatigue

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        cd: float
            Cyclic strength reduction constant
        cf: float
            Coffin-Manson constant C
        alpha: float
            Coffin-Manson constant alpha
        beta: float
            Fatigue constant beta
        min_strain: float
            Minimum strain (compression) of the fatigue model
        max_strain: float
            Maximum strain (tension) of the fatigue model
        params: list, optional
            Parameters to control the transition from elastic to plastic branches. ``params=[r0,cr1,cr2]``.
        a1: float, optional
            Isotropic hardening parameter (a1 to a4 must be given together, and require params)
        a2: float, optional
            Isotropic hardening parameter
        a3: float, optional
            Isotropic hardening parameter
        a4: float, optional
            Isotropic hardening parameter
        sig_init: float, optional
            Initial stress value (requires a1 to a4)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Steel02Fatigue(osi, fy=60.0, e0=29000.0, b=0.01, cd=0.35, cf=0.16, alpha=0.44, beta=0.44, min_strain=-0.1, max_strain=0.1)
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.cd = float(cd)
        self.cf = float(cf)
        self.alpha = float(alpha)
        self.beta = float(beta)
        self.min_strain = float(min_strain)
        self.max_strain = float(max_strain)
        self.params = params
        self.a1 = a1
        self.a2 = a2
        self.a3 = a3
        self.a4 = a4
        self.sig_init = sig_init
        opt_args = _steel02_optional_args(params, a1, a2, a3, a4, sig_init)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.b, self.cd, self.cf, self.alpha, self.beta,
                            self.min_strain, self.max_strain, *opt_args]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Steel02Thermal(UniaxialMaterialBase):
    """
    The Steel02Thermal UniaxialMaterial Class

    This command is used to construct a uniaxial Giuffre-Menegotto-Pinto steel material object with isotropic strain
    hardening and temperature-dependent properties.
    """
    op_type = 'Steel02Thermal'

    def __init__(self, osi, fy, e0, b, params=None, a1=None, a2=None, a3=None, a4=None, sig_init=None):
        """
        Initial method for Steel02Thermal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        params: list, optional
            Parameters to control the transition from elastic to plastic branches. ``params=[r0,cr1,cr2]``.
        a1: float, optional
            Isotropic hardening parameter (a1 to a4 must be given together, and require params)
        a2: float, optional
            Isotropic hardening parameter
        a3: float, optional
            Isotropic hardening parameter
        a4: float, optional
            Isotropic hardening parameter
        sig_init: float, optional
            Initial stress value (requires a1 to a4)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Steel02Thermal(osi, fy=300.0, e0=200000.0, b=0.01, params=[18.5, 0.925, 0.15])
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.params = params
        self.a1 = a1
        self.a2 = a2
        self.a3 = a3
        self.a4 = a4
        self.sig_init = sig_init
        opt_args = _steel02_optional_args(params, a1, a2, a3, a4, sig_init)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.b, *opt_args]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Steel03(UniaxialMaterialBase):
    """
    The Steel03 UniaxialMaterial Class

    This command is used to construct a uniaxial Giuffre-Menegotto-Pinto steel material object with kinematic and
    optional isotropic hardening.
    """
    op_type = 'Steel03'

    def __init__(self, osi, fy, e0, b, r, cr1, cr2, a1=None, a2=None, a3=None, a4=None):
        """
        Initial method for Steel03

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        r: float
            Parameter to control the transition from elastic to plastic branches (recommended: between 10 and 20)
        cr1: float
            Parameter to control the transition from elastic to plastic branches (recommended: 0.925)
        cr2: float
            Parameter to control the transition from elastic to plastic branches (recommended: 0.15)
        a1: float, optional
            Isotropic hardening parameter (a1 to a4 must be given together)
        a2: float, optional
            Isotropic hardening parameter
        a3: float, optional
            Isotropic hardening parameter
        a4: float, optional
            Isotropic hardening parameter

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Steel03(osi, fy=300.0, e0=200000.0, b=0.01, r=18.5, cr1=0.925, cr2=0.15)
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.r = float(r)
        self.cr1 = float(cr1)
        self.cr2 = float(cr2)
        a_vals = [a1, a2, a3, a4]
        n_a = len([a for a in a_vals if a is not None])
        if n_a not in (0, 4):
            raise ValueError('a1, a2, a3 and a4 must be given together')
        self.a1 = a1
        self.a2 = a2
        self.a3 = a3
        self.a4 = a4
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.b, self.r, self.cr1, self.cr2]
        if n_a == 4:
            self._parameters += [float(a) for a in a_vals]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Steel2(UniaxialMaterialBase):
    """
    The Steel2 UniaxialMaterial Class

    This command is used to construct a uniaxial Giuffre-Menegotto-Pinto steel material object with isotropic strain
    hardening (variant of Steel02).
    """
    op_type = 'Steel2'

    def __init__(self, osi, fy, e0, b, params=None, a1=None, a2=None, a3=None, a4=None, sig_init=None):
        """
        Initial method for Steel2

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        params: list, optional
            Parameters to control the transition from elastic to plastic branches. ``params=[r0,cr1,cr2]``.
        a1: float, optional
            Isotropic hardening parameter (a1 to a4 must be given together, and require params)
        a2: float, optional
            Isotropic hardening parameter
        a3: float, optional
            Isotropic hardening parameter
        a4: float, optional
            Isotropic hardening parameter
        sig_init: float, optional
            Initial stress value (requires a1 to a4)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Steel2(osi, fy=300.0, e0=200000.0, b=0.01, params=[18.5, 0.925, 0.15])
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.params = params
        self.a1 = a1
        self.a2 = a2
        self.a3 = a3
        self.a4 = a4
        self.sig_init = sig_init
        opt_args = _steel02_optional_args(params, a1, a2, a3, a4, sig_init)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.b, *opt_args]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Steel4(UniaxialMaterialBase):
    """
    The Steel4 UniaxialMaterial Class

    This command is used to construct a general uniaxial steel material with combined kinematic and isotropic
    hardening, an optional ultimate strength limit and optional non-symmetric behaviour in tension and compression.
    """
    op_type = 'Steel4'

    def __init__(self, osi, fy, e0, asym=False, kin=None, iso=None, ult=None, mem=None, init=None):
        """
        Initial method for Steel4

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength, the same in tension and compression
        e0: float
            Initial stiffness
        asym: bool, optional
            If True, the compression parameters follow the tension ones in kin, iso and ult (``-asym``)
        kin: list, optional
            Kinematic hardening (``-kin``): ``[bk, r0, r1, r2]``, followed by ``[bkc, r0c, r1c, r2c]`` if asym is True
        iso: list, optional
            Isotropic hardening (``-iso``): ``[bi, rhoi, bl, ri, lyp]``, followed by ``[bic, rhoic, blc, ric]`` if
            asym is True
        ult: list, optional
            Ultimate strength limit (``-ult``): ``[fu, ru]``, followed by ``[fuc, ruc]`` if asym is True
        mem: int, optional
            Expected number of half-cycles for the load history memory (``-mem``, default=50)
        init: float, optional
            Initial stress at zero strain (``-init``, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Steel4(osi, fy=60.0, e0=29000.0, kin=[0.01, 20.0, 0.9, 0.15])
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.asym = bool(asym)
        self.kin = kin
        self.iso = iso
        self.ult = ult
        self.mem = None if mem is None else int(mem)
        self.init = None if init is None else float(init)
        n_kin, n_iso, n_ult = (8, 9, 4) if self.asym else (4, 5, 2)
        for name, vals, n_exp in [('kin', kin, n_kin), ('iso', iso, n_iso), ('ult', ult, n_ult)]:
            if vals is not None and len(vals) != n_exp:
                raise ValueError('%s must contain %i values when asym=%s' % (name, n_exp, self.asym))
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0]
        if self.asym:
            self._parameters.append('-asym')
        if kin is not None:
            self._parameters += ['-kin', *[float(x) for x in kin]]
        if iso is not None:
            self._parameters += ['-iso', *[float(x) for x in iso]]
        if ult is not None:
            self._parameters += ['-ult', *[float(x) for x in ult]]
        if self.mem is not None:
            self._parameters += ['-mem', self.mem]
        if self.init is not None:
            self._parameters += ['-init', self.init]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SteelBRB(UniaxialMaterialBase):
    """
    The SteelBRB UniaxialMaterial Class

    This command is used to construct a uniaxial elastoplastic material for steel buckling restrained braces, with
    different hardening in tension and compression (Zona and Dall'Asta, 2012).
    """
    op_type = 'SteelBRB'

    def __init__(self, osi, e_mod, sigma_y0, sigma_y_t, alpha_t, beta_t, delta_t, sigma_y_c, alpha_c, beta_c,
                 delta_c, tol=None):
        """
        Initial method for SteelBRB

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Young's modulus
        sigma_y0: float
            Initial yield stress
        sigma_y_t: float
            Saturated yield stress in tension
        alpha_t: float
            Exponent of the yield function in tension
        beta_t: float
            Kinematic hardening parameter in tension
        delta_t: float
            Isotropic hardening saturation rate in tension
        sigma_y_c: float
            Saturated yield stress in compression
        alpha_c: float
            Exponent of the yield function in compression
        beta_c: float
            Kinematic hardening parameter in compression
        delta_c: float
            Isotropic hardening saturation rate in compression
        tol: float, optional
            Tolerance of the Newton iteration for the plastic strain increment (default=1e-14)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SteelBRB(osi, e_mod=200000.0, sigma_y0=250.0, sigma_y_t=320.0, alpha_t=2.0, beta_t=0.01, delta_t=0.1, sigma_y_c=350.0, alpha_c=2.0, beta_c=0.01, delta_c=0.1)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.sigma_y0 = float(sigma_y0)
        self.sigma_y_t = float(sigma_y_t)
        self.alpha_t = float(alpha_t)
        self.beta_t = float(beta_t)
        self.delta_t = float(delta_t)
        self.sigma_y_c = float(sigma_y_c)
        self.alpha_c = float(alpha_c)
        self.beta_c = float(beta_c)
        self.delta_c = float(delta_c)
        self.tol = None if tol is None else float(tol)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.sigma_y0, self.sigma_y_t, self.alpha_t,
                            self.beta_t, self.delta_t, self.sigma_y_c, self.alpha_c, self.beta_c, self.delta_c]
        if self.tol is not None:
            self._parameters.append(self.tol)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SteelDRC(UniaxialMaterialBase):
    """
    The SteelDRC UniaxialMaterial Class

    This command is used to construct a uniaxial steel material for reinforcing bars based on the Dodd-Restrepo model,
    defined in natural (true) stress and strain coordinates, with optional viscous damper contribution.
    """
    op_type = 'SteelDRC'

    def __init__(self, osi, es, fy, eu, fu, esh, psh=None, sh_point=None, omega_fac=None, fract_strain=None,
                 bausch=None, stiff_output=None, viscous_damper=None, dfu=None):
        """
        Initial method for SteelDRC

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        es: float
            Young's modulus
        fy: float
            Yield strength
        eu: float
            Engineering strain at the ultimate strength
        fu: float
            Ultimate strength
        esh: float
            Engineering strain at the onset of strain hardening
        psh: float, optional
            Exponent of the strain hardening branch of the backbone (``-Psh``, default=3.0)
        sh_point: list, optional
            ``[esh1, fsh1]``, point on the strain hardening curve used to define the hardening branch (``-shPoint``).
            Used instead of psh if both values are non-zero.
        omega_fac: float, optional
            Factor controlling the area under the curve of the Bauschinger effect (``-omegaFac``, default=1.0)
        fract_strain: float, optional
            Engineering fracture strain after the uniform strain in tension (``-fractStrain``, default=-1, which gives
            no drop in stress capacity)
        bausch: int, optional
            Function used to generate the Bauschinger effect (``-bausch``, default=1, cubic Bezier curve)
        stiff_output: int, optional
            Type of stiffness returned by the material (``-stiffOutput``, default=0)
        viscous_damper: list, optional
            ``[c_visc, alpha]``, properties of the viscous damper contribution to the stress (``-viscousDamper``,
            default=[0.0, 1.0])
        dfu: float, optional
            Length of the unloading branch in terms of the yield strength (``-Dfu``, default=1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SteelDRC(osi, es=200000.0, fy=450.0, eu=0.1, fu=650.0, esh=0.01)
        """
        self.osi = osi
        self.es = float(es)
        self.fy = float(fy)
        self.eu = float(eu)
        self.fu = float(fu)
        self.esh = float(esh)
        self.psh = None if psh is None else float(psh)
        self.sh_point = sh_point
        self.omega_fac = None if omega_fac is None else float(omega_fac)
        self.fract_strain = None if fract_strain is None else float(fract_strain)
        self.bausch = None if bausch is None else int(bausch)
        self.stiff_output = None if stiff_output is None else int(stiff_output)
        self.viscous_damper = viscous_damper
        self.dfu = None if dfu is None else float(dfu)
        if sh_point is not None and len(sh_point) != 2:
            raise ValueError('sh_point must contain two values: [esh1, fsh1]')
        if viscous_damper is not None and len(viscous_damper) != 2:
            raise ValueError('viscous_damper must contain two values: [c_visc, alpha]')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.es, self.fy, self.eu, self.fu, self.esh]
        if self.psh is not None:
            self._parameters += ['-Psh', self.psh]
        if sh_point is not None:
            self._parameters += ['-shPoint', *[float(x) for x in sh_point]]
        if self.omega_fac is not None:
            self._parameters += ['-omegaFac', self.omega_fac]
        if self.fract_strain is not None:
            self._parameters += ['-fractStrain', self.fract_strain]
        if self.bausch is not None:
            self._parameters += ['-bausch', self.bausch]
        if self.stiff_output is not None:
            self._parameters += ['-stiffOutput', self.stiff_output]
        if viscous_damper is not None:
            self._parameters += ['-viscousDamper', *[float(x) for x in viscous_damper]]
        if self.dfu is not None:
            self._parameters += ['-Dfu', self.dfu]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SteelFractureDI(UniaxialMaterialBase):
    """
    The SteelFractureDI UniaxialMaterial Class

    This command is used to construct a uniaxial Giuffre-Menegotto-Pinto steel material object similar to Steel02 but
    equipped with a real-time stress-based fracture criterion (damage index) and a post-fracture constitutive law.
    """
    op_type = 'SteelFractureDI'

    def __init__(self, osi, fy, fyc, e0, b, params, a1, a2, a3, a4, sig_cr, beta, sig_min, fi_lim):
        """
        Initial method for SteelFractureDI

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Tension yield strength
        fyc: float
            Compression yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        params: list
            Parameters to control the transition from elastic to plastic branches. ``params=[r0,cr1,cr2]``.
        a1: float
            Isotropic hardening parameter (see Steel02, typical value 0.0)
        a2: float
            Isotropic hardening parameter (typical value 1.0)
        a3: float
            Isotropic hardening parameter (typical value 0.0)
        a4: float
            Isotropic hardening parameter (typical value 1.0)
        sig_cr: float
            Critical stress for the fracture criterion
        beta: float
            Asymmetry factor for the fracture criterion (0 ignores any reduction in the fracture index from
            compressive excursions, 1 gives the maximum reduction)
        sig_min: float
            Minimum stress to accumulate damage in the fracture index calculation
        fi_lim: float
            Limit of the fracture index to trigger fracture

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SteelFractureDI(osi, fy=60.0, fyc=60.0, e0=30000.0, b=0.02, params=[20.0, 0.925, 0.15], a1=0.08, a2=1.0, a3=0.08, a4=1.0, sig_cr=120.0, beta=0.8, sig_min=20.0, fi_lim=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.fyc = float(fyc)
        self.e0 = float(e0)
        self.b = float(b)
        self.params = params
        self.a1 = float(a1)
        self.a2 = float(a2)
        self.a3 = float(a3)
        self.a4 = float(a4)
        self.sig_cr = float(sig_cr)
        self.beta = float(beta)
        self.sig_min = float(sig_min)
        self.fi_lim = float(fi_lim)
        if len(params) != 3:
            raise ValueError('params must contain three values: [r0, cr1, cr2]')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.fyc, self.e0, self.b, *self.params, self.a1,
                            self.a2, self.a3, self.a4, self.sig_cr, self.beta, self.sig_min, self.fi_lim]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SteelMP(UniaxialMaterialBase):
    """
    The SteelMP UniaxialMaterial Class

    This command is used to construct a uniaxial Menegotto-Pinto steel material object with kinematic and isotropic
    hardening.
    """
    op_type = 'SteelMP'

    def __init__(self, osi, fy, e0, b, params=None, a1=None, a2=None):
        """
        Initial method for SteelMP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength
        e0: float
            Initial elastic tangent
        b: float
            Strain-hardening ratio (ratio between post-yield tangent and initial elastic tangent)
        params: list, optional
            Parameters to control the transition from elastic to plastic branches. ``params=[r0,cr1,cr2]`` (the
            OpenSees defaults are 20.0, 18.5 and 0.15). Must be given together with a1 and a2.
        a1: float, optional
            Isotropic hardening parameter (OpenSees default is 0.0). Must be given together with params and a2.
        a2: float, optional
            Isotropic hardening parameter (OpenSees default is 0.0). Must be given together with params and a1.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SteelMP(osi, fy=300.0, e0=200000.0, b=0.01, params=[20.0, 18.5, 0.15], a1=0.0, a2=0.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.b = float(b)
        self.params = params
        self.a1 = None if a1 is None else float(a1)
        self.a2 = None if a2 is None else float(a2)
        given = [params is not None, a1 is not None, a2 is not None]
        if any(given) and not all(given):
            raise ValueError('params, a1 and a2 must be given together')
        if params is not None and len(params) != 3:
            raise ValueError('params must contain three values: [r0, cr1, cr2]')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.b]
        if params is not None:
            self._parameters += [float(x) for x in params] + [self.a1, self.a2]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SteelZ01(UniaxialMaterialBase):
    """
    The SteelZ01 UniaxialMaterial Class

    This command is used to construct a uniaxial material for steel reinforcement embedded in concrete (smeared steel
    bar in a reinforced concrete panel), see Unified Theory of Concrete Structures by Hsu and Mo.
    """
    op_type = 'SteelZ01'

    def __init__(self, osi, fy, e0, fpc, rou, ac=None, rc=None):
        """
        Initial method for SteelZ01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength of the bare bar
        e0: float
            Initial elastic tangent
        fpc: float
            Concrete compressive strength (sign is ignored)
        rou: float
            Reinforcement ratio
        ac: float, optional
            Parameter of the unloading curve (must be given together with rc)
        rc: float, optional
            Parameter of the unloading curve (must be given together with ac)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.02)
        """
        self.osi = osi
        self.fy = float(fy)
        self.e0 = float(e0)
        self.fpc = float(fpc)
        self.rou = float(rou)
        if (ac is None) != (rc is None):
            raise ValueError('ac and rc must be given together')
        self.ac = None if ac is None else float(ac)
        self.rc = None if rc is None else float(rc)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.e0, self.fpc, self.rou]
        if self.ac is not None:
            self._parameters += [self.ac, self.rc]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class UVCuniaxial(UniaxialMaterialBase):
    """
    The UVCuniaxial UniaxialMaterial Class

    This command is used to construct an Updated Voce-Chaboche (UVC) material, which combines the Voce isotropic
    hardening law with the Chaboche nonlinear kinematic hardening law (up to 8 backstresses).
    """
    op_type = 'UVCuniaxial'

    def __init__(self, osi, e_mod, fy, q_inf, b, d_inf, a, c_k, gamma_k):
        """
        Initial method for UVCuniaxial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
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
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.UVCuniaxial(osi, e_mod=191020.0, fy=373.72, q_inf=141.47, b=15.20, d_inf=135.95, a=211.16, c_k=[25621.0, 942.18], gamma_k=[235.12, 3.16])
        """
        self.osi = osi
        self.e_mod = float(e_mod)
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
        self._parameters = [self.op_type, self._tag, self.e_mod, self.fy, self.q_inf, self.b, self.d_inf, self.a,
                            len(self.c_k)]
        for c, gamma in zip(self.c_k, self.gamma_k):
            self._parameters += [c, gamma]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class UniaxialJ2Plasticity(UniaxialMaterialBase):
    """
    The UniaxialJ2Plasticity UniaxialMaterial Class

    This command is used to construct a uniaxial material with J2 plasticity, combined linear kinematic and isotropic
    hardening.
    """
    op_type = 'UniaxialJ2Plasticity'

    def __init__(self, osi, e_mod, sigma_y, h_kin, h_iso):
        """
        Initial method for UniaxialJ2Plasticity

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus
        sigma_y: float
            Yield stress
        h_kin: float
            Kinematic hardening modulus
        h_iso: float
            Isotropic hardening modulus (documented as optional, but the OpenSees parser requires it)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.UniaxialJ2Plasticity(osi, e_mod=200000.0, sigma_y=300.0, h_kin=2000.0, h_iso=1000.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.sigma_y = float(sigma_y)
        self.h_kin = float(h_kin)
        self.h_iso = float(h_iso)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.sigma_y, self.h_kin, self.h_iso]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class DuctileFracture(UniaxialMaterialBase):
    """
    The DuctileFracture UniaxialMaterial Class

    This command is used to construct a uniaxial material wrapper that simulates reinforcement steel fracture under
    monotonic and cyclic loads using the Reinforcement Ductile Fracture Model (Zhong and Deierlein).
    """
    op_type = 'DuctileFracture'

    def __init__(self, osi, other, c_mono, c_cycl, c_symm, e_s=None, esu=None, k1=None, k2=None, db=None, b1=None,
                 b2=None, fi_max=None, c_dete=None, min_strain=None, max_strain=None):
        """
        Initial method for DuctileFracture

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the base material (describing the constitutive model) wrapped by DuctileFracture
        c_mono: float
            Void-growth coefficient (``-c_mono``)
        c_cycl: float
            Cyclic deterioration coefficient (``-c_cycl``)
        c_symm: float
            Symmetry coefficient (``-c_symm``)
        e_s: float, optional
            Initial elastic tangent (``-E_s``, default=29000.0)
        esu: float, optional
            Uniform strain of the reinforcement (``-esu``)
        k1: float, optional
            Necking Amplification Model strain coefficient (``-k1``, default=1.0)
        k2: float, optional
            Necking Amplification Model stress coefficient (``-k2``, default=0.0)
        db: float, optional
            Bar diameter, only used when considering bar buckling (``-db``)
        b1: float, optional
            Buckling Adjustment Model amplitude coefficient (``-b1``, default=0.0)
        b2: float, optional
            Buckling Adjustment Model strain coefficient (``-b2``, default=1000.0)
        fi_max: float, optional
            Fracture Index at bar fracture, between 0 and 10 (``-FImax``, default=1.0)
        c_dete: float, optional
            Deterioration coefficient (``-c_dete``, default=0.0)
        min_strain: float, optional
            Minimum strain (``-minStrain``)
        max_strain: float, optional
            Maximum strain (``-maxStrain``)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Steel02(osi, fy=64.7, e0=30944.0, b=0.012, params=[18, 0.925, 0.15])
        >>> o3.uniaxial_material.DuctileFracture(osi, other=other, c_mono=1.255, c_cycl=1.383, c_symm=1.05, e_s=30944.0, esu=0.10, k1=11.30, k2=4.49, db=0.63, b1=0.04, b2=0.02)
        """
        self.osi = osi
        self.other = other
        self.c_mono = float(c_mono)
        self.c_cycl = float(c_cycl)
        self.c_symm = float(c_symm)
        self.e_s = None if e_s is None else float(e_s)
        self.esu = None if esu is None else float(esu)
        self.k1 = None if k1 is None else float(k1)
        self.k2 = None if k2 is None else float(k2)
        self.db = None if db is None else float(db)
        self.b1 = None if b1 is None else float(b1)
        self.b2 = None if b2 is None else float(b2)
        self.fi_max = None if fi_max is None else float(fi_max)
        self.c_dete = None if c_dete is None else float(c_dete)
        self.min_strain = None if min_strain is None else float(min_strain)
        self.max_strain = None if max_strain is None else float(max_strain)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, '-c_mono', self.c_mono, '-c_cycl', self.c_cycl,
                            '-c_symm', self.c_symm]
        optionals = [('-E_s', self.e_s), ('-esu', self.esu), ('-k1', self.k1), ('-k2', self.k2), ('-db', self.db),
                     ('-b1', self.b1), ('-b2', self.b2), ('-FImax', self.fi_max), ('-c_dete', self.c_dete),
                     ('-minStrain', self.min_strain), ('-maxStrain', self.max_strain)]
        for flag, value in optionals:
            if value is not None:
                self._parameters += [flag, value]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SimpleFracture(UniaxialMaterialBase):
    """
    The SimpleFracture UniaxialMaterial Class

    This command is used to construct a uniaxial material wrapper that imposes tensile fracture on the wrapped material:
    after the strain exceeds a specified maximum tensile strain, the wrapper provides compressive stress based on an
    estimate of the elastic strain.
    """
    op_type = 'SimpleFracture'

    def __init__(self, osi, other, max_strain):
        """
        Initial method for SimpleFracture

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the wrapped material
        max_strain: float
            Maximum tensile strain (fracture strain)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Hardening(osi, e_mod=3.0, sigma_y=1.0, h_iso=0.0, h_kin=0.1)
        >>> o3.uniaxial_material.SimpleFracture(osi, other=other, max_strain=0.8)
        """
        self.osi = osi
        self.other = other
        self.max_strain = float(max_strain)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.max_strain]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TendonL01(UniaxialMaterialBase):
    """
    The TendonL01 UniaxialMaterial Class

    This command is used to construct a uniaxial material for prestressing tendons embedded in concrete (smeared
    tendon in a reinforced concrete panel), see Unified Theory of Concrete Structures by Hsu and Mo.
    """
    op_type = 'TendonL01'

    def __init__(self, osi, fpy, e_ps, fpu, rou, epsp, ac=None, rc=None):
        """
        Initial method for TendonL01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fpy: float
            Yield strength of the bare tendon
        e_ps: float
            Elastic modulus of the tendon
        fpu: float
            Ultimate strength of the tendon
        rou: float
            Reinforcement ratio
        epsp: float
            Initial prestrain of the tendon
        ac: float, optional
            Parameter of the unloading curve (must be given together with rc)
        rc: float, optional
            Parameter of the unloading curve (must be given together with ac)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.01, epsp=0.005)
        """
        self.osi = osi
        self.fpy = float(fpy)
        self.e_ps = float(e_ps)
        self.fpu = float(fpu)
        self.rou = float(rou)
        self.epsp = float(epsp)
        if (ac is None) != (rc is None):
            raise ValueError('ac and rc must be given together')
        self.ac = None if ac is None else float(ac)
        self.rc = None if rc is None else float(rc)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fpy, self.e_ps, self.fpu, self.rou, self.epsp]
        if self.ac is not None:
            self._parameters += [self.ac, self.rc]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ASDSMA3K(UniaxialMaterialBase):
    """
    The ASDSMA3K UniaxialMaterial Class

    This command is used to construct a uniaxial shape memory alloy (superelastic, flag-shaped) material with three
    stiffness branches (ASD_SMA_3K, by Luca Aceto and ASDEA Software Technology).
    """
    op_type = 'ASD_SMA_3K'

    def __init__(self, osi, k1, k2, k3, sig_f, beta):
        """
        Initial method for ASDSMA3K

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k1: float
            Initial (elastic) stiffness
        k2: float
            Stiffness of the second branch (after activation)
        k3: float
            Stiffness of the third branch
        sig_f: float
            Activation force (stress) of the phase transformation
        beta: float
            Self-centering parameter (0 to 1)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ASDSMA3K(osi, k1=1000.0, k2=100.0, k3=500.0, sig_f=100.0, beta=0.5)
        """
        self.osi = osi
        self.k1 = float(k1)
        self.k2 = float(k2)
        self.k3 = float(k3)
        self.sig_f = float(sig_f)
        self.beta = float(beta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k1, self.k2, self.k3, self.sig_f, self.beta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SMA(UniaxialMaterialBase):
    """
    The SMA UniaxialMaterial Class

    This command is used to construct a uniaxial shape memory alloy material (Auricchio and Sacco model) with
    superelastic behaviour.
    """
    op_type = 'SMA'

    def __init__(self, osi, e_mod, eps_l, sig_am_s, sig_am_f, sig_ma_s, sig_ma_f):
        """
        Initial method for SMA

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Young's modulus
        eps_l: float
            Maximum transformation strain
        sig_am_s: float
            Starting stress of the forward transformation (austenite to martensite)
        sig_am_f: float
            Finishing stress of the forward transformation (austenite to martensite)
        sig_ma_s: float
            Starting stress of the reverse transformation (martensite to austenite)
        sig_ma_f: float
            Finishing stress of the reverse transformation (martensite to austenite)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SMA(osi, e_mod=60000.0, eps_l=0.06, sig_am_s=400.0, sig_am_f=500.0, sig_ma_s=300.0, sig_ma_f=200.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.eps_l = float(eps_l)
        self.sig_am_s = float(sig_am_s)
        self.sig_am_f = float(sig_am_f)
        self.sig_ma_s = float(sig_ma_s)
        self.sig_ma_f = float(sig_ma_f)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.eps_l, self.sig_am_s, self.sig_am_f,
                            self.sig_ma_s, self.sig_ma_f]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Cable(UniaxialMaterialBase):
    """
    The Cable UniaxialMaterial Class

    This command is used to construct a uniaxial elastic material for a cable (catenary action, sag effect) with
    prestress, for use in a truss element.
    """
    op_type = 'Cable'

    def __init__(self, osi, prestress, e_mod, eff_unit_weight, l_element):
        """
        Initial method for Cable

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        prestress: float
            Prestress stress in the cable
        e_mod: float
            Elastic modulus
        eff_unit_weight: float
            Effective unit weight of the cable (weight per unit volume)
        l_element: float
            Projected length of the cable element onto the horizontal plane

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Cable(osi, prestress=500000.0, e_mod=195000000.0, eff_unit_weight=78.5, l_element=10.0)
        """
        self.osi = osi
        self.prestress = float(prestress)
        self.e_mod = float(e_mod)
        self.eff_unit_weight = float(eff_unit_weight)
        self.l_element = float(l_element)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.prestress, self.e_mod, self.eff_unit_weight, self.l_element]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Pipe(UniaxialMaterialBase):
    """
    The Pipe UniaxialMaterial Class

    This command is used to construct a temperature-dependent elastic material for the Pipe and CurvedPipe elements. It
    is used only by the pipe elements, which take the elastic modulus, Poisson's ratio and thermal expansion
    coefficient from it.
    """
    op_type = 'Pipe'

    def __init__(self, osi, points):
        """
        Initial method for Pipe

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        points: list
            List of temperature points, each ``[T, E, xnu, alp_t]``: temperature, Young's modulus (> 0), Poisson's ratio
            (> 0) and thermal expansion coefficient (> 0). The temperatures must be in ascending order.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Pipe(osi, points=[[20.0, 200000.0, 0.3, 1.2e-5], [200.0, 190000.0, 0.3, 1.3e-5]])
        """
        self.osi = osi
        self.points = [[float(x) for x in pt] for pt in points]
        if len(self.points) < 1:
            raise ValueError('points must contain at least one temperature point')
        for pt in self.points:
            if len(pt) != 4:
                raise ValueError('each point must contain four values: [T, E, xnu, alp_t]')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, len(self.points)]
        for pt in self.points:
            self._parameters += pt
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)
