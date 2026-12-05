from o3seespy.command.uniaxial_material.base_material import UniaxialMaterialBase


class Maxwell(UniaxialMaterialBase):
    """
    The Maxwell UniaxialMaterial Class

    Maxwell model (linear spring in series with a nonlinear dashpot), after D. Lignos, McGill University. The
    material needs the analysis time step (dt) to be set when it is used in an analysis.
    """
    op_type = 'Maxwell'

    def __init__(self, osi, k, c, alpha, length, return_d=False):
        """
        Initial method for Maxwell

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k: float
            Elastic stiffness of the spring
        c: float
            Damping coefficient
        alpha: float
            Velocity exponent (a negative value is reset to 1.0 by OpenSees)
        length: float
            Length of the damper (L)
        return_d: bool, optional
            If True, the material returns the displacement (flag -returnD)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Maxwell(osi, k=1000.0, c=50.0, alpha=0.3, length=1.0, return_d=False)
        """
        self.osi = osi
        self.k = float(k)
        self.c = float(c)
        self.alpha = float(alpha)
        self.length = float(length)
        self.return_d = bool(return_d)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k, self.c, self.alpha, self.length]
        if self.return_d:
            self._parameters.append('-returnD')
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Damper(UniaxialMaterialBase):
    """
    The Damper UniaxialMaterial Class

    Damper material: a wrapper that makes another uniaxial material depend on strain rate (the wrapped material is
    evaluated with the strain rate as well as the strain). The wrapped material is a uniaxial material
    (OPS_getUniaxialMaterial).
    """
    op_type = 'Damper'

    def __init__(self, osi, other):
        """
        Initial method for Damper

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the wrapped uniaxial material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Elastic(osi, e_mod=1000.0, eta=0.1)
        >>> o3.uniaxial_material.Damper(osi, other=other)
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


class CoulombDamper(UniaxialMaterialBase):
    """
    The CoulombDamper UniaxialMaterial Class

    CoulombDamper material: elastic stiffness plus a friction force that opposes the strain rate.
    """
    op_type = 'CoulombDamper'

    def __init__(self, osi, tangent, friction_force, tol=None, num_flipped=None, reduce_fc=False, damp_out_tangent=None):
        """
        Initial method for CoulombDamper

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        tangent: float
            Tangent stiffness for strain
        friction_force: float
            Friction force opposing the strain rate
        tol: float, optional
            Tolerance to check if the strain rate is small (default 1e-6)
        num_flipped: int, optional
            Number of times the strain rate is flipped before adjusting the friction force (default 2)
        reduce_fc: bool, optional
            If True, reduce the friction force if the strain rate is flipped several times (flag -reduceFc)
        damp_out_tangent: float, optional
            Constant damping tangent used if the strain rate is flipped several times (a positive value takes precedence over reduce_fc)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.CoulombDamper(osi, tangent=1000.0, friction_force=50.0, tol=1e-6, num_flipped=2, reduce_fc=False, damp_out_tangent=10.0)
        """
        self.osi = osi
        self.tangent = float(tangent)
        self.friction_force = float(friction_force)
        self.tol = None if tol is None else float(tol)
        self.num_flipped = None if num_flipped is None else int(num_flipped)
        self.reduce_fc = bool(reduce_fc)
        self.damp_out_tangent = None if damp_out_tangent is None else float(damp_out_tangent)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.tangent, self.friction_force]
        if self.tol is not None:
            self._parameters += ['-tol', self.tol]
        if self.num_flipped is not None:
            self._parameters += ['-numFlipped', self.num_flipped]
        if self.reduce_fc:
            self._parameters.append('-reduceFc')
        if self.damp_out_tangent is not None:
            self._parameters += ['-dampOutTangent', self.damp_out_tangent]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ViscoelasticGap(UniaxialMaterialBase):
    """
    The ViscoelasticGap UniaxialMaterial Class

    ViscoelasticGap material: compression-only gap material with a linear spring and a viscous damper in parallel,
    so the gap must be negative. Due to the viscous component a small tensile force is present at the end of an
    impact. Written by P. J. Hughes, UC San Diego.
    """
    op_type = 'ViscoelasticGap'

    def __init__(self, osi, k, c, gap):
        """
        Initial method for ViscoelasticGap

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k: float
            Stiffness
        c: float
            Damping coefficient
        gap: float
            Initial gap (negative)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ViscoelasticGap(osi, k=1.0e5, c=100.0, gap=-0.01)
        """
        self.osi = osi
        self.k = float(k)
        self.c = float(c)
        self.gap = float(gap)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k, self.c, self.gap]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class HookGap(UniaxialMaterialBase):
    """
    The HookGap UniaxialMaterial Class

    HookGap material: elastic hook that only carries force once the gap is closed.
    """
    op_type = 'HookGap'

    def __init__(self, osi, e_mod, gap, gap_pos=None):
        """
        Initial method for HookGap

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Elastic modulus (stiffness)
        gap: float
            If gap_pos is None, the gap magnitude used on both sides (OpenSees mirrors it for the negative side); otherwise the gap on the negative side (OpenSees forces it to be negative)
        gap_pos: float, optional
            Gap on the positive side

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.HookGap(osi, e_mod=1.0e5, gap=-0.01, gap_pos=0.02)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.gap = float(gap)
        self.gap_pos = None if gap_pos is None else float(gap_pos)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.gap]
        if self.gap_pos is not None:
            self._parameters.append(self.gap_pos)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class JankowskiImpact(UniaxialMaterialBase):
    """
    The JankowskiImpact UniaxialMaterial Class

    JankowskiImpact material: compression-only nonlinear viscoelastic (Hertz) impact material with damping only
    during the approach phase, so the gap must be negative. Written by P. J. Hughes, UC San Diego.
    """
    op_type = 'JankowskiImpact'

    def __init__(self, osi, kh, xi, m_eff, gap, n=None):
        """
        Initial method for JankowskiImpact

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        kh: float
            Nonlinear Hertz contact stiffness
        xi: float
            Impact damping ratio
        m_eff: float
            Effective mass
        gap: float
            Initial gap (negative)
        n: float, optional
            Indentation exponent (OpenSees default 1.5)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.JankowskiImpact(osi, kh=1.0e6, xi=0.3, m_eff=10.0, gap=-0.01, n=1.5)
        """
        self.osi = osi
        self.kh = float(kh)
        self.xi = float(xi)
        self.m_eff = float(m_eff)
        self.gap = float(gap)
        self.n = None if n is None else float(n)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.kh, self.xi, self.m_eff, self.gap]
        if self.n is not None:
            self._parameters.append(self.n)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class HertzDamp(UniaxialMaterialBase):
    """
    The HertzDamp UniaxialMaterial Class

    HertzDamp material: compression-only Hertz contact material with nonlinear damping, so the gap must be negative.
    Written by P. J. Hughes, UC San Diego.
    """
    op_type = 'Hertzdamp'

    def __init__(self, osi, kh, xi_norm, gap, n=None):
        """
        Initial method for HertzDamp

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        kh: float
            Nonlinear Hertz contact stiffness
        xi_norm: float
            Normalised impact damping ratio
        gap: float
            Initial gap (negative)
        n: float, optional
            Indentation exponent (OpenSees default 1.5)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.HertzDamp(osi, kh=1.0e6, xi_norm=0.5, gap=-0.01, n=1.5)
        """
        self.osi = osi
        self.kh = float(kh)
        self.xi_norm = float(xi_norm)
        self.gap = float(gap)
        self.n = None if n is None else float(n)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.kh, self.xi_norm, self.gap]
        if self.n is not None:
            self._parameters.append(self.n)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class KikuchiAikenHDR(UniaxialMaterialBase):
    """
    The KikuchiAikenHDR UniaxialMaterial Class

    KikuchiAikenHDR material: nonlinear hysteretic curves of high-damping rubber bearings (Kikuchi and Aiken model).
    SI units (m, m^2) are used internally.
    """
    op_type = 'KikuchiAikenHDR'

    def __init__(self, osi, tp, ar, hr, co_ghu=None, co_mss=None):
        """
        Initial method for KikuchiAikenHDR

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        tp: str
            Rubber type: "X0.6", "X0.6-0MPa", "X0.4", "X0.4-0MPa", "X0.3", "X0.3-0MPa" (or 1 to 6 respectively), valid to 400% shear strain
        ar: float
            Area of the rubber (m^2)
        hr: float
            Total thickness of the rubber (m)
        co_ghu: list, optional
            Correction coefficients [cg, ch, cu] for the equivalent shear modulus, the equivalent viscous damping ratio and the ratio of shear force at zero displacement (default 1.0, zero is reset to 1.0)
        co_mss: list, optional
            Reduction rates [rs, rf] for stiffness and force when used in a multipleShearSpring element (default 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.KikuchiAikenHDR(osi, tp='X0.6', ar=0.36, hr=0.1, co_ghu=[1.0, 1.0, 1.0], co_mss=[0.25, 0.1989])
        """
        self.osi = osi
        self.tp = str(tp)
        self.ar = float(ar)
        self.hr = float(hr)
        self.co_ghu = None if co_ghu is None else [float(x) for x in co_ghu]
        self.co_mss = None if co_mss is None else [float(x) for x in co_mss]
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.tp, self.ar, self.hr]
        if self.co_ghu is not None:
            self._parameters += ['-coGHU', *self.co_ghu]
        if self.co_mss is not None:
            self._parameters += ['-coMSS', *self.co_mss]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class KikuchiAikenLRB(UniaxialMaterialBase):
    """
    The KikuchiAikenLRB UniaxialMaterial Class

    KikuchiAikenLRB material: nonlinear hysteretic curves of lead-rubber bearings (Kikuchi and Aiken model). SI
    units (m, m^2, N/m^2) are used internally.
    """
    op_type = 'KikuchiAikenLRB'

    def __init__(self, osi, otype, ar, hr, gr, ap, tp, alph, beta, temp=None, co_kq=None, co_mss=None):
        """
        Initial method for KikuchiAikenLRB

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        otype: int
            Rubber type: 1 = lead-rubber bearing, valid up to 400% shear strain
        ar: float
            Area of the rubber (m^2)
        hr: float
            Total thickness of the rubber (m)
        gr: float
            Shear modulus of the rubber (N/m^2)
        ap: float
            Area of the lead plug (m^2)
        tp: float
            Yield stress of the lead plug (N/m^2)
        alph: float
            Shear modulus of the lead plug (N/m^2)
        beta: float
            Ratio of the initial stiffness to the yield stiffness
        temp: float, optional
            Temperature in degrees C (OpenSees default 15)
        co_kq: list, optional
            Reduction rates [rk, rq] for the yield stiffness and the force at zero displacement (default 1.0)
        co_mss: list, optional
            Reduction rates [rs, rf] for stiffness and force when used in a multipleShearSpring element (default 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.KikuchiAikenLRB(osi, otype=1, ar=0.5, hr=0.2, gr=0.39e6, ap=0.0314, tp=8.33e6, alph=0.588e6, beta=13.0, temp=15.0)
        """
        self.osi = osi
        self.otype = int(otype)
        self.ar = float(ar)
        self.hr = float(hr)
        self.gr = float(gr)
        self.ap = float(ap)
        self.tp = float(tp)
        self.alph = float(alph)
        self.beta = float(beta)
        self.temp = None if temp is None else float(temp)
        self.co_kq = None if co_kq is None else [float(x) for x in co_kq]
        self.co_mss = None if co_mss is None else [float(x) for x in co_mss]
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.otype, self.ar, self.hr, self.gr, self.ap, self.tp, self.alph,
                            self.beta]
        if self.temp is not None:
            self._parameters += ['-T', self.temp]
        if self.co_kq is not None:
            self._parameters += ['-coKQ', *self.co_kq]
        if self.co_mss is not None:
            self._parameters += ['-coMSS', *self.co_mss]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class DowelType(UniaxialMaterialBase):
    """
    The DowelType UniaxialMaterial Class

    DowelType timber joint material (Hanlin Dong and Xijun Wang, Tongji University): hysteresis of dowel-type timber
    joints (nails, screws, bolts) with exponential, Bezier or piecewise-linear envelope, symmetric or asymmetric.
    """
    op_type = 'DowelType'

    def __init__(self, osi, fi, kp, ru, c, beta, gamma, eta, dy, alpha_p, alpha_u, alpha_r, env_type, env_params):
        """
        Initial method for DowelType

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fi: float
            Pinching line force intercept
        kp: float
            Stiffness of the pinching line
        ru: float
            Unloading stiffness to initial stiffness ratio
        c: float
            Hysteresis curvature factor (0 <= c < 2)
        beta: float
            Amplification factor of the maximum displacement for reloading degradation (>= 1)
        gamma: float
            Factor of the energy-based damage index (>= 1)
        eta: float
            Factor for the variation of the force intercept with the maximum displacement (>= 1)
        dy: float
            Apparent yielding displacement
        alpha_p: float
            Stiffness degradation factor for the pinching line
        alpha_u: float
            Stiffness degradation factor for the unloading line
        alpha_r: float
            Stiffness degradation factor for the reloading line
        env_type: str
            Envelope type: "-exponential", "-bezier" or "-piecewise" (leading dash optional)
        env_params: list
            Envelope parameters. exponential: [K0, R1, F0, Dc, Kd, <Du>, <K0N, R1N, F0N, DcN, KdN, <DuN>>] (5, 6, 10 or 12 values); bezier: [Db1, Fb1, Db2, Fb2, Dc, Fc, Kd, <Du>, <Db1N, Fb1N, Db2N, Fb2N, DcN, FcN, KdN, <DuN>>] (7, 8, 14 or 16 values); piecewise: [D1, F1, D2, F2, D3, F3, <D4, F4, ...>] (even number of values, 6 to 40)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.DowelType(osi, fi=5.0, kp=1.0, ru=0.5, c=1.0, beta=1.1, gamma=1.1, eta=1.1, dy=5.0, alpha_p=0.5, alpha_u=0.5, alpha_r=0.5, env_type='-exponential', env_params=[3.0, 0.01, 30.0, 40.0, 0.5])
        """
        self.osi = osi
        env_type = str(env_type)
        if not env_type.startswith('-'):
            env_type = '-' + env_type
        env_params = [float(x) for x in env_params]
        n_env = len(env_params)
        if env_type == '-exponential':
            valid = n_env in (5, 6, 10, 12)
        elif env_type == '-bezier':
            valid = n_env in (7, 8, 14, 16)
        elif env_type == '-piecewise':
            valid = 6 <= n_env <= 40 and n_env % 2 == 0
        else:
            raise ValueError("env_type must be '-exponential', '-bezier' or '-piecewise', not '%s'" % env_type)
        if not valid:
            raise ValueError('Invalid number of env_params (%i) for env_type %s' % (n_env, env_type))
        self.fi = float(fi)
        self.kp = float(kp)
        self.ru = float(ru)
        self.c = float(c)
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.eta = float(eta)
        self.dy = float(dy)
        self.alpha_p = float(alpha_p)
        self.alpha_u = float(alpha_u)
        self.alpha_r = float(alpha_r)
        self.env_type = env_type
        self.env_params = env_params
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fi, self.kp, self.ru, self.c, self.beta, self.gamma, self.eta,
                            self.dy, self.alpha_p, self.alpha_u, self.alpha_r, self.env_type, *self.env_params]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ResilienceLow(UniaxialMaterialBase):
    """
    The ResilienceLow UniaxialMaterial Class

    ResilienceLow material: self-centring (resilient) force-displacement material for low-damage connections (parser
    arguments PY DPmax Pmax Ke Kd).
    """
    op_type = 'ResilienceLow'

    def __init__(self, osi, py, dp_max, p_max, ke, kd):
        """
        Initial method for ResilienceLow

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        py: float
            Yield force
        dp_max: float
            Maximum displacement
        p_max: float
            Maximum force
        ke: float
            Elastic stiffness
        kd: float
            Stiffness parameter after yield (Kd)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ResilienceLow(osi, py=50.0, dp_max=0.2, p_max=120.0, ke=1000.0, kd=200.0)
        """
        self.osi = osi
        self.py = float(py)
        self.dp_max = float(dp_max)
        self.p_max = float(p_max)
        self.ke = float(ke)
        self.kd = float(kd)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.py, self.dp_max, self.p_max, self.ke, self.kd]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ResilienceMaterialHR(UniaxialMaterialBase):
    """
    The ResilienceMaterialHR UniaxialMaterial Class

    ResilienceMaterialHR material: self-centring (resilient) force-displacement material (parser arguments DY PY
    DPmax Pmax Ke Kd coefficient; all seven are required).
    """
    op_type = 'ResilienceMaterialHR'

    def __init__(self, osi, dy, py, dp_max, p_max, ke, kd, coefficient):
        """
        Initial method for ResilienceMaterialHR

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        dy: float
            Yield displacement
        py: float
            Yield force
        dp_max: float
            Maximum displacement
        p_max: float
            Maximum force
        ke: float
            Elastic stiffness
        kd: float
            Stiffness parameter after yield (Kd)
        coefficient: float
            Ratio of the reloading stiffness to the elastic stiffness

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ResilienceMaterialHR(osi, dy=0.05, py=50.0, dp_max=0.2, p_max=120.0, ke=1000.0, kd=200.0, coefficient=0.5)
        """
        self.osi = osi
        self.dy = float(dy)
        self.py = float(py)
        self.dp_max = float(dp_max)
        self.p_max = float(p_max)
        self.ke = float(ke)
        self.kd = float(kd)
        self.coefficient = float(coefficient)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.dy, self.py, self.dp_max, self.p_max, self.ke, self.kd, self.coefficient]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)
