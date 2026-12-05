from o3seespy.command.uniaxial_material.base_material import UniaxialMaterialBase


def _tag_of(obj):
    """Return the tag of an o3seespy object, or the integer tag if one is given"""
    if hasattr(obj, 'tag'):
        return obj.tag
    return int(obj)


class Hardening(UniaxialMaterialBase):
    """
    The Hardening UniaxialMaterial Class
    
    This command is used to construct a uniaxial material object with combined linear kinematic and isotropic hardening.
    The model includes optional visco-plasticity using a Perzyna formulation.
    """
    op_type = 'Hardening'

    def __init__(self, osi, e_mod, sigma_y, h_iso, h_kin, eta=0.0):
        """
        Initial method for Hardening

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_mod: float
            Tangent stiffness
        sigma_y: float
            Yield stress or force
        h_iso: float
            Isotropic hardening modulus
        h_kin: float
            Kinematic hardening modulus
        eta: float, optional
            Visco-plastic coefficient (optional, default=0.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)
        """
        self.osi = osi
        self.e_mod = float(e_mod)
        self.sigma_y = float(sigma_y)
        self.h_iso = float(h_iso)
        self.h_kin = float(h_kin)
        self.eta = float(eta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_mod, self.sigma_y, self.h_iso, self.h_kin, self.eta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_fy(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Fy', value, ele, eles)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)

    def set_hkin(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Hkin', value, ele, eles)

    def set_hiso(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Hiso', value, ele, eles)


class Cast(UniaxialMaterialBase):
    """
    The Cast UniaxialMaterial Class
    
    This command is used to construct a parallel material object made up of an arbitrary number of
    previously-constructed UniaxialMaterial objects.
    """
    op_type = 'Cast'

    def __init__(self, osi, n, bo, h, fy, e_mod, big_l, b, ro, c_r1, c_r2, a1: float=None, a2=1.0, a3: float=None, a4=1.0):
        """
        Initial method for Cast

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        n: int
            Number of yield fingers of the csf-brace
        bo: float
            Width of an individual yielding finger at its base of the csf-brace
        h: float
            Thickness of an individual yielding finger
        fy: float
            Yield strength of the steel material of the yielding finger
        e_mod: float
            Modulus of elasticity of the steel material of the yielding finger
        big_l: float
            Height of an individual yielding finger
        b: float
            Strain hardening ratio
        ro: float
            Parameter that controls the bauschinger effect. recommended values for $ro=between 10 to 30
        c_r1: float
            Parameter that controls the bauschinger effect. recommended value cr1=0.925
        c_r2: float
            Parameter that controls the bauschinger effect. recommended value cr2=0.150
        a1: float, optional
            Isotropic hardening parameter, increase of compression yield envelope as proportion of yield strength after
            a plastic deformation of a2*(pp/kp). (optional, default = a2*pp/kp)
        a2: float, optional
            Isotropic hardening parameter (see explanation under a1). (optional default = 1.0)
        a3: float, optional
            Isotropic hardening parameter, increase of tension yield envelope as proportion of yield strength after a
            plastic deformation of a4*(pp/kp). (optional, default = a4*pp/kp)
        a4: float, optional
            Isotropic hardening parameter (see explanation under a3). (optional default = 1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Cast(osi, n=4, bo=50.0, h=10.0, fy=350.0, e_mod=200000.0, big_l=100.0, b=0.01, ro=20.0, c_r1=0.925, c_r2=0.15, a1=None, a2=1.0, a3=None, a4=1.0)
        """
        self.osi = osi
        self.n = int(n)
        self.bo = float(bo)
        self.h = float(h)
        self.fy = float(fy)
        self.e_mod = float(e_mod)
        self.big_l = float(big_l)
        self.b = float(b)
        self.ro = float(ro)
        self.c_r1 = float(c_r1)
        self.c_r2 = float(c_r2)
        self.a2 = float(a2)
        self.a4 = float(a4)
        # OpenSees requires all four of a1 to a4. Pp/Kp is the yield displacement of the brace.
        yield_disp = 1.5 * self.fy * self.big_l ** 2 / (self.e_mod * self.h)
        if a1 is None:
            self.a1 = self.a2 * yield_disp
        else:
            self.a1 = float(a1)
        if a3 is None:
            self.a3 = self.a4 * yield_disp
        else:
            self.a3 = float(a3)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.n, self.bo, self.h, self.fy, self.e_mod, self.big_l, self.b, self.ro, self.c_r1, self.c_r2, self.a1, self.a2, self.a3, self.a4]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ViscousDamper(UniaxialMaterialBase):
    """
    The ViscousDamper UniaxialMaterial Class
    
    This command is used to construct a ViscousDamper material, which represents the Maxwell Model (linear spring and
    nonlinear dashpot in series). The ViscousDamper material simulates the hysteretic response of nonlinear viscous
    dampers. An adaptive iterative algorithm has been implemented and validated to solve numerically the
    constitutive equations within a nonlinear viscous damper with a high-precision accuracy.
    """
    op_type = 'ViscousDamper'

    def __init__(self, osi, k_el, cd, alpha, l_gap=0.0, nm=1, rel_tol=1e-6, abs_tol=1e-10, max_half=15):
        """
        Initial method for ViscousDamper

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k_el: float
            Elastic stiffness of linear spring to model the axial flexibility of a viscous damper (e.g. combined
            stiffness of the supporting brace and internal damper portion)
        cd: float
            Damping coefficient
        alpha: float
            Velocity exponent
        l_gap: float, optional
            Gap length to simulate the gap length due to the pin tolerance
        nm: int, optional
            Employed adaptive numerical algorithm (default value nm = 1; * ``1`` = dormand-prince54, * ``2`` = 6th order
            adams-bashforth-moulton, * ``3`` = modified rosenbrock triple)
        rel_tol: float, optional
            Tolerance for absolute relative error control of the adaptive iterative algorithm (default value 10^-6)
        abs_tol: float, optional
            Tolerance for absolute error control of adaptive iterative algorithm (default value 10^-10)
        max_half: int, optional
            Maximum number of sub-step iterations within an integration step (default value 15)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ViscousDamper(osi, k_el=1.0, cd=1.0, alpha=1.0, l_gap=0.0, nm=1, rel_tol=1e-6, abs_tol=1e-10, max_half=15)
        """
        self.osi = osi
        self.k_el = float(k_el)
        self.cd = float(cd)
        self.alpha = float(alpha)
        self.l_gap = float(l_gap)
        self.nm = int(nm)
        self.rel_tol = float(rel_tol)
        self.abs_tol = float(abs_tol)
        self.max_half = int(max_half)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k_el, self.cd, self.alpha, self.l_gap, self.nm, self.rel_tol, self.abs_tol, self.max_half]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_e_mod(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'E', value, ele, eles)

    def set_eta(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'eta', value, ele, eles)


class BilinearOilDamper(UniaxialMaterialBase):
    """
    The BilinearOilDamper UniaxialMaterial Class
    
    This command is used to construct a BilinearOilDamper material, which simulates the hysteretic response of bilinear
    oil dampers with relief valve. Two adaptive iterative algorithms have been implemented and validated to solve
    numerically the constitutive equations within a bilinear oil damper with a high-precision accuracy.
    """
    op_type = 'BilinearOilDamper'

    def __init__(self, osi, k_el, cd, fr=1.0, p=1.0, l_gap=0.0, nm=1, rel_tol=1e-6, abs_tol=1e-10, max_half=15):
        """
        Initial method for BilinearOilDamper

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k_el: float
            Elastic stiffness of linear spring to model the axial flexibility of a viscous damper (e.g. combined
            stiffness of the supporting brace and internal damper portion)
        cd: float
            Damping coefficient
        fr: float, optional
            Damper relief load (default=1.0, damper property)
        p: float, optional
            Post-relief viscous damping coefficient ratio (default=1.0, linear oil damper)
        l_gap: float, optional
            Gap length to simulate the gap length due to the pin tolerance
        nm: int, optional
            Employed adaptive numerical algorithm (default value nm = 1; * ``1`` = dormand-prince54, * ``2`` = 6th order
            adams-bashforth-moulton, * ``3`` = modified rosenbrock triple)
        rel_tol: float, optional
            Tolerance for absolute relative error control of the adaptive iterative algorithm (default value 10^-6)
        abs_tol: float, optional
            Tolerance for absolute error control of adaptive iterative algorithm (default value 10^-10)
        max_half: int, optional
            Maximum number of sub-step iterations within an integration step (default value 15)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.BilinearOilDamper(osi, k_el=1.0, cd=1.0, fr=1.0, p=1.0, l_gap=0.0, nm=1, rel_tol=1e-6, abs_tol=1e-10, max_half=15)
        """
        self.osi = osi
        self.k_el = float(k_el)
        self.cd = float(cd)
        self.fr = float(fr)
        self.p = float(p)
        self.l_gap = float(l_gap)
        self.nm = int(nm)
        self.rel_tol = float(rel_tol)
        self.abs_tol = float(abs_tol)
        self.max_half = int(max_half)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k_el, self.cd, self.fr, self.p, self.l_gap, self.nm, self.rel_tol, self.abs_tol, self.max_half]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_k(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'K', value, ele, eles)

    def set_c(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'C', value, ele, eles)

    def set_fr(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Fr', value, ele, eles)

    def set_p(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'p', value, ele, eles)

    def set_l_gap(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'LGap', value, ele, eles)


class Bilin(UniaxialMaterialBase):
    """
    The Bilin UniaxialMaterial Class
    
    This command is used to construct a bilin material. The bilin material simulates the modified Ibarra-Krawinkler
    deterioration model with bilinear hysteretic response. Note that the hysteretic response of this material has been
    calibrated with respect to more than 350 experimental data of steel beam-to-column connections and multivariate
    regression formulas are provided to estimate the deterioration parameters of the model for different
    connection types. These relationships were developed by Lignos and Krawinkler (2009, 2011) and have
    been adopted by PEER/ATC (2010). The input parameters for this component model can be computed
    interactively from this `link <http://dimitrios-lignos.research.mcgill.ca/databases/>`_.
    **Use the module Component Model.**
    """
    op_type = 'Bilin'

    def __init__(self, osi, k0, as_plus, as_neg, my_plus, my_neg, lamda_s, lamda_c, lamda_a, lamda_k, c_s, c_c, c_a, c_k, theta_p_plus, theta_p_neg, theta_pc_plus, theta_pc_neg, res_pos, res_neg, theta_u_plus, theta_u_neg, d_plus, d_neg, n_factor=0.0):
        """
        Initial method for Bilin

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k0: float
            Elastic stiffness
        as_plus: float
            Strain hardening ratio for positive loading direction
        as_neg: float
            Strain hardening ratio for negative loading direction
        my_plus: float
            Effective yield strength for positive loading direction
        my_neg: float
            Effective yield strength for negative loading direction (negative value)
        lamda_s: float
            Cyclic deterioration parameter for strength deterioration [e_t=lamda_s*m_y; set lamda_s = 0 to disable this
            mode of deterioration]
        lamda_c: float
            Cyclic deterioration parameter for post-capping strength deterioration [e_t=lamda_c*m_y; set lamda_c = 0 to
            disable this mode of deterioration]
        lamda_a: float
            Cyclic deterioration parameter for acceleration reloading stiffness deterioration (is not a deterioration
            mode for a component with bilinear hysteretic response) [input value is required, but not used; set lamda_a = 0].
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration [e_t=lamda_k*m_y; set lamda_k = 0 to
            disable this mode of deterioration]
        c_s: float
            Rate of strength deterioration. the default value is 1.0.
        c_c: float
            Rate of post-capping strength deterioration. the default value is 1.0.
        c_a: float
            Rate of accelerated reloading deterioration. the default value is 1.0.
        c_k: float
            Rate of unloading stiffness deterioration. the default value is 1.0.
        theta_p_plus: float
            Pre-capping rotation for positive loading direction (often noted as plastic rotation capacity)
        theta_p_neg: float
            Pre-capping rotation for negative loading direction (often noted as plastic rotation capacity) (positive
            value)
        theta_pc_plus: float
            Post-capping rotation for positive loading direction
        theta_pc_neg: float
            Post-capping rotation for negative loading direction (positive value)
        res_pos: float
            Residual strength ratio for positive loading direction
        res_neg: float
            Residual strength ratio for negative loading direction (positive value)
        theta_u_plus: float
            Ultimate rotation capacity for positive loading direction
        theta_u_neg: float
            Ultimate rotation capacity for negative loading direction (positive value)
        d_plus: float
            Rate of cyclic deterioration in the positive loading direction (this parameter is used to create assymetric
            hysteretic behavior for the case of a composite beam). for symmetric hysteretic response use 1.0.
        d_neg: float
            Rate of cyclic deterioration in the negative loading direction (this parameter is used to create assymetric
            hysteretic behavior for the case of a composite beam). for symmetric hysteretic response use 1.0.
        n_factor: float, optional
            Elastic stiffness amplification factor, mainly for use with concentrated plastic hinge elements (optional,
            default = 0).

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Bilin(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0, n_factor=0.0)
        """
        self.osi = osi
        self.k0 = float(k0)
        self.as_plus = float(as_plus)
        self.as_neg = float(as_neg)
        self.my_plus = float(my_plus)
        self.my_neg = float(my_neg)
        self.lamda_s = float(lamda_s)
        self.lamda_c = float(lamda_c)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_c = float(c_c)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.theta_p_plus = float(theta_p_plus)
        self.theta_p_neg = float(theta_p_neg)
        self.theta_pc_plus = float(theta_pc_plus)
        self.theta_pc_neg = float(theta_pc_neg)
        self.res_pos = float(res_pos)
        self.res_neg = float(res_neg)
        self.theta_u_plus = float(theta_u_plus)
        self.theta_u_neg = float(theta_u_neg)
        self.d_plus = float(d_plus)
        self.d_neg = float(d_neg)
        self.n_factor = float(n_factor)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k0, self.as_plus, self.as_neg, self.my_plus, self.my_neg, self.lamda_s, self.lamda_c, self.lamda_a, self.lamda_k, self.c_s, self.c_c, self.c_a, self.c_k, self.theta_p_plus, self.theta_p_neg, self.theta_pc_plus, self.theta_pc_neg, self.res_pos, self.res_neg, self.theta_u_plus, self.theta_u_neg, self.d_plus, self.d_neg, self.n_factor]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ModIMKPeakOriented(UniaxialMaterialBase):
    """
    The ModIMKPeakOriented UniaxialMaterial Class
    
    This command is used to construct a ModIMKPeakOriented material. This material simulates the modified
    Ibarra-Medina-Krawinkler deterioration model with peak-oriented hysteretic response. Note that the
    hysteretic response of this material has been calibrated with respect to 200 experimental data of
    RC beams in order to estimate the deterioration parameters of the model. This information was
    developed by Lignos and Krawinkler (2012). NOTE: before you use this material make sure that
    you have downloaded the latest OpenSees version. A youtube video presents a summary of this
    model including the way to be used within openSees `youtube link <http://youtu.be/YHBHQ-xuybE>`_.
    """
    op_type = 'ModIMKPeakOriented'

    def __init__(self, osi, k0, as_plus, as_neg, my_plus, my_neg, lamda_s, lamda_c, lamda_a, lamda_k, c_s, c_c, c_a, c_k, theta_p_plus, theta_p_neg, theta_pc_plus, theta_pc_neg, res_pos, res_neg, theta_u_plus, theta_u_neg, d_plus, d_neg):
        """
        Initial method for ModIMKPeakOriented

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k0: float
            Elastic stiffness
        as_plus: float
            Strain hardening ratio for positive loading direction
        as_neg: float
            Strain hardening ratio for negative loading direction
        my_plus: float
            Effective yield strength for positive loading direction
        my_neg: float
            Effective yield strength for negative loading direction (negative value)
        lamda_s: float
            Cyclic deterioration parameter for strength deterioration [e_t=lamda_s*m_y, see lignos and krawinkler
            (2011); set lamda_s = 0 to disable this mode of deterioration]
        lamda_c: float
            Cyclic deterioration parameter for post-capping strength deterioration [e_t=lamda_c*m_y, see lignos and
            krawinkler (2011); set lamda_c = 0 to disable this mode of deterioration]
        lamda_a: float
            Cyclic deterioration parameter for accelerated reloading stiffness deterioration [e_t=lamda_a*m_y, see
            lignos and krawinkler (2011); set lamda_a = 0 to disable this mode of deterioration]
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration [e_t=lamda_k*m_y, see lignos and
            krawinkler (2011); set lamda_k = 0 to disable this mode of deterioration]
        c_s: float
            Rate of strength deterioration. the default value is 1.0.
        c_c: float
            Rate of post-capping strength deterioration. the default value is 1.0.
        c_a: float
            Rate of accelerated reloading deterioration. the default value is 1.0.
        c_k: float
            Rate of unloading stiffness deterioration. the default value is 1.0.
        theta_p_plus: float
            Pre-capping rotation for positive loading direction (often noted as plastic rotation capacity)
        theta_p_neg: float
            Pre-capping rotation for negative loading direction (often noted as plastic rotation capacity) (must be
            defined as a positive value)
        theta_pc_plus: float
            Post-capping rotation for positive loading direction
        theta_pc_neg: float
            Post-capping rotation for negative loading direction (must be defined as a positive value)
        res_pos: float
            Residual strength ratio for positive loading direction
        res_neg: float
            Residual strength ratio for negative loading direction (must be defined as a positive value)
        theta_u_plus: float
            Ultimate rotation capacity for positive loading direction
        theta_u_neg: float
            Ultimate rotation capacity for negative loading direction (must be defined as a positive value)
        d_plus: float
            Rate of cyclic deterioration in the positive loading direction (this parameter is used to create assymetric
            hysteretic behavior for the case of a composite beam). for symmetric hysteretic response use 1.0.
        d_neg: float
            Rate  of cyclic deterioration in the negative loading direction (this parameter is used to create assymetric
            hysteretic behavior for the case of a composite beam). for symmetric hysteretic response use 1.0.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ModIMKPeakOriented(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)
        """
        self.osi = osi
        self.k0 = float(k0)
        self.as_plus = float(as_plus)
        self.as_neg = float(as_neg)
        self.my_plus = float(my_plus)
        self.my_neg = float(my_neg)
        self.lamda_s = float(lamda_s)
        self.lamda_c = float(lamda_c)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_c = float(c_c)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.theta_p_plus = float(theta_p_plus)
        self.theta_p_neg = float(theta_p_neg)
        self.theta_pc_plus = float(theta_pc_plus)
        self.theta_pc_neg = float(theta_pc_neg)
        self.res_pos = float(res_pos)
        self.res_neg = float(res_neg)
        self.theta_u_plus = float(theta_u_plus)
        self.theta_u_neg = float(theta_u_neg)
        self.d_plus = float(d_plus)
        self.d_neg = float(d_neg)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k0, self.as_plus, self.as_neg, self.my_plus, self.my_neg, self.lamda_s, self.lamda_c, self.lamda_a, self.lamda_k, self.c_s, self.c_c, self.c_a, self.c_k, self.theta_p_plus, self.theta_p_neg, self.theta_pc_plus, self.theta_pc_neg, self.res_pos, self.res_neg, self.theta_u_plus, self.theta_u_neg, self.d_plus, self.d_neg]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ModIMKPinching(UniaxialMaterialBase):
    """
    The ModIMKPinching UniaxialMaterial Class
    
    This command is used to construct a ModIMKPinching material. This material simulates the modified
    Ibarra-Medina-Krawinkler deterioration model with pinching hysteretic response. NOTE: **before you
    use this material make sure that you have downloaded the latest OpenSees version**. A youtube
    video presents a summary of this model including the way to be used within openSees `youtube
    link <http://youtu.be/YHBHQ-xuybE>`_.
    """
    op_type = 'ModIMKPinching'

    def __init__(self, osi, k0, as_plus, as_neg, my_plus, my_neg, fpr_pos, fpr_neg, a_pinch, lamda_s, lamda_c, lamda_a, lamda_k, c_s, c_c, c_a, c_k, theta_p_plus, theta_p_neg, theta_pc_plus, theta_pc_neg, res_pos, res_neg, theta_u_plus, theta_u_neg, d_plus, d_neg):
        """
        Initial method for ModIMKPinching

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k0: float
            Elastic stiffness
        as_plus: float
            Strain hardening ratio for positive loading direction
        as_neg: float
            Strain hardening ratio for negative loading direction
        my_plus: float
            Effective yield strength for positive loading direction
        my_neg: float
            Effective yield strength for negative loading direction (must be defined as a negative value)
        fpr_pos: float
            Ratio of the force at which reloading begins to force corresponding to the maximum historic deformation
            demand (positive loading direction)
        fpr_neg: float
            Ratio of the force at which reloading begins to force corresponding to the absolute maximum historic
            deformation demand (negative loading direction)
        a_pinch: float
            Ratio of reloading stiffness
        lamda_s: float
            Cyclic deterioration parameter for strength deterioration [e_t=lamda_s*m_y, see lignos and krawinkler
            (2011); set lamda_s = 0 to disable this mode of deterioration]
        lamda_c: float
            Cyclic deterioration parameter for post-capping strength deterioration [e_t=lamda_c*m_y, see lignos and
            krawinkler (2011); set lamda_c = 0 to disable this mode of deterioration]
        lamda_a: float
            Cyclic deterioration parameter for accelerated reloading stiffness deterioration [e_t=lamda_a*m_y, see
            lignos and krawinkler (2011); set lamda_a = 0 to disable this mode of deterioration]
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration [e_t=lamda_k*m_y, see lignos and
            krawinkler (2011); set lamda_k = 0 to disable this mode of deterioration]
        c_s: float
            Rate of strength deterioration. the default value is 1.0.
        c_c: float
            Rate of post-capping strength deterioration. the default value is 1.0.
        c_a: float
            Rate of accelerated reloading deterioration. the default value is 1.0.
        c_k: float
            Rate of unloading stiffness deterioration. the default value is 1.0.
        theta_p_plus: float
            Pre-capping rotation for positive loading direction (often noted as plastic rotation capacity)
        theta_p_neg: float
            Pre-capping rotation for negative loading direction (often noted as plastic rotation capacity) (must be
            defined as a positive value)
        theta_pc_plus: float
            Post-capping rotation for positive loading direction
        theta_pc_neg: float
            Post-capping rotation for negative loading direction (must be defined as a positive value)
        res_pos: float
            Residual strength ratio for positive loading direction
        res_neg: float
            Residual strength ratio for negative loading direction (must be defined as a positive value)
        theta_u_plus: float
            Ultimate rotation capacity for positive loading direction
        theta_u_neg: float
            Ultimate rotation capacity for negative loading direction (must be defined as a positive value)
        d_plus: float
            Rate of cyclic deterioration in the positive loading direction (this parameter is used to create assymetric
            hysteretic behavior for the case of a composite beam). for symmetric hysteretic response use 1.0.
        d_neg: float
            Rate of cyclic deterioration in the negative loading direction (this parameter is used to create assymetric
            hysteretic behavior for the case of a composite beam). for symmetric hysteretic response use 1.0.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ModIMKPinching(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, fpr_pos=1.0, fpr_neg=1.0, a_pinch=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)
        """
        self.osi = osi
        self.k0 = float(k0)
        self.as_plus = float(as_plus)
        self.as_neg = float(as_neg)
        self.my_plus = float(my_plus)
        self.my_neg = float(my_neg)
        self.fpr_pos = float(fpr_pos)
        self.fpr_neg = float(fpr_neg)
        self.a_pinch = float(a_pinch)
        self.lamda_s = float(lamda_s)
        self.lamda_c = float(lamda_c)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_c = float(c_c)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.theta_p_plus = float(theta_p_plus)
        self.theta_p_neg = float(theta_p_neg)
        self.theta_pc_plus = float(theta_pc_plus)
        self.theta_pc_neg = float(theta_pc_neg)
        self.res_pos = float(res_pos)
        self.res_neg = float(res_neg)
        self.theta_u_plus = float(theta_u_plus)
        self.theta_u_neg = float(theta_u_neg)
        self.d_plus = float(d_plus)
        self.d_neg = float(d_neg)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k0, self.as_plus, self.as_neg, self.my_plus, self.my_neg, self.fpr_pos, self.fpr_neg, self.a_pinch, self.lamda_s, self.lamda_c, self.lamda_a, self.lamda_k, self.c_s, self.c_c, self.c_a, self.c_k, self.theta_p_plus, self.theta_p_neg, self.theta_pc_plus, self.theta_pc_neg, self.res_pos, self.res_neg, self.theta_u_plus, self.theta_u_neg, self.d_plus, self.d_neg]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SAWS(UniaxialMaterialBase):
    """
    The SAWS UniaxialMaterial Class
    
    This file contains the class definition for SAWSMaterial. SAWSMaterial provides the implementation of a
    one-dimensional hysteretic model develeped as part of the CUREe Caltech wood frame project.
    """
    op_type = 'SAWS'

    def __init__(self, osi, f0, fi, du, s0, r1, r2, r3, r4, alpha, beta):
        """
        Initial method for SAWS

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        f0: float
            Intercept strength of the shear wall spring element for the asymtotic line to the envelope curve f0 > fi > 0
        fi: float
            Intercept strength of the spring element for the pinching branch of the hysteretic curve. (fi > 0).
        du: float
            Spring element displacement at ultimate load. (du > 0).
        s0: float
            Initial stiffness of the shear wall spring element (s0 > 0).
        r1: float
            Stiffness ratio of the asymptotic line to the spring element envelope curve. the slope of this line is r1
            s0. (0 < r1 < 1.0).
        r2: float
            Stiffness ratio of the descending branch of the spring element envelope curve. the slope of this line is r2
            s0. ( r2 < 0).
        r3: float
            Stiffness ratio of the unloading branch off the spring element envelope curve. the slope of this line is r3
            s0. ( r3 1).
        r4: float
            Stiffness ratio of the pinching branch for the spring element. the slope of this line is r4 s0. ( r4 > 0).
        alpha: float
            Stiffness degradation parameter for the shear wall spring element. (alpha > 0).
        beta: float
            Stiffness degradation parameter for the spring element. (beta > 0).

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SAWS(osi, f0=1.0, fi=1.0, du=1.0, s0=1.0, r1=1.0, r2=1.0, r3=1.0, r4=1.0, alpha=1.0, beta=1.0)
        """
        self.osi = osi
        self.f0 = float(f0)
        self.fi = float(fi)
        self.du = float(du)
        self.s0 = float(s0)
        self.r1 = float(r1)
        self.r2 = float(r2)
        self.r3 = float(r3)
        self.r4 = float(r4)
        self.alpha = float(alpha)
        self.beta = float(beta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.f0, self.fi, self.du, self.s0, self.r1, self.r2, self.r3, self.r4, self.alpha, self.beta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class BarSlip(UniaxialMaterialBase):
    """
    The BarSlip UniaxialMaterial Class
    
    This command is used to construct a uniaxial material that simulates the bar force versus slip response of a
    reinforcing bar anchored in a beam-column joint. The model exhibits degradation under cyclic loading. Cyclic
    degradation of strength and stiffness occurs in three ways: unloading stiffness degradation, reloading
    stiffness degradation, strength degradation.
    """
    op_type = 'BarSlip'

    def __init__(self, osi, fc, fy, es, fu, eh, db, ld, nb, depth, height, bs_flag, otype, anc_lratio: float=None, damage=None, unit=None):
        """
        Initial method for BarSlip

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fc: float
            Positive floating point value defining the compressive strength of the concrete in which the reinforcing bar
            is anchored
        fy: float
            Positive floating point value defining the yield strength of the reinforcing steel
        es: float
            Floating point value defining the modulus of elasticity of the reinforcing steel
        fu: float
            Positive floating point value defining the ultimate strength of the reinforcing steel
        eh: float
            Floating point value defining the hardening modulus of the reinforcing steel
        db: float
            Point value defining the diameter of reinforcing steel
        ld: float
            Floating point value defining the development length of the reinforcing steel
        nb: int
            An integer defining the number of anchored bars
        depth: float
            Floating point value defining the dimension of the member (beam or column) perpendicular to the dimension of
            the plane of the paper
        height: float
            Floating point value defining the height of the flexural member, perpendicular to direction in which the
            reinforcing steel is placed, but in the plane of the paper
        bs_flag: str
            String indicating relative bond strength for the anchored reinforcing bar (options: ``'strong'`` or
            ``'weak'``)
        otype: str
            String indicating where the reinforcing bar is placed. (options: ``'beamtop'``, ``'beambot'`` or
            ``'column'``)
        anc_lratio: float, optional
            Floating point value defining the ratio of anchorage length used for the reinforcing bar to the dimension of
            the joint in the direction of the reinforcing bar (optional, default: 1.0). Newer than
            openseespy 3.8, which rejects it
        damage: str, optional
            String indicating the type of damage (optional, options: ``'damage1'`` (linear strength degradation),
            ``'damage2'`` (logarithmic strength degradation) or ``'nodamage'``). If not given OpenSees uses ``'damage1'``.
            Must be given together with unit.
        unit: str, optional
            String indicating the type of unit system used (optional, options: ``'psi'``, ``'mpa'``, ``'pa'``,
            ``'psf'``, ``'ksi'``, ``'ksf'``). If not given OpenSees assumes psi if fc is at least 1000 and MPa
            otherwise. Must be given together with damage.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.BarSlip(osi, fc=4000.0, fy=60000.0, es=29000000.0, fu=90000.0, eh=300000.0, db=1.0, ld=30.0, nb=4, depth=24.0, height=24.0, bs_flag='strong', otype='column', damage='damage1', unit='psi')
        """
        self.osi = osi
        self.fc = float(fc)
        self.fy = float(fy)
        self.es = float(es)
        self.fu = float(fu)
        self.eh = float(eh)
        self.db = float(db)
        self.ld = float(ld)
        self.nb = int(nb)
        self.depth = float(depth)
        self.height = float(height)
        self.anc_lratio = None if anc_lratio is None else float(anc_lratio)
        self.bs_flag = bs_flag
        self.otype = otype
        self.damage = damage
        self.unit = unit
        if (damage is None) != (unit is None):
            raise ValueError('damage and unit must be given together')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fc, self.fy, self.es, self.fu, self.eh, self.db, self.ld, self.nb, self.depth, self.height]
        if self.anc_lratio is not None:
            self._parameters.append(self.anc_lratio)
        self._parameters += [self.bs_flag, self.otype]
        if self.damage is not None:
            self._parameters += [self.damage, self.unit]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class BondSP01(UniaxialMaterialBase):
    """
    The BondSP01 UniaxialMaterial Class
    
    This command is used to construct a uniaxial material object for capturing strain penetration effects at the
    column-to-footing, column-to-bridge bent caps, and wall-to-footing intersections. In these cases, the bond slip
    associated with strain penetration typically occurs along a portion of the anchorage length. This model can
    also be applied to the beam end regions, where the strain penetration may include slippage of the bar
    along the entire anchorage length, but the model parameters should be chosen appropriately.This
    model is for fully anchored steel reinforcement bars that experience bond slip along a portion
    of the anchorage length due to strain penetration effects, which are usually the case for
    column and wall longitudinal bars anchored into footings or bridge joints
    """
    op_type = 'Bond_SP01'

    def __init__(self, osi, fy, sy, fu, su, b, big_r):
        """
        Initial method for BondSP01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fy: float
            Yield strength of the reinforcement steel
        sy: float
            Rebar slip at member interface under yield stress. (see notes below)
        fu: float
            Ultimate strength of the reinforcement steel
        su: float
            Rebar slip at the loaded end at the bar fracture strength
        b: float
            Initial hardening ratio in the monotonic slip vs. bar stress response (0.3~0.5)
        big_r: float
            Pinching factor for the cyclic slip vs. bar response (0.5~1.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.BondSP01(osi, fy=1.0, sy=1.0, fu=1.0, su=1.0, b=1.0, big_r=1.0)
        """
        self.osi = osi
        self.fy = float(fy)
        self.sy = float(sy)
        self.fu = float(fu)
        self.su = float(su)
        self.b = float(b)
        self.big_r = float(big_r)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fy, self.sy, self.fu, self.su, self.b, self.big_r]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Fatigue(UniaxialMaterialBase):
    """
    The Fatigue UniaxialMaterial Class
    
    The fatigue material uses a modified rainflow cycle counting algorithm to accumulate damage in a material using
    Miner's Rule. Element stress/strain relationships become zero when fatigue life is exhausted.
    """
    op_type = 'Fatigue'

    def __init__(self, osi, other, e0: float=None, m: float=None, min: float=None, max: float=None):
        """
        Initial method for Fatigue

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Unique material object integer object for the material that is being wrapped
        e0: float, optional
            Value of strain at which one cycle will cause failure (default 0.191)
        m: float, optional
            Slope of coffin-manson curve in log-log space (default -0.458)
        min: float, optional
            Global minimum value for strain or deformation (default -1e16)
        max: float, optional
            Global maximum value for strain or deformation (default 1e16)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)
        >>> o3.uniaxial_material.Fatigue(osi, other=other, e0=0.191, m=-0.458, min=-1e16, max=1e16)
        """
        self.osi = osi
        self.other = other
        if e0 is None:
            self.e0 = None
        else:
            self.e0 = float(e0)
        if m is None:
            self.m = None
        else:
            self.m = float(m)
        if min is None:
            self.min = None
        else:
            self.min = float(min)
        if max is None:
            self.max = None
        else:
            self.max = float(max)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag]
        if getattr(self, 'e0') is not None:
            self._parameters += ['-E0', self.e0]
        if getattr(self, 'm') is not None:
            self._parameters += ['-m', self.m]
        if getattr(self, 'min') is not None:
            self._parameters += ['-min', self.min]
        if getattr(self, 'max') is not None:
            self._parameters += ['-max', self.max]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ImpactMaterial(UniaxialMaterialBase):
    """
    The ImpactMaterial UniaxialMaterial Class
    
    This command is used to construct an impact material object
    """
    op_type = 'ImpactMaterial'

    def __init__(self, osi, k1, k2, sigy, gap):
        """
        Initial method for ImpactMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k1: float
            Initial stiffness
        k2: float
            Secondary stiffness
        sigy: float
            Yield displacement (negative value, a positive value is converted to negative by OpenSees)
        gap: float
            Initial gap (negative value, a positive value is converted to negative by OpenSees)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ImpactMaterial(osi, k1=100000.0, k2=20000.0, sigy=-0.01, gap=-0.005)
        """
        self.osi = osi
        self.k1 = float(k1)
        self.k2 = float(k2)
        self.sigy = float(sigy)
        self.gap = float(gap)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k1, self.k2, self.sigy, self.gap]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class HyperbolicGapMaterial(UniaxialMaterialBase):
    """
    The HyperbolicGapMaterial UniaxialMaterial Class
    
    This command is used to construct a hyperbolic gap material object.
    """
    op_type = 'HyperbolicGapMaterial'

    def __init__(self, osi, kmax, kur, rf, fult, gap):
        """
        Initial method for HyperbolicGapMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        kmax: float
            Initial stiffness
        kur: float
            Unloading/reloading stiffness
        rf: float
            Failure ratio
        fult: float
            Ultimate (maximum) passive resistance (negative value)
        gap: float
            Initial gap (negative value)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.HyperbolicGapMaterial(osi, kmax=20300.0, kur=20300.0, rf=0.7, fult=-326.0, gap=-0.0254)
        """
        self.osi = osi
        self.kmax = float(kmax)
        self.kur = float(kur)
        self.rf = float(rf)
        self.fult = float(fult)
        self.gap = float(gap)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.kmax, self.kur, self.rf, self.fult, self.gap]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class LimitState(UniaxialMaterialBase):
    """
    The LimitState UniaxialMaterial Class
    
    This command is used to construct a uniaxial hysteretic material object with pinching of force and deformation,
    damage due to ductility and energy, and degraded unloading stiffness based on ductility. Failure of the material
    is defined by the associated Limit Curve.
    """
    op_type = 'LimitState'

    def __init__(self, osi, s1p, e1p, s2p, e2p, s3p, e3p, s1n, e1n, s2n, e2n, s3n, e3n, pinch_x, pinch_y, damage1, damage2, beta, curve=None, curve_type=None, degrade=None):
        """
        Initial method for LimitState

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        s1p: float
            Stress and strain (or force & deformation) at first point of the envelope in the positive direction
        e1p: float
            Stress and strain (or force & deformation) at first point of the envelope in the positive direction
        s2p: float
            Stress and strain (or force & deformation) at second point of the envelope in the positive direction
        e2p: float
            Stress and strain (or force & deformation) at second point of the envelope in the positive direction
        s3p: float
            Stress and strain (or force & deformation) at third point of the envelope in the positive direction
        e3p: float
            Stress and strain (or force & deformation) at third point of the envelope in the positive direction
        s1n: float
            Stress and strain (or force & deformation) at first point of the envelope in the negative direction
        e1n: float
            Stress and strain (or force & deformation) at first point of the envelope in the negative direction
        s2n: float
            Stress and strain (or force & deformation) at second point of the envelope in the negative direction
        e2n: float
            Stress and strain (or force & deformation) at second point of the envelope in the negative direction
        s3n: float
            Stress and strain (or force & deformation) at third point of the envelope in the negative direction
        e3n: float
            Stress and strain (or force & deformation) at third point of the envelope in the negative direction
        pinch_x: float
            Pinching factor for strain (or deformation) during reloading
        pinch_y: float
            Pinching factor for stress (or force) during reloading
        damage1: float
            Damage due to ductility: d1(m-1)
        damage2: float
            Damage due to energy: d2(ei/eult)
        beta: float
            Power used to determine the degraded unloading stiffness based on ductility, m-b
        curve: obj, optional
            The limit curve defining the limit surface (an object with a tag, or an integer tag). openseespy crashes
            if LimitState has no limit curve, so it is required.
        curve_type: int, optional
            An integer defining the type of limitcurve (0 = no curve, 1 = axial curve, all other curves can be any other
            integer). Must be given together with curve.
        degrade: int, optional
            An integer flag for the degradation of the material when the limit curve is reached (optional, only used
            with a limit curve)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.LimitState(osi, s1p=40.0, e1p=0.005, s2p=60.0, e2p=0.02, s3p=40.0, e3p=0.05, s1n=-40.0, e1n=-0.005, s2n=-60.0, e2n=-0.02, s3n=-40.0, e3n=-0.05, pinch_x=0.8, pinch_y=0.2, damage1=0.0, damage2=0.0, beta=0.4)
        """
        self.osi = osi
        self.s1p = float(s1p)
        self.e1p = float(e1p)
        self.s2p = float(s2p)
        self.e2p = float(e2p)
        self.s3p = float(s3p)
        self.e3p = float(e3p)
        self.s1n = float(s1n)
        self.e1n = float(e1n)
        self.s2n = float(s2n)
        self.e2n = float(e2n)
        self.s3n = float(s3n)
        self.e3n = float(e3n)
        self.pinch_x = float(pinch_x)
        self.pinch_y = float(pinch_y)
        self.damage1 = float(damage1)
        self.damage2 = float(damage2)
        self.beta = float(beta)
        self.curve = curve
        if curve_type is None:
            self.curve_type = None
        else:
            self.curve_type = int(curve_type)
        if degrade is None:
            self.degrade = None
        else:
            self.degrade = int(degrade)
        if curve is None or curve_type is None:
            # openseespy 3.8 accepts LimitState without a curve, then crashes (segmentation fault)
            raise ValueError('LimitState needs a limit curve: give curve and curve_type')
        if degrade is not None and curve is None:
            raise ValueError('degrade can only be given with a limit curve')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.s1p, self.e1p, self.s2p, self.e2p, self.s3p, self.e3p, self.s1n, self.e1n, self.s2n, self.e2n, self.s3n, self.e3n, self.pinch_x, self.pinch_y, self.damage1, self.damage2, self.beta]
        if self.curve is not None:
            self._parameters += [_tag_of(self.curve), self.curve_type]
            if self.degrade is not None:
                self._parameters.append(self.degrade)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_state_flag(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'stateFlag', value, ele, eles)


class MinMax(UniaxialMaterialBase):
    """
    The MinMax UniaxialMaterial Class
    
    This command is used to construct a MinMax material object. This stress-strain behaviour for this material is
    provided by another material. If however the strain ever falls below or above certain threshold values, the
    other material is assumed to have failed. From that point on, values of 0.0 are returned for the tangent and stress.
    """
    op_type = 'MinMax'

    def __init__(self, osi, other, min_strain: float=None, max_strain: float=None):
        """
        Initial method for MinMax

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the other material
        min_strain: float, optional
            Minimum value of strain. optional default = -1.0e16.
        max_strain: float, optional
            Max value of strain. optional default = 1.0e16.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)
        >>> o3.uniaxial_material.MinMax(osi, other=other, min_strain=1e-16, max_strain=1e16)
        """
        self.osi = osi
        self.other = other
        if min_strain is None:
            self.min_strain = None
        else:
            self.min_strain = float(min_strain)
        if max_strain is None:
            self.max_strain = None
        else:
            self.max_strain = float(max_strain)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag]
        if getattr(self, 'min_strain') is not None:
            self._parameters += ['-min', self.min_strain]
        if getattr(self, 'max_strain') is not None:
            self._parameters += ['-max', self.max_strain]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ElasticBilin(UniaxialMaterialBase):
    """
    The ElasticBilin UniaxialMaterial Class
    
    This command is used to construct an elastic bilinear uniaxial material object. Unlike all other bilinear materials,
    the unloading curve follows the loading curve exactly.
    """
    op_type = 'ElasticBilin'

    def __init__(self, osi, ep1, ep2, eps_p2, en1: float=None, en2: float=None, eps_n2: float=None):
        """
        Initial method for ElasticBilin

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ep1: float
            Tangent in tension for stains: 0 <= strains <=    ``epsp2``
        ep2: float
            Tangent when material in tension with strains >    ``epsp2``
        eps_p2: float
            Strain at which material changes tangent in tension.
        en1: float (default=True), optional
            Optional, default =    ``ep1``. tangent in compression for stains: 0 < strains <=    ``epsn2``
        en2: float (default=True), optional
            Optional, default =    ``ep2``. tangent in compression with strains <    ``epsn2``
        eps_n2: float (default=True), optional
            Optional, default = ``-epsp2``. strain at which material changes tangent in compression.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ElasticBilin(osi, ep1=1.0, ep2=1.0, eps_p2=1.0, en1=None, en2=None, eps_n2=None)
        """
        self.osi = osi
        self.ep1 = float(ep1)
        self.ep2 = float(ep2)
        self.eps_p2 = float(eps_p2)
        if en1 is None:
            self.en1 = None
        else:
            self.en1 = float(en1)
        if en2 is None:
            self.en2 = None
        else:
            self.en2 = float(en2)
        if eps_n2 is None:
            self.eps_n2 = None
        else:
            self.eps_n2 = float(eps_n2)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ep1, self.ep2, self.eps_p2]
        special_pms = ['en1', 'en2', 'eps_n2']
        packets = [False, False, False]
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


class ElasticMultiLinear(UniaxialMaterialBase):
    """
    The ElasticMultiLinear UniaxialMaterial Class
    
    This command is used to construct a multi-linear elastic uniaxial material object. The nonlinear stress-strain
    relationship is given by a multi-linear curve that is define by a set of points. The behavior is nonlinear but it
    is elastic. This means that the material loads and unloads along the same curve, and no energy is dissipated.
    The slope given by the last two specified points on the positive strain axis is extrapolated to infinite
    positive strain. Similarly, the slope given by the last two specified points on the negative strain
    axis is extrapolated to infinite negative strain. The number of provided strain points needs to be
    equal to the number of provided stress points.
    """
    op_type = 'ElasticMultiLinear'

    def __init__(self, osi, eta=0.0, strain: list=None, stress: list=None):
        """
        Initial method for ElasticMultiLinear

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        eta: float, optional
            Damping tangent (optional, default=0.0)
        strain: list, optional
            List of strain points along stress-strain curve
        stress: list, optional
            List of stress points along stress-strain curve

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> strain = [1.0, 1.0]
        >>> stress = [1.0, 1.0]
        >>> o3.uniaxial_material.ElasticMultiLinear(osi, eta=0.0, strain=strain, stress=stress)
        """
        self.osi = osi
        self.eta = float(eta)
        self.strain = strain
        self.stress = stress
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.eta]
        if getattr(self, 'strain') is not None:
            self._parameters += ['-strain', *self.strain]
        if getattr(self, 'stress') is not None:
            self._parameters += ['-stress', *self.stress]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class MultiLinear(UniaxialMaterialBase):
    """
    The MultiLinear UniaxialMaterial Class
    
    This command is used to construct a uniaxial multilinear material object.
    """
    op_type = 'MultiLinear'

    def __init__(self, osi, pts):
        """
        Initial method for MultiLinear

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        pts: list
            A list of strain and stress points ``pts = [strain1, stress1, strain2, stress2, ..., ]``

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> pts = [0.01, 1.0, 0.02, 2.0]
        >>> o3.uniaxial_material.MultiLinear(osi, pts=pts)
        """
        self.osi = osi
        self.pts = pts
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, *self.pts]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class InitStrainMaterial(UniaxialMaterialBase):
    """
    The InitStrainMaterial UniaxialMaterial Class
    
    This command is used to construct an Initial Strain material object. The stress-strain behaviour for this material
    is defined by another material. Initial Strain Material enables definition of initial strains for the material under
    consideration. The stress that corresponds to the initial strain will be calculated from the other material.
    """
    op_type = 'InitStrainMaterial'

    def __init__(self, osi, other, init_strain):
        """
        Initial method for InitStrainMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the other material
        init_strain: float
            Initial strain

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.ModIMKPinching(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, fpr_pos=1.0, fpr_neg=1.0, a_pinch=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)
        >>> o3.uniaxial_material.InitStrainMaterial(osi, other=other, init_strain=1.0)
        """
        self.osi = osi
        self.other = other
        self.init_strain = float(init_strain)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.init_strain]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class InitStressMaterial(UniaxialMaterialBase):
    """
    The InitStressMaterial UniaxialMaterial Class
    
    This command is used to construct an Initial Stress material object. The stress-strain behaviour for this material
    is defined by another material. Initial Stress Material enables definition of initial stress for the material under
    consideration. The strain that corresponds to the initial stress will be calculated from the other material.
    """
    op_type = 'InitStressMaterial'

    def __init__(self, osi, other, init_stress):
        """
        Initial method for InitStressMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            Object of the other material
        init_stress: float
            Initial stress

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.ModIMKPinching(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0,
        >>>                                             fpr_pos=1.0, fpr_neg=1.0, a_pinch=1.0, lamda_s=1.0, lamda_c=1.0,
        >>>                                             lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0,
        >>>                                             theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0,
        >>>                                             theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0,
        >>>                                             theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)
        >>> o3.uniaxial_material.InitStressMaterial(osi, other=other, init_stress=-1.0)
        """
        self.osi = osi
        self.other = other
        self.init_stress = float(init_stress)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.other.tag, self.init_stress]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_f0(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'F0', value, ele, eles)


class PathIndependent(UniaxialMaterialBase):
    """
    The PathIndependent UniaxialMaterial Class
    
    This command is to create a PathIndependent material
    """
    op_type = 'PathIndependent'

    def __init__(self, osi, other):
        """
        Initial method for PathIndependent

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        other: obj
            A pre-defined material

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> other = o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)
        >>> o3.uniaxial_material.PathIndependent(osi, other=other)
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


class ECC01(UniaxialMaterialBase):
    """
    The ECC01 UniaxialMaterial Class
    
    This command is used to construct a uniaxial Engineered Cementitious Composites (ECC)material object based on the
    ECC material model of Han, et al. (see references). Reloading in tension and compression is linear.
    """
    op_type = 'ECC01'

    def __init__(self, osi, sigt0, epst0, sigt1, epst1, epst2, sigc0, epsc0, epsc1, alpha_t1, alpha_t2, alpha_c, alpha_cu, beta_t, beta_c):
        """
        Initial method for ECC01

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        sigt0: float
            Tensile cracking stress
        epst0: float
            Strain at tensile cracking stress
        sigt1: float
            Peak tensile stress
        epst1: float
            Strain at peak tensile stress
        epst2: float
            Ultimate tensile strain
        sigc0: float
            Compressive strength (see notes)
        epsc0: float
            Strain at compressive strength (see notes)
        epsc1: float
            Ultimate compressive strain (see notes)
        alpha_t1: float
            Exponent of the unloading curve in tensile strain hardening region
        alpha_t2: float
            Exponent of the unloading curve in tensile softening region
        alpha_c: float
            Exponent of the unloading curve in the compressive softening
        alpha_cu: float
            Exponent of the compressive softening curve (use 1 for linear softening)
        beta_t: float
            Parameter to determine permanent strain in tension
        beta_c: float
            Parameter to determine permanent strain in compression

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ECC01(osi, sigt0=1.0, epst0=1.0, sigt1=1.0, epst1=1.0, epst2=1.0, sigc0=1.0, epsc0=1.0, epsc1=1.0, alpha_t1=1.0, alpha_t2=1.0, alpha_c=1.0, alpha_cu=1.0, beta_t=1.0, beta_c=1.0)
        """
        self.osi = osi
        self.sigt0 = float(sigt0)
        self.epst0 = float(epst0)
        self.sigt1 = float(sigt1)
        self.epst1 = float(epst1)
        self.epst2 = float(epst2)
        self.sigc0 = float(sigc0)
        self.epsc0 = float(epsc0)
        self.epsc1 = float(epsc1)
        self.alpha_t1 = float(alpha_t1)
        self.alpha_t2 = float(alpha_t2)
        self.alpha_c = float(alpha_c)
        self.alpha_cu = float(alpha_cu)
        self.beta_t = float(beta_t)
        self.beta_c = float(beta_c)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.sigt0, self.epst0, self.sigt1, self.epst1, self.epst2, self.sigc0, self.epsc0, self.epsc1, self.alpha_t1, self.alpha_t2, self.alpha_c, self.alpha_cu, self.beta_t, self.beta_c]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SelfCentering(UniaxialMaterialBase):
    """
    The SelfCentering UniaxialMaterial Class
    
    This command is used to construct a uniaxial self-centering (flag-shaped) material object with optional
    non-recoverable slip behaviour and an optional stiffness increase at high strains (bearing behaviour).
    """
    op_type = 'SelfCentering'

    def __init__(self, osi, k1, k2, sig_act, beta, eps_slip=0, eps_bear=0, r_bear: float=None):
        """
        Initial method for SelfCentering

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k1: float
            Initial stiffness
        k2: float
            Post-activation stiffness (0<   ``k2``<   ``k1``)
        sig_act: float
            Forward activation stress/force
        beta: float
            Ratio of forward to reverse activation stress/force
        eps_slip: float, optional
            Slip strain/deformation (if    ``epsslip`` = 0, there will be no slippage)
        eps_bear: float, optional
            Bearing strain/deformation (if    ``epsbear`` = 0, there will be no bearing)
        r_bear: float (default=True), optional
            Ratio of bearing stiffness to initial stiffness    ``k1``

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SelfCentering(osi, k1=1.0, k2=1.0, sig_act=1.0, beta=1.0, eps_slip=0, eps_bear=0, r_bear=None)
        """
        self.osi = osi
        self.k1 = float(k1)
        self.k2 = float(k2)
        self.sig_act = float(sig_act)
        self.beta = float(beta)
        self.eps_slip = float(eps_slip)
        self.eps_bear = float(eps_bear)
        if r_bear is None:
            self.r_bear = None
        else:
            self.r_bear = float(r_bear)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k1, self.k2, self.sig_act, self.beta, self.eps_slip, self.eps_bear]
        special_pms = ['r_bear']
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


class Viscous(UniaxialMaterialBase):
    """
    The Viscous UniaxialMaterial Class
    
    This command is used to construct a uniaxial viscous material object. stress =C(strain-rate)^alpha
    """
    op_type = 'Viscous'

    def __init__(self, osi, big_c, alpha):
        """
        Initial method for Viscous

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        big_c: float
            Damping coeficient
        alpha: float
            Power factor (=1 means linear damping)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Viscous(osi, big_c=1.0, alpha=1.0)
        """
        self.osi = osi
        self.big_c = float(big_c)
        self.alpha = float(alpha)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.big_c, self.alpha]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_c(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'C', value, ele, eles)

    def set_alpha(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Alpha', value, ele, eles)

    def set_min_vel(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'minVel', value, ele, eles)


class BoucWen(UniaxialMaterialBase):
    """
    The BoucWen UniaxialMaterial Class
    
    This command is used to construct a uniaxial Bouc-Wen smooth hysteretic material object. This material model is an
    extension of the original Bouc-Wen model that includes stiffness and strength degradation (Baber and Noori (1985)).
    """
    op_type = 'BoucWen'

    def __init__(self, osi, alpha, ko, n, gamma, beta, ao, delta_a, delta_nu, delta_eta):
        """
        Initial method for BoucWen

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        alpha: float
            Ratio of post-yield stiffness to the initial elastic stiffenss (0< alpha <1)
        ko: float
            Initial elastic stiffness
        n: float
            Parameter that controls transition from linear to nonlinear range (as n increases the transition becomes
            sharper; n is usually grater or equal to 1)
        gamma: float
            Parameters that control shape of hysteresis loop; depending on the values of gamma and beta softening,
            hardening or quasi-linearity can be simulated (look at the notes)
        beta: float
            Parameters that control shape of hysteresis loop; depending on the values of gamma and beta softening,
            hardening or quasi-linearity can be simulated (look at the notes)
        ao: float
            Parameters that control tangent stiffness
        delta_a: float
            Parameters that control tangent stiffness
        delta_nu: float
            Parameters that control material degradation
        delta_eta: float
            Parameters that control material degradation

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.BoucWen(osi, alpha=1.0, ko=1.0, n=1.0, gamma=1.0, beta=1.0, ao=1.0, delta_a=1.0, delta_nu=1.0, delta_eta=1.0)
        """
        self.osi = osi
        self.alpha = float(alpha)
        self.ko = float(ko)
        self.n = float(n)
        self.gamma = float(gamma)
        self.beta = float(beta)
        self.ao = float(ao)
        self.delta_a = float(delta_a)
        self.delta_nu = float(delta_nu)
        self.delta_eta = float(delta_eta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.alpha, self.ko, self.n, self.gamma, self.beta, self.ao, self.delta_a, self.delta_nu, self.delta_eta]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_alpha(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'alpha', value, ele, eles)

    def set_ko(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'ko', value, ele, eles)

    def set_n(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'n', value, ele, eles)

    def set_gamma(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'gamma', value, ele, eles)

    def set_beta(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'beta', value, ele, eles)

    def set_ao(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'Ao', value, ele, eles)

    def set_delta_a(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'deltaA', value, ele, eles)

    def set_delta_nu(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'deltaNu', value, ele, eles)

    def set_delta_eta(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'deltaEta', value, ele, eles)


class BWBN(UniaxialMaterialBase):
    """
    The BWBN UniaxialMaterial Class
    
    This command is used to construct a uniaxial Bouc-Wen pinching hysteretic material object. This material model is an
    extension of the original Bouc-Wen model that includes pinching (Baber and Noori (1986) and Foliente (1995)).
    """
    op_type = 'BWBN'

    def __init__(self, osi, alpha, ko, n, gamma, beta, ao, q, zetas, p, shi, delta_shi, lamb, tol, max_iter):
        """
        Initial method for BWBN

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        alpha: float
            Ratio of post-yield stiffness to the initial elastic stiffenss (0< alpha <1)
        ko: float
            Initial elastic stiffness
        n: float
            Parameter that controls transition from linear to nonlinear range (as n increases the transition becomes
            sharper; n is usually grater or equal to 1)
        gamma: float
            Parameters that control shape of hysteresis loop; depending on the values of gamma and beta softening,
            hardening or quasi-linearity can be simulated (look at the boucwen material)
        beta: float
            Parameters that control shape of hysteresis loop; depending on the values of gamma and beta softening,
            hardening or quasi-linearity can be simulated (look at the boucwen material)
        ao: float
            Parameter that controls tangent stiffness
        q: float
            Parameters that control pinching
        zetas: float
            Parameters that control pinching
        p: float
            Parameters that control pinching
        shi: float
            Parameters that control pinching
        delta_shi: float
            Parameters that control pinching
        lamb: float
            Parameters that control pinching
        tol: float
            Tolerance
        max_iter: int
            Maximum iterations

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.BWBN(osi, alpha=0.05, ko=100.0, n=2.0, gamma=0.5, beta=0.5, ao=1.0, q=0.1, zetas=0.9, p=1.0, shi=0.1, delta_shi=0.01, lamb=0.5, tol=1e-08, max_iter=20)
        """
        self.osi = osi
        self.alpha = float(alpha)
        self.ko = float(ko)
        self.n = float(n)
        self.gamma = float(gamma)
        self.beta = float(beta)
        self.ao = float(ao)
        self.q = float(q)
        self.zetas = float(zetas)
        self.p = float(p)
        self.shi = float(shi)
        self.delta_shi = float(delta_shi)
        self.lamb = float(lamb)
        self.tol = float(tol)
        self.max_iter = int(max_iter)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.alpha, self.ko, self.n, self.gamma, self.beta, self.ao, self.q, self.zetas, self.p, self.shi, self.delta_shi, self.lamb, self.tol, self.max_iter]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class AxialSp(UniaxialMaterialBase):
    """
    The AxialSp UniaxialMaterial Class
    
    This command is used to construct a uniaxial AxialSp material object. This material model produces axial
    stress-strain curve of elastomeric bearings.
    """
    op_type = 'AxialSp'

    def __init__(self, osi, sce, fty, fcy, bte, bty, bcy, fcr):
        """
        Initial method for AxialSp

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        sce: float
            Compressive modulus
        fty: float
            Yield stress under tension (   ``fty``) and compression (   ``fcy``) (see note 1)
        fcy: float
            Yield stress under tension (   ``fty``) and compression (   ``fcy``) (see note 1)
        bte: float
            Reduction rate for tensile elastic range (   ``bte``), tensile yielding (   ``bty``) and compressive
            yielding (   ``bcy``) (see note 1)
        bty: float
            Reduction rate for tensile elastic range (   ``bte``), tensile yielding (   ``bty``) and compressive
            yielding (   ``bcy``) (see note 1)
        bcy: float
            Reduction rate for tensile elastic range (   ``bte``), tensile yielding (   ``bty``) and compressive
            yielding (   ``bcy``) (see note 1)
        fcr: float
            Target point stress (see note 1)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.AxialSp(osi, sce=1.0, fty=1.0, fcy=1.0, bte=1.0, bty=1.0, bcy=1.0, fcr=1.0)
        """
        self.osi = osi
        self.sce = float(sce)
        self.fty = float(fty)
        self.fcy = float(fcy)
        self.bte = float(bte)
        self.bty = float(bty)
        self.bcy = float(bcy)
        self.fcr = float(fcr)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.sce, self.fty, self.fcy, self.bte, self.bty, self.bcy, self.fcr]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class AxialSpHD(UniaxialMaterialBase):
    """
    The AxialSpHD UniaxialMaterial Class
    
    This command is used to construct a uniaxial AxialSpHD material object. This material model produces axial
    stress-strain curve of elastomeric bearings including hardening behavior.
    """
    op_type = 'AxialSpHD'

    def __init__(self, osi, sce, fty, fcy, bte, bty, bth, bcy, fcr, ath):
        """
        Initial method for AxialSpHD

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        sce: float
            Compressive modulus
        fty: float
            Yield stress under tension (``fty``) and compression (``fcy``) (see note 1)
        fcy: float
            Yield stress under tension (``fty``) and compression (``fcy``) (see note 1)
        bte: float
            Reduction rate for tensile elastic range (``bte``), tensile yielding (``bty``), tensile hardening (  
            ``bth``) and compressive yielding (``bcy``) (see note 1)
        bty: float
            Reduction rate for tensile elastic range (``bte``), tensile yielding (``bty``), tensile hardening (  
            ``bth``) and compressive yielding (``bcy``) (see note 1)
        bth: float
            Reduction rate for tensile elastic range (``bte``), tensile yielding (``bty``), tensile hardening (  
            ``bth``) and compressive yielding (``bcy``) (see note 1)
        bcy: float
            Reduction rate for tensile elastic range (``bte``), tensile yielding (``bty``), tensile hardening (  
            ``bth``) and compressive yielding (``bcy``) (see note 1)
        fcr: float
            Target point stress (see note 1)
        ath: float
            Hardening strain ratio to yield strain

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.AxialSpHD(osi, sce=1.0, fty=1.0, fcy=1.0, bte=1.0, bty=1.0, bth=1.0, bcy=1.0, fcr=1.0, ath=1.0)
        """
        self.osi = osi
        self.sce = float(sce)
        self.fty = float(fty)
        self.fcy = float(fcy)
        self.bte = float(bte)
        self.bty = float(bty)
        self.bth = float(bth)
        self.bcy = float(bcy)
        self.fcr = float(fcr)
        self.ath = float(ath)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.sce, self.fty, self.fcy, self.bte, self.bty, self.bth, self.bcy, self.fcr, self.ath]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class CFSWSWP(UniaxialMaterialBase):
    """
    The CFSWSWP UniaxialMaterial Class
    
    This command is used to construct a uniaxialMaterial model that simulates the hysteresis response (Shear
    strength-Lateral displacement) of a wood-sheathed cold-formed steel shear wall panel (CFS-SWP). The
    hysteresis model has smooth curves and takes into account the strength and stiffness degradation,
    as well as pinching effect.This uniaxialMaterial gives results in Newton and Meter units, for
    strength and displacement, respectively.
    """
    op_type = 'CFSWSWP'

    def __init__(self, osi, height, width, fut, tf, ife, ifi, ts, np, ds, vs, sc, nc, otype, opening_area, opening_length):
        """
        Initial method for CFSWSWP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        height: float
            Swp's height (mm)
        width: float
            Swp's width (mm)
        fut: float
            Tensile strength of framing members (mpa)
        tf: float
            Framing thickness (mm)
        ife: float
            Moment of inertia of the double end-stud (mm4)
        ifi: float
            Moment of inertia of the intermediate stud (mm4)
        ts: float
            Sheathing thickness (mm)
        np: float
            Sheathing number (one or two sides sheathed)
        ds: float
            Screws diameter (mm)
        vs: float
            Screws shear strength (n)
        sc: float
            Screw spacing on the swp perimeter (mm)
        nc: float
            Total number of screws located on the swp perimeter
        otype: int
            Integer identifier used to define wood sheathing type (dfp=1, osb=2, csp=3)
        opening_area: float
            Total area of openings (mm2)
        opening_length: float
            Cumulative length of openings (mm)

        Examples
        --------
        >>> import o3seespy as o3
        >>> # Example is currently not working
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.CFSWSWP(osi, height=1.0, width=1.0, fut=1.0, tf=1.0, ife=1.0, ifi=1.0, ts=1.0, np=1.0, ds=1.0, vs=1.0, sc=1.0, nc=1.0, otype=1, opening_area=1.0, opening_length=1.0)
        """
        self.osi = osi
        self.height = float(height)
        self.width = float(width)
        self.fut = float(fut)
        self.tf = float(tf)
        self.ife = float(ife)
        self.ifi = float(ifi)
        self.ts = float(ts)
        self.np = float(np)
        self.ds = float(ds)
        self.vs = float(vs)
        self.sc = float(sc)
        self.nc = float(nc)
        self.otype = int(otype)
        self.opening_area = float(opening_area)
        self.opening_length = float(opening_length)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.height, self.width, self.fut, self.tf, self.ife, self.ifi, self.ts, self.np, self.ds, self.vs, self.sc, self.nc, self.otype, self.opening_area, self.opening_length]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class CFSSSWP(UniaxialMaterialBase):
    """
    The CFSSSWP UniaxialMaterial Class
    
    This command is used to construct a uniaxialMaterial model that simulates the hysteresis response (Shear
    strength-lateral Displacement) of a Steel-Sheathed Cold-Formed Steel Shear Wall Panel (CFS-SWP). The
    hysteresis model has smooth curves and takes into account the strength and stiffness degradation,
    as well as pinching effect.This uniaxialMaterial gives results in Newton and Meter units, for
    strength and displacement, respectively.
    """
    op_type = 'CFSSSWP'

    def __init__(self, osi, height, width, fuf, fyf, tf, af, fus, fys, ts, np, ds, vs, sc, dt, opening_area, opening_length):
        """
        Initial method for CFSSSWP

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        height: float
            Swp's height (mm)
        width: float
            Swp's width (mm)
        fuf: float
            Tensile strength of framing members (mpa)
        fyf: float
            Yield strength of framing members (mpa)
        tf: float
            Framing thickness (mm)
        af: float
            Framing cross section area (mm2)
        fus: float
            Tensile strength of steel sheet sheathing (mpa)
        fys: float
            Yield strength of steel sheet sheathing (mpa)
        ts: float
            Sheathing thickness (mm)
        np: float
            Sheathing number (one or two sides sheathed)
        ds: float
            Screws diameter (mm)
        vs: float
            Screws shear strength (n)
        sc: float
            Screw spacing on the swp perimeter (mm)
        dt: float
            Anchor bolt's diameter (mm)
        opening_area: float
            Total area of openings (mm2)
        opening_length: float
            Cumulative length of openings (mm)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.CFSSSWP(osi, height=1.0, width=1.0, fuf=1.0, fyf=1.0, tf=1.0, af=1.0, fus=1.0, fys=1.0, ts=1.0, np=1.0, ds=1.0, vs=1.0, sc=1.0, dt=1.0, opening_area=1.0, opening_length=1.0)
        """
        self.osi = osi
        self.height = float(height)
        self.width = float(width)
        self.fuf = float(fuf)
        self.fyf = float(fyf)
        self.tf = float(tf)
        self.af = float(af)
        self.fus = float(fus)
        self.fys = float(fys)
        self.ts = float(ts)
        self.np = float(np)
        self.ds = float(ds)
        self.vs = float(vs)
        self.sc = float(sc)
        self.dt = float(dt)
        self.opening_area = float(opening_area)
        self.opening_length = float(opening_length)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.height, self.width, self.fuf, self.fyf, self.tf, self.af, self.fus, self.fys, self.ts, self.np, self.ds, self.vs, self.sc, self.dt, self.opening_area, self.opening_length]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Bilin02(UniaxialMaterialBase):
    """
    The Bilin02 UniaxialMaterial Class
    
    This command is used to construct a Bilin02 material, a modified Ibarra-Medina-Krawinkler deterioration model with
    bilinear hysteretic response. It has been replaced by IMKBilin in OpenSees.
    """
    op_type = 'Bilin02'

    def __init__(self, osi, k0, as_plus, as_neg, my_plus, my_neg, lamda_s, lamda_d, lamda_a, lamda_k, c_s, c_d, c_a, c_k, theta_p_plus, theta_p_neg, theta_pc_plus, theta_pc_neg, k_pos, k_neg, theta_u_plus, theta_u_neg, pd_plus, pd_neg, n_factor=None):
        """
        Initial method for Bilin02

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k0: float
            Elastic stiffness
        as_plus: float
            Strain hardening ratio for positive loading direction
        as_neg: float
            Strain hardening ratio for negative loading direction
        my_plus: float
            Effective yield strength for positive loading direction
        my_neg: float
            Effective yield strength for negative loading direction (negative value)
        lamda_s: float
            Cyclic deterioration parameter for strength deterioration (set to 0 to disable this mode)
        lamda_d: float
            Cyclic deterioration parameter for post-capping strength deterioration (set to 0 to disable this mode)
        lamda_a: float
            Cyclic deterioration parameter for accelerated reloading stiffness deterioration (set to 0 to disable this
            mode)
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration (set to 0 to disable this mode)
        c_s: float
            Rate of strength deterioration
        c_d: float
            Rate of post-capping strength deterioration
        c_a: float
            Rate of accelerated reloading deterioration
        c_k: float
            Rate of unloading stiffness deterioration
        theta_p_plus: float
            Pre-capping rotation for positive loading direction
        theta_p_neg: float
            Pre-capping rotation for negative loading direction (positive value)
        theta_pc_plus: float
            Post-capping rotation for positive loading direction
        theta_pc_neg: float
            Post-capping rotation for negative loading direction (positive value)
        k_pos: float
            Residual strength ratio for positive loading direction
        k_neg: float
            Residual strength ratio for negative loading direction (positive value)
        theta_u_plus: float
            Ultimate rotation capacity for positive loading direction
        theta_u_neg: float
            Ultimate rotation capacity for negative loading direction (positive value)
        pd_plus: float
            Rate of cyclic deterioration in the positive loading direction (use 1.0 for symmetric response)
        pd_neg: float
            Rate of cyclic deterioration in the negative loading direction (use 1.0 for symmetric response)
        n_factor: float, optional
            Elastic stiffness amplification factor, mainly for use with concentrated plastic hinge elements (optional)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Bilin02(osi, k0=10000.0, as_plus=0.03, as_neg=0.03, my_plus=100.0, my_neg=-100.0, lamda_s=0.5, lamda_d=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_d=1.0, c_a=1.0, c_k=1.0, theta_p_plus=0.025, theta_p_neg=0.025, theta_pc_plus=0.2, theta_pc_neg=0.2, k_pos=0.2, k_neg=0.2, theta_u_plus=0.4, theta_u_neg=0.4, pd_plus=1.0, pd_neg=1.0)
        """
        self.osi = osi
        self.k0 = float(k0)
        self.as_plus = float(as_plus)
        self.as_neg = float(as_neg)
        self.my_plus = float(my_plus)
        self.my_neg = float(my_neg)
        self.lamda_s = float(lamda_s)
        self.lamda_d = float(lamda_d)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_d = float(c_d)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.theta_p_plus = float(theta_p_plus)
        self.theta_p_neg = float(theta_p_neg)
        self.theta_pc_plus = float(theta_pc_plus)
        self.theta_pc_neg = float(theta_pc_neg)
        self.k_pos = float(k_pos)
        self.k_neg = float(k_neg)
        self.theta_u_plus = float(theta_u_plus)
        self.theta_u_neg = float(theta_u_neg)
        self.pd_plus = float(pd_plus)
        self.pd_neg = float(pd_neg)
        if n_factor is None:
            self.n_factor = None
        else:
            self.n_factor = float(n_factor)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k0, self.as_plus, self.as_neg, self.my_plus, self.my_neg, self.lamda_s, self.lamda_d, self.lamda_a, self.lamda_k, self.c_s, self.c_d, self.c_a, self.c_k, self.theta_p_plus, self.theta_p_neg, self.theta_pc_plus, self.theta_pc_neg, self.k_pos, self.k_neg, self.theta_u_plus, self.theta_u_neg, self.pd_plus, self.pd_neg]
        if self.n_factor is not None:
            self._parameters.append(self.n_factor)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class BoucWenInfill(UniaxialMaterialBase):
    """
    The BoucWenInfill UniaxialMaterial Class
    
    This command is used to construct the uniaxial BoucWenInfill material producing smooth hysteretic loops with
    stiffness and strength degradation and pinching effect. The pinching formulation is particularly suitable to
    simulate the behavior of infill panels and masonry walls.
    """
    op_type = 'BoucWenInfill'

    def __init__(self, osi, mass, alpha, beta0, eta0, n, k, xy, deltak, deltaf, psi, zs, a_s, epsp, tol, max_iter):
        """
        Initial method for BoucWenInfill

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        mass: float
            Mass of the system
        alpha: float
            Ratio of post-yield stiffness to the initial elastic stiffness (0 < alpha < 1)
        beta0: float
            Parameter that controls the shape of the hysteresis loop
        eta0: float
            Parameter that controls the shape of the hysteresis loop (-1 < eta0 < 1)
        n: float
            Parameter that controls the transition from linear to nonlinear range
        k: float
            Initial elastic stiffness
        xy: float
            Yielding displacement of the system
        deltak: float
            Parameter that controls stiffness degradation
        deltaf: float
            Parameter that controls strength degradation
        psi: float
            Parameter that controls the rate of stiffness degradation
        zs: float
            Parameter that controls the extension of pinching along z-axis
        a_s: float
            Parameter that controls the extension of pinching along x-axis
        epsp: float
            Pinching activation energy
        tol: float
            Tolerance in each integration step
        max_iter: int
            Maximum number of iterations for each integration step

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.BoucWenInfill(osi, mass=1.0, alpha=0.06, beta0=0.25, eta0=0.1, n=1.2, k=65.0, xy=1.0, deltak=0.005, deltaf=0.005, psi=0.001, zs=0.01, a_s=5.0, epsp=10000.0, tol=1e-06, max_iter=1000)
        """
        self.osi = osi
        self.mass = float(mass)
        self.alpha = float(alpha)
        self.beta0 = float(beta0)
        self.eta0 = float(eta0)
        self.n = float(n)
        self.k = float(k)
        self.xy = float(xy)
        self.deltak = float(deltak)
        self.deltaf = float(deltaf)
        self.psi = float(psi)
        self.zs = float(zs)
        self.a_s = float(a_s)
        self.epsp = float(epsp)
        self.tol = float(tol)
        self.max_iter = int(max_iter)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.mass, self.alpha, self.beta0, self.eta0, self.n, self.k, self.xy, self.deltak, self.deltaf, self.psi, self.zs, self.a_s, self.epsp, self.tol, self.max_iter]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class BoucWenOriginal(UniaxialMaterialBase):
    """
    The BoucWenOriginal UniaxialMaterial Class
    
    This command is used to construct a uniaxial Bouc-Wen material object with the original formulation of the Bouc-Wen
    model, using a Newton-Raphson scheme to solve for the hysteretic variable.
    """
    op_type = 'BoucWenOriginal'

    def __init__(self, osi, ei, fy, alpha_l, alpha_nl=0.0, mu=2.0, eta=1.0, beta=0.5, gamma=0.5, tol=1e-08, max_iter=25):
        """
        Initial method for BoucWenOriginal

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ei: float
            Initial elastic stiffness
        fy: float
            Yield force or stress
        alpha_l: float
            Ratio of the linear post-yield stiffness to the initial stiffness
        alpha_nl: float, optional
            Ratio of the nonlinear post-yield stiffness to the initial stiffness (default=0.0)
        mu: float, optional
            Hysteretic shape parameter (default=2.0)
        eta: float, optional
            Hysteretic shape parameter (default=1.0)
        beta: float, optional
            Hysteretic shape parameter (default=0.5)
        gamma: float, optional
            Hysteretic shape parameter (default=0.5)
        tol: float, optional
            Tolerance for the Newton-Raphson scheme (default=1e-8)
        max_iter: int, optional
            Maximum number of iterations for the Newton-Raphson scheme (default=25)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.BoucWenOriginal(osi, ei=10000.0, fy=100.0, alpha_l=0.02, alpha_nl=0.0, mu=2.0, eta=1.0, beta=0.5, gamma=0.5, tol=1e-08, max_iter=25)
        """
        self.osi = osi
        self.ei = float(ei)
        self.fy = float(fy)
        self.alpha_l = float(alpha_l)
        self.alpha_nl = float(alpha_nl)
        self.mu = float(mu)
        self.eta = float(eta)
        self.beta = float(beta)
        self.gamma = float(gamma)
        self.tol = float(tol)
        self.max_iter = int(max_iter)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ei, self.fy, self.alpha_l, self.alpha_nl, self.mu, self.eta, self.beta, self.gamma, self.tol, self.max_iter]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class HystereticAsym(UniaxialMaterialBase):
    """
    The HystereticAsym UniaxialMaterial Class
    
    This command is used to construct the uniaxial HystereticAsym material producing smooth hysteretic loops with
    hardening, softening and asymmetry. It works as a smooth bilinear model whose response is modulated by nonlinear
    functions.
    """
    op_type = 'HystereticAsym'

    def __init__(self, osi, ka, kb, fo, beta1, beta2, gamma, use_alpha=False):
        """
        Initial method for HystereticAsym

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ka: float
            Tangent stiffness of the initial "elastic" part of the loop
        kb: float
            Tangent stiffness at zero displacement/strain (must be less than ka)
        fo: float
            Hysteresis force/stress at zero displacement/strain (or alpha if use_alpha is True)
        beta1: float
            Parameter governing hardening/softening behavior and asymmetry
        beta2: float
            Parameter governing hardening/softening behavior and asymmetry
        gamma: float
            Parameter governing hardening/softening behavior and asymmetry
        use_alpha: bool, optional
            If True the third parameter (fo) is taken as alpha instead of fo

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.HystereticAsym(osi, ka=5.0, kb=0.5, fo=0.45, beta1=1.5, beta2=1.0, gamma=0.3)
        """
        self.osi = osi
        self.ka = float(ka)
        self.kb = float(kb)
        self.fo = float(fo)
        self.beta1 = float(beta1)
        self.beta2 = float(beta2)
        self.gamma = float(gamma)
        self.use_alpha = bool(use_alpha)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ka, self.kb, self.fo, self.beta1, self.beta2, self.gamma]
        if self.use_alpha:
            self._parameters.append('-alpha')
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class HystereticPoly(UniaxialMaterialBase):
    """
    The HystereticPoly UniaxialMaterial Class
    
    This command is used to construct the uniaxial HystereticPoly material producing smooth hysteretic loops and local
    maxima/minima. It is based on a polynomial formulation of its tangent stiffness.
    """
    op_type = 'HystereticPoly'

    def __init__(self, osi, ka, kb, alpha, beta1, beta2, delta=None):
        """
        Initial method for HystereticPoly

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ka: float
            Tangent stiffness of the initial "elastic" part of the loop
        kb: float
            Tangent stiffness of the asymptotic part of the loop (must be less than ka)
        alpha: float
            Parameter governing the amplitude of the loop (positive and not equal to 1)
        beta1: float
            Parameter governing the shape of the asymptotic region of the loop
        beta2: float
            Parameter governing the shape of the asymptotic region of the loop
        delta: float, optional
            Asymptotic tolerance (optional, default=1.0e-20)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.HystereticPoly(osi, ka=100.0, kb=10.0, alpha=20.0, beta1=-10.0, beta2=10.0, delta=1e-20)
        """
        self.osi = osi
        self.ka = float(ka)
        self.kb = float(kb)
        self.alpha = float(alpha)
        self.beta1 = float(beta1)
        self.beta2 = float(beta2)
        if delta is None:
            self.delta = None
        else:
            self.delta = float(delta)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ka, self.kb, self.alpha, self.beta1, self.beta2]
        if self.delta is not None:
            self._parameters.append(self.delta)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class HystereticSM(UniaxialMaterialBase):
    """
    The HystereticSM UniaxialMaterial Class
    
    This command is used to construct a uniaxial multilinear hysteretic material object with pinching of force and
    deformation, damage due to ductility and energy, and degraded unloading stiffness based on ductility. It is an
    extension of the Hysteretic material: the envelope can have 2 to 7 points and the positive and negative envelopes do
    not need the same number of points.
    """
    op_type = 'HystereticSM'

    def __init__(self, osi, pos_env, neg_env=None, pinch=None, damage=None, beta=None, deg_env=None, rot_y=None, defo_limit_states=None, force_limit_states=None, print_input=False, xy_order=False):
        """
        Initial method for HystereticSM

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        pos_env: list
            Stress and strain (or force and deformation) pairs of the positive envelope as a flat list [s1p, e1p, s2p,
            e2p, ...] (2 to 7 points, strain must be positive and increasing)
        neg_env: list, optional
            Stress and strain pairs of the negative envelope as a flat list [s1n, e1n, s2n, e2n, ...] (optional, up to 7
            points, strain must be negative and decreasing)
        pinch: list, optional
            Pinching factors [pinch_x, pinch_y] for strain and stress during reloading (optional)
        damage: list, optional
            Damage factors [damage1, damage2] due to ductility and energy (optional)
        beta: float, optional
            Power used to determine the degraded unloading stiffness based on ductility (optional, default=0.0)
        deg_env: list, optional
            Envelope-degradation factors [deg_env_p] or [deg_env_p, deg_env_n] (optional)
        rot_y: list, optional
            Values [rot_y_p] or [rot_y_p, rot_y_n] added to the first strain when computing ductility and energy
            (optional, only available in recent OpenSees versions)
        defo_limit_states: list, optional
            List of strain/deformation limits used to compute deformation DCRs (optional)
        force_limit_states: list, optional
            List of stress/force limits used to compute force DCRs (optional)
        print_input: bool, optional
            If True OpenSees prints the input values (optional)
        xy_order: bool, optional
            If True the envelope points are given as (strain, stress) instead of (stress, strain) (optional)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.HystereticSM(osi, pos_env=[100.0, 0.01, 150.0, 0.03, 120.0, 0.06], neg_env=[-100.0, -0.01, -150.0, -0.03, -120.0, -0.06], pinch=[0.5, 0.5], damage=[0.1, 0.1], beta=0.4)
        """
        self.osi = osi
        self.pos_env = [float(x) for x in pos_env]
        if neg_env is None:
            self.neg_env = None
        else:
            self.neg_env = [float(x) for x in neg_env]
        if pinch is None:
            self.pinch = None
        else:
            self.pinch = [float(x) for x in pinch]
        if damage is None:
            self.damage = None
        else:
            self.damage = [float(x) for x in damage]
        if beta is None:
            self.beta = None
        else:
            self.beta = float(beta)
        if deg_env is None:
            self.deg_env = None
        else:
            self.deg_env = [float(x) for x in deg_env]
        if rot_y is None:
            self.rot_y = None
        else:
            self.rot_y = [float(x) for x in rot_y]
        if defo_limit_states is None:
            self.defo_limit_states = None
        else:
            self.defo_limit_states = [float(x) for x in defo_limit_states]
        if force_limit_states is None:
            self.force_limit_states = None
        else:
            self.force_limit_states = [float(x) for x in force_limit_states]
        self.print_input = bool(print_input)
        self.xy_order = bool(xy_order)
        if len(self.pos_env) % 2 != 0 or not 4 <= len(self.pos_env) <= 14:
            raise ValueError('pos_env must contain between 2 and 7 (stress, strain) pairs')
        if self.neg_env is not None and (len(self.neg_env) % 2 != 0 or len(self.neg_env) > 14):
            raise ValueError('neg_env must contain between 1 and 7 (stress, strain) pairs')
        if self.pinch is not None and len(self.pinch) > 2:
            raise ValueError('pinch must contain at most two values (pinch_x, pinch_y)')
        if self.damage is not None and len(self.damage) > 2:
            raise ValueError('damage must contain at most two values (damage1, damage2)')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag]
        self._parameters += ['-posEnv'] + self.pos_env
        if self.neg_env is not None:
            self._parameters += ['-negEnv'] + self.neg_env
        if self.pinch is not None:
            self._parameters += ['-pinch'] + self.pinch
        if self.damage is not None:
            self._parameters += ['-damage'] + self.damage
        if self.beta is not None:
            self._parameters += ['-beta', self.beta]
        if self.deg_env is not None:
            self._parameters += ['-degEnv'] + self.deg_env
        if self.rot_y is not None:
            self._parameters += ['-rotY'] + self.rot_y
        if self.defo_limit_states is not None:
            self._parameters += ['-defoLimitStates'] + self.defo_limit_states
        if self.force_limit_states is not None:
            self._parameters += ['-forceLimitStates'] + self.force_limit_states
        if self.print_input:
            self._parameters.append('-printInput')
        if self.xy_order:
            self._parameters.append('-XYorder')
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class HystereticSmooth(UniaxialMaterialBase):
    """
    The HystereticSmooth UniaxialMaterial Class
    
    This command is used to construct the uniaxial HystereticSmooth material producing smooth hysteretic loops. It
    behaves as a sort of smoothed bilinear model.
    """
    op_type = 'HystereticSmooth'

    def __init__(self, osi, ka, kb, fbar, beta, use_alpha=False):
        """
        Initial method for HystereticSmooth

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ka: float
            Tangent stiffness of the initial "elastic" part of the loop
        kb: float
            Tangent stiffness at zero displacement/strain (must be less than ka)
        fbar: float
            Hysteresis force/stress at zero displacement/strain (or alpha if use_alpha is True)
        beta: float
            Parameter governing hardening/softening behavior
        use_alpha: bool, optional
            If True the third parameter (fbar) is taken as alpha instead of fbar

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.HystereticSmooth(osi, ka=5.0, kb=0.5, fbar=0.45, beta=-1.0)
        """
        self.osi = osi
        self.ka = float(ka)
        self.kb = float(kb)
        self.fbar = float(fbar)
        self.beta = float(beta)
        self.use_alpha = bool(use_alpha)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ka, self.kb, self.fbar, self.beta]
        if self.use_alpha:
            self._parameters.append('-alpha')
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class IMKBilin(UniaxialMaterialBase):
    """
    The IMKBilin UniaxialMaterial Class
    
    This command is used to construct a material with a hysteretic bilinear response based on the modified Ibarra-
    Medina-Krawinkler deterioration model. All parameters, in both loading directions, are specified as positive values.
    """
    op_type = 'IMKBilin'

    def __init__(self, osi, ke, dp_pos, dpc_pos, du_pos, fy_pos, fmax_fy_pos, fres_fy_pos, dp_neg, dpc_neg, du_neg, fy_neg, fmax_fy_neg, fres_fy_neg, lamda_s, lamda_c, lamda_k, c_s, c_c, c_k, d_pos, d_neg):
        """
        Initial method for IMKBilin

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ke: float
            Elastic stiffness
        dp_pos: float
            Pre-capping deformation in positive loading direction
        dpc_pos: float
            Post-capping deformation in positive loading direction
        du_pos: float
            Ultimate deformation in positive loading direction
        fy_pos: float
            Yield strength in positive loading direction
        fmax_fy_pos: float
            Maximum-to-yield strength ratio in positive loading direction
        fres_fy_pos: float
            Residual-to-yield strength ratio in positive loading direction
        dp_neg: float
            Pre-capping deformation in negative loading direction (positive value)
        dpc_neg: float
            Post-capping deformation in negative loading direction (positive value)
        du_neg: float
            Ultimate deformation in negative loading direction (positive value)
        fy_neg: float
            Yield strength in negative loading direction (positive value)
        fmax_fy_neg: float
            Maximum-to-yield strength ratio in negative loading direction
        fres_fy_neg: float
            Residual-to-yield strength ratio in negative loading direction
        lamda_s: float
            Cyclic deterioration parameter for yield strength deterioration
        lamda_c: float
            Cyclic deterioration parameter for post-capping stiffness deterioration
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration
        c_s: float
            Rate of yield strength deterioration
        c_c: float
            Rate of post-capping stiffness deterioration
        c_k: float
            Rate of unloading stiffness deterioration
        d_pos: float
            Rate of cyclic deterioration in the positive loading direction (0 < d_pos <= 1, use 1.0 for symmetric
            response)
        d_neg: float
            Rate of cyclic deterioration in the negative loading direction (0 < d_neg <= 1, use 1.0 for symmetric
            response)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.IMKBilin(osi, ke=10000.0, dp_pos=0.01, dpc_pos=0.05, du_pos=0.08, fy_pos=100.0, fmax_fy_pos=1.1, fres_fy_pos=0.1, dp_neg=0.01, dpc_neg=0.05, du_neg=0.08, fy_neg=100.0, fmax_fy_neg=1.1, fres_fy_neg=0.1, lamda_s=0.5, lamda_c=0.5, lamda_k=0.5, c_s=1.0, c_c=1.0, c_k=1.0, d_pos=1.0, d_neg=1.0)
        """
        self.osi = osi
        self.ke = float(ke)
        self.dp_pos = float(dp_pos)
        self.dpc_pos = float(dpc_pos)
        self.du_pos = float(du_pos)
        self.fy_pos = float(fy_pos)
        self.fmax_fy_pos = float(fmax_fy_pos)
        self.fres_fy_pos = float(fres_fy_pos)
        self.dp_neg = float(dp_neg)
        self.dpc_neg = float(dpc_neg)
        self.du_neg = float(du_neg)
        self.fy_neg = float(fy_neg)
        self.fmax_fy_neg = float(fmax_fy_neg)
        self.fres_fy_neg = float(fres_fy_neg)
        self.lamda_s = float(lamda_s)
        self.lamda_c = float(lamda_c)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_c = float(c_c)
        self.c_k = float(c_k)
        self.d_pos = float(d_pos)
        self.d_neg = float(d_neg)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ke, self.dp_pos, self.dpc_pos, self.du_pos, self.fy_pos, self.fmax_fy_pos, self.fres_fy_pos, self.dp_neg, self.dpc_neg, self.du_neg, self.fy_neg, self.fmax_fy_neg, self.fres_fy_neg, self.lamda_s, self.lamda_c, self.lamda_k, self.c_s, self.c_c, self.c_k, self.d_pos, self.d_neg]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class IMKPeakOriented(UniaxialMaterialBase):
    """
    The IMKPeakOriented UniaxialMaterial Class
    
    This command is used to construct a material with a peak-oriented hysteretic response based on the modified Ibarra-
    Medina-Krawinkler deterioration model. All parameters, in both loading directions, are specified as positive values.
    """
    op_type = 'IMKPeakOriented'

    def __init__(self, osi, ke, dp_pos, dpc_pos, du_pos, fy_pos, fmax_fy_pos, fres_fy_pos, dp_neg, dpc_neg, du_neg, fy_neg, fmax_fy_neg, fres_fy_neg, lamda_s, lamda_c, lamda_a, lamda_k, c_s, c_c, c_a, c_k, d_pos, d_neg):
        """
        Initial method for IMKPeakOriented

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ke: float
            Elastic stiffness
        dp_pos: float
            Pre-capping deformation in positive loading direction
        dpc_pos: float
            Post-capping deformation in positive loading direction
        du_pos: float
            Ultimate deformation in positive loading direction
        fy_pos: float
            Yield strength in positive loading direction
        fmax_fy_pos: float
            Maximum-to-yield strength ratio in positive loading direction
        fres_fy_pos: float
            Residual-to-yield strength ratio in positive loading direction
        dp_neg: float
            Pre-capping deformation in negative loading direction (positive value)
        dpc_neg: float
            Post-capping deformation in negative loading direction (positive value)
        du_neg: float
            Ultimate deformation in negative loading direction (positive value)
        fy_neg: float
            Yield strength in negative loading direction (positive value)
        fmax_fy_neg: float
            Maximum-to-yield strength ratio in negative loading direction
        fres_fy_neg: float
            Residual-to-yield strength ratio in negative loading direction
        lamda_s: float
            Cyclic deterioration parameter for yield strength deterioration
        lamda_c: float
            Cyclic deterioration parameter for post-capping stiffness deterioration
        lamda_a: float
            Cyclic deterioration parameter for accelerated reloading stiffness deterioration
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration
        c_s: float
            Rate of yield strength deterioration
        c_c: float
            Rate of post-capping stiffness deterioration
        c_a: float
            Rate of accelerated reloading stiffness deterioration
        c_k: float
            Rate of unloading stiffness deterioration
        d_pos: float
            Rate of cyclic deterioration in the positive loading direction (0 < d_pos <= 1, use 1.0 for symmetric
            response)
        d_neg: float
            Rate of cyclic deterioration in the negative loading direction (0 < d_neg <= 1, use 1.0 for symmetric
            response)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.IMKPeakOriented(osi, ke=10000.0, dp_pos=0.01, dpc_pos=0.05, du_pos=0.08, fy_pos=100.0, fmax_fy_pos=1.1, fres_fy_pos=0.1, dp_neg=0.01, dpc_neg=0.05, du_neg=0.08, fy_neg=100.0, fmax_fy_neg=1.1, fres_fy_neg=0.1, lamda_s=0.5, lamda_c=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, d_pos=1.0, d_neg=1.0)
        """
        self.osi = osi
        self.ke = float(ke)
        self.dp_pos = float(dp_pos)
        self.dpc_pos = float(dpc_pos)
        self.du_pos = float(du_pos)
        self.fy_pos = float(fy_pos)
        self.fmax_fy_pos = float(fmax_fy_pos)
        self.fres_fy_pos = float(fres_fy_pos)
        self.dp_neg = float(dp_neg)
        self.dpc_neg = float(dpc_neg)
        self.du_neg = float(du_neg)
        self.fy_neg = float(fy_neg)
        self.fmax_fy_neg = float(fmax_fy_neg)
        self.fres_fy_neg = float(fres_fy_neg)
        self.lamda_s = float(lamda_s)
        self.lamda_c = float(lamda_c)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_c = float(c_c)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.d_pos = float(d_pos)
        self.d_neg = float(d_neg)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ke, self.dp_pos, self.dpc_pos, self.du_pos, self.fy_pos, self.fmax_fy_pos, self.fres_fy_pos, self.dp_neg, self.dpc_neg, self.du_neg, self.fy_neg, self.fmax_fy_neg, self.fres_fy_neg, self.lamda_s, self.lamda_c, self.lamda_a, self.lamda_k, self.c_s, self.c_c, self.c_a, self.c_k, self.d_pos, self.d_neg]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class IMKPinching(UniaxialMaterialBase):
    """
    The IMKPinching UniaxialMaterial Class
    
    This command is used to construct a material with a pinched hysteretic response based on the modified Ibarra-Medina-
    Krawinkler deterioration model. All parameters, in both loading directions, are specified as positive values.
    """
    op_type = 'IMKPinching'

    def __init__(self, osi, ke, dp_pos, dpc_pos, du_pos, fy_pos, fmax_fy_pos, fres_fy_pos, dp_neg, dpc_neg, du_neg, fy_neg, fmax_fy_neg, fres_fy_neg, lamda_s, lamda_c, lamda_a, lamda_k, c_s, c_c, c_a, c_k, d_pos, d_neg, kappa_f, kappa_d):
        """
        Initial method for IMKPinching

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ke: float
            Elastic stiffness
        dp_pos: float
            Pre-capping deformation in positive loading direction
        dpc_pos: float
            Post-capping deformation in positive loading direction
        du_pos: float
            Ultimate deformation in positive loading direction
        fy_pos: float
            Yield strength in positive loading direction
        fmax_fy_pos: float
            Maximum-to-yield strength ratio in positive loading direction
        fres_fy_pos: float
            Residual-to-yield strength ratio in positive loading direction
        dp_neg: float
            Pre-capping deformation in negative loading direction (positive value)
        dpc_neg: float
            Post-capping deformation in negative loading direction (positive value)
        du_neg: float
            Ultimate deformation in negative loading direction (positive value)
        fy_neg: float
            Yield strength in negative loading direction (positive value)
        fmax_fy_neg: float
            Maximum-to-yield strength ratio in negative loading direction
        fres_fy_neg: float
            Residual-to-yield strength ratio in negative loading direction
        lamda_s: float
            Cyclic deterioration parameter for yield strength deterioration
        lamda_c: float
            Cyclic deterioration parameter for post-capping stiffness deterioration
        lamda_a: float
            Cyclic deterioration parameter for accelerated reloading stiffness deterioration
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration
        c_s: float
            Rate of yield strength deterioration
        c_c: float
            Rate of post-capping stiffness deterioration
        c_a: float
            Rate of accelerated reloading stiffness deterioration
        c_k: float
            Rate of unloading stiffness deterioration
        d_pos: float
            Rate of cyclic deterioration in the positive loading direction (0 < d_pos <= 1, use 1.0 for symmetric
            response)
        d_neg: float
            Rate of cyclic deterioration in the negative loading direction (0 < d_neg <= 1, use 1.0 for symmetric
            response)
        kappa_f: float
            Pinching parameter defining the break point with respect to the maximum force experienced in the direction
            of loading (0 < kappa_f < 1)
        kappa_d: float
            Pinching parameter defining the break point with respect to the maximum permanent deformation experienced in
            the direction of loading (0 < kappa_d < 1)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.IMKPinching(osi, ke=10000.0, dp_pos=0.01, dpc_pos=0.05, du_pos=0.08, fy_pos=100.0, fmax_fy_pos=1.1, fres_fy_pos=0.1, dp_neg=0.01, dpc_neg=0.05, du_neg=0.08, fy_neg=100.0, fmax_fy_neg=1.1, fres_fy_neg=0.1, lamda_s=0.5, lamda_c=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, d_pos=1.0, d_neg=1.0, kappa_f=0.5, kappa_d=0.5)
        """
        self.osi = osi
        self.ke = float(ke)
        self.dp_pos = float(dp_pos)
        self.dpc_pos = float(dpc_pos)
        self.du_pos = float(du_pos)
        self.fy_pos = float(fy_pos)
        self.fmax_fy_pos = float(fmax_fy_pos)
        self.fres_fy_pos = float(fres_fy_pos)
        self.dp_neg = float(dp_neg)
        self.dpc_neg = float(dpc_neg)
        self.du_neg = float(du_neg)
        self.fy_neg = float(fy_neg)
        self.fmax_fy_neg = float(fmax_fy_neg)
        self.fres_fy_neg = float(fres_fy_neg)
        self.lamda_s = float(lamda_s)
        self.lamda_c = float(lamda_c)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_c = float(c_c)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.d_pos = float(d_pos)
        self.d_neg = float(d_neg)
        self.kappa_f = float(kappa_f)
        self.kappa_d = float(kappa_d)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.ke, self.dp_pos, self.dpc_pos, self.du_pos, self.fy_pos, self.fmax_fy_pos, self.fres_fy_pos, self.dp_neg, self.dpc_neg, self.du_neg, self.fy_neg, self.fmax_fy_neg, self.fres_fy_neg, self.lamda_s, self.lamda_c, self.lamda_a, self.lamda_k, self.c_s, self.c_c, self.c_a, self.c_k, self.d_pos, self.d_neg, self.kappa_f, self.kappa_d]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ModIMKPeakOriented02(UniaxialMaterialBase):
    """
    The ModIMKPeakOriented02 UniaxialMaterial Class
    
    This command is used to construct a ModIMKPeakOriented02 material, a modified Ibarra-Medina-Krawinkler deterioration
    model with peak-oriented hysteretic response. It has been replaced by IMKPeakOriented in OpenSees.
    """
    op_type = 'ModIMKPeakOriented02'

    def __init__(self, osi, k0, as_plus, as_neg, my_plus, my_neg, lamda_s, lamda_d, lamda_a, lamda_k, c_s, c_d, c_a, c_k, theta_p_plus, theta_p_neg, theta_pc_plus, theta_pc_neg, res_pos, res_neg, frac_disp_pos, frac_disp_neg, d_plus, d_neg, c_fp=None, c_fn=None, n_factor=None):
        """
        Initial method for ModIMKPeakOriented02

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k0: float
            Elastic stiffness
        as_plus: float
            Strain hardening ratio for positive loading direction
        as_neg: float
            Strain hardening ratio for negative loading direction
        my_plus: float
            Effective yield strength for positive loading direction
        my_neg: float
            Effective yield strength for negative loading direction (negative value)
        lamda_s: float
            Cyclic deterioration parameter for strength deterioration (set to 0 to disable this mode)
        lamda_d: float
            Cyclic deterioration parameter for post-capping strength deterioration (set to 0 to disable this mode)
        lamda_a: float
            Cyclic deterioration parameter for accelerated reloading stiffness deterioration (set to 0 to disable this
            mode)
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration (set to 0 to disable this mode)
        c_s: float
            Rate of strength deterioration
        c_d: float
            Rate of post-capping strength deterioration
        c_a: float
            Rate of accelerated reloading deterioration
        c_k: float
            Rate of unloading stiffness deterioration
        theta_p_plus: float
            Pre-capping rotation for positive loading direction
        theta_p_neg: float
            Pre-capping rotation for negative loading direction (positive value)
        theta_pc_plus: float
            Post-capping rotation for positive loading direction
        theta_pc_neg: float
            Post-capping rotation for negative loading direction (positive value)
        res_pos: float
            Residual strength ratio for positive loading direction
        res_neg: float
            Residual strength ratio for negative loading direction (positive value)
        frac_disp_pos: float
            Ultimate rotation capacity for positive loading direction
        frac_disp_neg: float
            Ultimate rotation capacity for negative loading direction (positive value)
        d_plus: float
            Rate of cyclic deterioration in the positive loading direction (use 1.0 for symmetric response)
        d_neg: float
            Rate of cyclic deterioration in the negative loading direction (use 1.0 for symmetric response)
        c_fp: float, optional
            Ratio of the force at which unloading ends to the maximum force in the positive direction (optional, must be
            given together with c_fn)
        c_fn: float, optional
            Ratio of the force at which unloading ends to the maximum force in the negative direction (optional, must be
            given together with c_fp)
        n_factor: float, optional
            Elastic stiffness amplification factor, mainly for use with concentrated plastic hinge elements (optional)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ModIMKPeakOriented02(osi, k0=10000.0, as_plus=0.03, as_neg=0.03, my_plus=100.0, my_neg=-100.0, lamda_s=0.5, lamda_d=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_d=1.0, c_a=1.0, c_k=1.0, theta_p_plus=0.025, theta_p_neg=0.025, theta_pc_plus=0.2, theta_pc_neg=0.2, res_pos=0.2, res_neg=0.2, frac_disp_pos=0.4, frac_disp_neg=0.4, d_plus=1.0, d_neg=1.0, c_fp=0.1, c_fn=0.1, n_factor=10.0)
        """
        self.osi = osi
        self.k0 = float(k0)
        self.as_plus = float(as_plus)
        self.as_neg = float(as_neg)
        self.my_plus = float(my_plus)
        self.my_neg = float(my_neg)
        self.lamda_s = float(lamda_s)
        self.lamda_d = float(lamda_d)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_d = float(c_d)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.theta_p_plus = float(theta_p_plus)
        self.theta_p_neg = float(theta_p_neg)
        self.theta_pc_plus = float(theta_pc_plus)
        self.theta_pc_neg = float(theta_pc_neg)
        self.res_pos = float(res_pos)
        self.res_neg = float(res_neg)
        self.frac_disp_pos = float(frac_disp_pos)
        self.frac_disp_neg = float(frac_disp_neg)
        self.d_plus = float(d_plus)
        self.d_neg = float(d_neg)
        if c_fp is None:
            self.c_fp = None
        else:
            self.c_fp = float(c_fp)
        if c_fn is None:
            self.c_fn = None
        else:
            self.c_fn = float(c_fn)
        if n_factor is None:
            self.n_factor = None
        else:
            self.n_factor = float(n_factor)
        _given = [x is not None for x in (self.c_fp, self.c_fn)]
        if any(_given) and not all(_given):
            raise ValueError('c_fp, c_fn must be given together')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k0, self.as_plus, self.as_neg, self.my_plus, self.my_neg, self.lamda_s, self.lamda_d, self.lamda_a, self.lamda_k, self.c_s, self.c_d, self.c_a, self.c_k, self.theta_p_plus, self.theta_p_neg, self.theta_pc_plus, self.theta_pc_neg, self.res_pos, self.res_neg, self.frac_disp_pos, self.frac_disp_neg, self.d_plus, self.d_neg]
        if self.c_fp is not None:
            self._parameters += [self.c_fp, self.c_fn]
        if self.n_factor is not None:
            self._parameters.append(self.n_factor)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ModIMKPinching02(UniaxialMaterialBase):
    """
    The ModIMKPinching02 UniaxialMaterial Class
    
    This command is used to construct a ModIMKPinching02 material, a modified Ibarra-Medina-Krawinkler deterioration
    model with pinched hysteretic response. It has been replaced by IMKPinching in OpenSees.
    """
    op_type = 'ModIMKPinching02'

    def __init__(self, osi, k0, as_plus, as_neg, my_plus, my_neg, fpr_pos, fpr_neg, a_pinch, lamda_s, lamda_d, lamda_a, lamda_k, c_s, c_d, c_a, c_k, theta_p_plus, theta_p_neg, theta_pc_plus, theta_pc_neg, res_pos, res_neg, frac_disp_pos, frac_disp_neg, d_plus, d_neg, n_factor=None):
        """
        Initial method for ModIMKPinching02

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        k0: float
            Elastic stiffness
        as_plus: float
            Strain hardening ratio for positive loading direction
        as_neg: float
            Strain hardening ratio for negative loading direction
        my_plus: float
            Effective yield strength for positive loading direction
        my_neg: float
            Effective yield strength for negative loading direction (negative value)
        fpr_pos: float
            Ratio of the force at which reloading begins to force corresponding to the maximum historic deformation
            demand (positive loading direction)
        fpr_neg: float
            Ratio of the force at which reloading begins to force corresponding to the maximum historic deformation
            demand (negative loading direction)
        a_pinch: float
            Ratio of reloading stiffness
        lamda_s: float
            Cyclic deterioration parameter for strength deterioration (set to 0 to disable this mode)
        lamda_d: float
            Cyclic deterioration parameter for post-capping strength deterioration (set to 0 to disable this mode)
        lamda_a: float
            Cyclic deterioration parameter for accelerated reloading stiffness deterioration (set to 0 to disable this
            mode)
        lamda_k: float
            Cyclic deterioration parameter for unloading stiffness deterioration (set to 0 to disable this mode)
        c_s: float
            Rate of strength deterioration
        c_d: float
            Rate of post-capping strength deterioration
        c_a: float
            Rate of accelerated reloading deterioration
        c_k: float
            Rate of unloading stiffness deterioration
        theta_p_plus: float
            Pre-capping rotation for positive loading direction
        theta_p_neg: float
            Pre-capping rotation for negative loading direction (positive value)
        theta_pc_plus: float
            Post-capping rotation for positive loading direction
        theta_pc_neg: float
            Post-capping rotation for negative loading direction (positive value)
        res_pos: float
            Residual strength ratio for positive loading direction
        res_neg: float
            Residual strength ratio for negative loading direction (positive value)
        frac_disp_pos: float
            Ultimate rotation capacity for positive loading direction
        frac_disp_neg: float
            Ultimate rotation capacity for negative loading direction (positive value)
        d_plus: float
            Rate of cyclic deterioration in the positive loading direction (use 1.0 for symmetric response)
        d_neg: float
            Rate of cyclic deterioration in the negative loading direction (use 1.0 for symmetric response)
        n_factor: float, optional
            Elastic stiffness amplification factor, mainly for use with concentrated plastic hinge elements (optional)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ModIMKPinching02(osi, k0=10000.0, as_plus=0.03, as_neg=0.03, my_plus=100.0, my_neg=-100.0, fpr_pos=0.5, fpr_neg=0.5, a_pinch=0.5, lamda_s=0.5, lamda_d=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_d=1.0, c_a=1.0, c_k=1.0, theta_p_plus=0.025, theta_p_neg=0.025, theta_pc_plus=0.2, theta_pc_neg=0.2, res_pos=0.2, res_neg=0.2, frac_disp_pos=0.4, frac_disp_neg=0.4, d_plus=1.0, d_neg=1.0)
        """
        self.osi = osi
        self.k0 = float(k0)
        self.as_plus = float(as_plus)
        self.as_neg = float(as_neg)
        self.my_plus = float(my_plus)
        self.my_neg = float(my_neg)
        self.fpr_pos = float(fpr_pos)
        self.fpr_neg = float(fpr_neg)
        self.a_pinch = float(a_pinch)
        self.lamda_s = float(lamda_s)
        self.lamda_d = float(lamda_d)
        self.lamda_a = float(lamda_a)
        self.lamda_k = float(lamda_k)
        self.c_s = float(c_s)
        self.c_d = float(c_d)
        self.c_a = float(c_a)
        self.c_k = float(c_k)
        self.theta_p_plus = float(theta_p_plus)
        self.theta_p_neg = float(theta_p_neg)
        self.theta_pc_plus = float(theta_pc_plus)
        self.theta_pc_neg = float(theta_pc_neg)
        self.res_pos = float(res_pos)
        self.res_neg = float(res_neg)
        self.frac_disp_pos = float(frac_disp_pos)
        self.frac_disp_neg = float(frac_disp_neg)
        self.d_plus = float(d_plus)
        self.d_neg = float(d_neg)
        if n_factor is None:
            self.n_factor = None
        else:
            self.n_factor = float(n_factor)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.k0, self.as_plus, self.as_neg, self.my_plus, self.my_neg, self.fpr_pos, self.fpr_neg, self.a_pinch, self.lamda_s, self.lamda_d, self.lamda_a, self.lamda_k, self.c_s, self.c_d, self.c_a, self.c_k, self.theta_p_plus, self.theta_p_neg, self.theta_pc_plus, self.theta_pc_neg, self.res_pos, self.res_neg, self.frac_disp_pos, self.frac_disp_neg, self.d_plus, self.d_neg]
        if self.n_factor is not None:
            self._parameters.append(self.n_factor)
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class OOHysteretic(UniaxialMaterialBase):
    """
    The OOHysteretic UniaxialMaterial Class
    
    This command is used to construct an object-oriented hysteretic material, which is assembled from a hysteretic
    backbone, an unloading rule, a stiffness degradation and a strength degradation. The component objects are
    referenced by their tags and must already exist in the OpenSees domain.
    """
    op_type = 'OOHysteretic'

    def __init__(self, osi, b_tag_pos, unl_rule_tag_pos, stf_deg_tag_pos, str_deg_tag_pos, b_tag_neg=None, unl_rule_tag_neg=None, stf_deg_tag_neg=None, str_deg_tag_neg=None, pinch_x=None, pinch_y=None):
        """
        Initial method for OOHysteretic

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        b_tag_pos: int
            Tag of the hysteretic backbone for the positive direction
        unl_rule_tag_pos: int
            Tag of the unloading rule for the positive direction
        stf_deg_tag_pos: int
            Tag of the stiffness degradation for the positive direction
        str_deg_tag_pos: int
            Tag of the strength degradation for the positive direction
        b_tag_neg: int, optional
            Tag of the hysteretic backbone for the negative direction (optional)
        unl_rule_tag_neg: int, optional
            Tag of the unloading rule for the negative direction (optional)
        stf_deg_tag_neg: int, optional
            Tag of the stiffness degradation for the negative direction (optional)
        str_deg_tag_neg: int, optional
            Tag of the strength degradation for the negative direction (optional)
        pinch_x: float, optional
            Pinching factor for strain during reloading (optional)
        pinch_y: float, optional
            Pinching factor for stress during reloading (optional)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.OOHysteretic(osi, b_tag_pos=1, unl_rule_tag_pos=1, stf_deg_tag_pos=1, str_deg_tag_pos=1)
        """
        self.osi = osi
        self.b_tag_pos = int(b_tag_pos)
        self.unl_rule_tag_pos = int(unl_rule_tag_pos)
        self.stf_deg_tag_pos = int(stf_deg_tag_pos)
        self.str_deg_tag_pos = int(str_deg_tag_pos)
        if b_tag_neg is None:
            self.b_tag_neg = None
        else:
            self.b_tag_neg = int(b_tag_neg)
        if unl_rule_tag_neg is None:
            self.unl_rule_tag_neg = None
        else:
            self.unl_rule_tag_neg = int(unl_rule_tag_neg)
        if stf_deg_tag_neg is None:
            self.stf_deg_tag_neg = None
        else:
            self.stf_deg_tag_neg = int(stf_deg_tag_neg)
        if str_deg_tag_neg is None:
            self.str_deg_tag_neg = None
        else:
            self.str_deg_tag_neg = int(str_deg_tag_neg)
        if pinch_x is None:
            self.pinch_x = None
        else:
            self.pinch_x = float(pinch_x)
        if pinch_y is None:
            self.pinch_y = None
        else:
            self.pinch_y = float(pinch_y)
        _given = [x is not None for x in (self.b_tag_neg, self.unl_rule_tag_neg, self.stf_deg_tag_neg, self.str_deg_tag_neg)]
        if any(_given) and not all(_given):
            raise ValueError('b_tag_neg, unl_rule_tag_neg, stf_deg_tag_neg, str_deg_tag_neg must be given together')
        _given = [x is not None for x in (self.pinch_x, self.pinch_y)]
        if any(_given) and not all(_given):
            raise ValueError('pinch_x, pinch_y must be given together')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.b_tag_pos, self.unl_rule_tag_pos, self.stf_deg_tag_pos, self.str_deg_tag_pos]
        if self.b_tag_neg is not None:
            self._parameters += [self.b_tag_neg, self.unl_rule_tag_neg, self.stf_deg_tag_neg, self.str_deg_tag_neg]
        if self.pinch_x is not None:
            self._parameters += [self.pinch_x, self.pinch_y]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Pinching4(UniaxialMaterialBase):
    """
    The Pinching4 UniaxialMaterial Class
    
    This command is used to construct a uniaxial material that represents a pinched load-deformation response and
    exhibits degradation under cyclic loading. The response is defined by a multilinear envelope of four points in each
    direction, a trilinear unloading-reloading path that represents the pinching, and three damage rules that degrade
    the unloading stiffness, the reloading stiffness and the strength. If the negative envelope and the negative
    unloading-reloading parameters are not given, the response is symmetric.
    """
    op_type = 'Pinching4'

    def __init__(self, osi, e_pf1, e_pd1, e_pf2, e_pd2, e_pf3, e_pd3, e_pf4, e_pd4, r_disp_p, r_force_p, u_force_p, g_k1, g_k2, g_k3, g_k4, g_k_lim, g_d1, g_d2, g_d3, g_d4, g_d_lim, g_f1, g_f2, g_f3, g_f4, g_f_lim, g_e, dmg_type, e_nf1=None, e_nd1=None, e_nf2=None, e_nd2=None, e_nf3=None, e_nd3=None, e_nf4=None, e_nd4=None, r_disp_n=None, r_force_n=None, u_force_n=None):
        """
        Initial method for Pinching4

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e_pf1: float
            Force point 1 of the positive response envelope
        e_pd1: float
            Deformation point 1 of the positive response envelope
        e_pf2: float
            Force point 2 of the positive response envelope
        e_pd2: float
            Deformation point 2 of the positive response envelope
        e_pf3: float
            Force point 3 of the positive response envelope
        e_pd3: float
            Deformation point 3 of the positive response envelope
        e_pf4: float
            Force point 4 of the positive response envelope
        e_pd4: float
            Deformation point 4 of the positive response envelope
        r_disp_p: float
            Ratio of the deformation at which reloading occurs to the maximum historic deformation demand (positive
            direction)
        r_force_p: float
            Ratio of the force at which reloading begins to the force corresponding to the maximum historic deformation
            demand (positive direction)
        u_force_p: float
            Ratio of the strength developed on unloading from negative load to the maximum strength developed under
            monotonic loading (positive direction)
        g_k1: float
            Parameter 1 controlling the cyclic degradation of the unloading stiffness
        g_k2: float
            Parameter 2 controlling the cyclic degradation of the unloading stiffness
        g_k3: float
            Parameter 3 controlling the cyclic degradation of the unloading stiffness
        g_k4: float
            Parameter 4 controlling the cyclic degradation of the unloading stiffness
        g_k_lim: float
            Limit of the cyclic degradation of the unloading stiffness
        g_d1: float
            Parameter 1 controlling the cyclic degradation of the reloading stiffness
        g_d2: float
            Parameter 2 controlling the cyclic degradation of the reloading stiffness
        g_d3: float
            Parameter 3 controlling the cyclic degradation of the reloading stiffness
        g_d4: float
            Parameter 4 controlling the cyclic degradation of the reloading stiffness
        g_d_lim: float
            Limit of the cyclic degradation of the reloading stiffness
        g_f1: float
            Parameter 1 controlling the cyclic degradation of the strength
        g_f2: float
            Parameter 2 controlling the cyclic degradation of the strength
        g_f3: float
            Parameter 3 controlling the cyclic degradation of the strength
        g_f4: float
            Parameter 4 controlling the cyclic degradation of the strength
        g_f_lim: float
            Limit of the cyclic degradation of the strength
        g_e: float
            Maximum energy dissipation under cyclic loading, as a multiple of the energy dissipated under monotonic
            loading
        dmg_type: str
            Type of damage calculation: 'cycle' or 'energy'
        e_nf1: float, optional
            Force point 1 of the negative (negative values) response envelope
        e_nd1: float, optional
            Deformation point 1 of the negative (negative values) response envelope
        e_nf2: float, optional
            Force point 2 of the negative (negative values) response envelope
        e_nd2: float, optional
            Deformation point 2 of the negative (negative values) response envelope
        e_nf3: float, optional
            Force point 3 of the negative (negative values) response envelope
        e_nd3: float, optional
            Deformation point 3 of the negative (negative values) response envelope
        e_nf4: float, optional
            Force point 4 of the negative (negative values) response envelope
        e_nd4: float, optional
            Deformation point 4 of the negative (negative values) response envelope
        r_disp_n: float, optional
            As r_disp_p for the negative direction (optional, must be given with the negative envelope)
        r_force_n: float, optional
            As r_force_p for the negative direction (optional, must be given with the negative envelope)
        u_force_n: float, optional
            As u_force_p for the negative direction (optional, must be given with the negative envelope)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Pinching4(osi, e_pf1=100.0, e_pd1=0.01, e_pf2=150.0, e_pd2=0.03, e_pf3=180.0, e_pd3=0.06, e_pf4=50.0, e_pd4=0.1, r_disp_p=0.5, r_force_p=0.25, u_force_p=0.05, g_k1=1.0, g_k2=0.2, g_k3=0.3, g_k4=0.2, g_k_lim=0.9, g_d1=0.5, g_d2=0.5, g_d3=2.0, g_d4=2.0, g_d_lim=0.5, g_f1=1.0, g_f2=0.0, g_f3=1.0, g_f4=1.0, g_f_lim=0.9, g_e=10.0, dmg_type='energy')
        """
        self.osi = osi
        self.e_pf1 = float(e_pf1)
        self.e_pd1 = float(e_pd1)
        self.e_pf2 = float(e_pf2)
        self.e_pd2 = float(e_pd2)
        self.e_pf3 = float(e_pf3)
        self.e_pd3 = float(e_pd3)
        self.e_pf4 = float(e_pf4)
        self.e_pd4 = float(e_pd4)
        if e_nf1 is None:
            self.e_nf1 = None
        else:
            self.e_nf1 = float(e_nf1)
        if e_nd1 is None:
            self.e_nd1 = None
        else:
            self.e_nd1 = float(e_nd1)
        if e_nf2 is None:
            self.e_nf2 = None
        else:
            self.e_nf2 = float(e_nf2)
        if e_nd2 is None:
            self.e_nd2 = None
        else:
            self.e_nd2 = float(e_nd2)
        if e_nf3 is None:
            self.e_nf3 = None
        else:
            self.e_nf3 = float(e_nf3)
        if e_nd3 is None:
            self.e_nd3 = None
        else:
            self.e_nd3 = float(e_nd3)
        if e_nf4 is None:
            self.e_nf4 = None
        else:
            self.e_nf4 = float(e_nf4)
        if e_nd4 is None:
            self.e_nd4 = None
        else:
            self.e_nd4 = float(e_nd4)
        self.r_disp_p = float(r_disp_p)
        self.r_force_p = float(r_force_p)
        self.u_force_p = float(u_force_p)
        if r_disp_n is None:
            self.r_disp_n = None
        else:
            self.r_disp_n = float(r_disp_n)
        if r_force_n is None:
            self.r_force_n = None
        else:
            self.r_force_n = float(r_force_n)
        if u_force_n is None:
            self.u_force_n = None
        else:
            self.u_force_n = float(u_force_n)
        self.g_k1 = float(g_k1)
        self.g_k2 = float(g_k2)
        self.g_k3 = float(g_k3)
        self.g_k4 = float(g_k4)
        self.g_k_lim = float(g_k_lim)
        self.g_d1 = float(g_d1)
        self.g_d2 = float(g_d2)
        self.g_d3 = float(g_d3)
        self.g_d4 = float(g_d4)
        self.g_d_lim = float(g_d_lim)
        self.g_f1 = float(g_f1)
        self.g_f2 = float(g_f2)
        self.g_f3 = float(g_f3)
        self.g_f4 = float(g_f4)
        self.g_f_lim = float(g_f_lim)
        self.g_e = float(g_e)
        self.dmg_type = str(dmg_type)
        _given = [x is not None for x in (self.e_nf1, self.e_nd1, self.e_nf2, self.e_nd2, self.e_nf3, self.e_nd3, self.e_nf4, self.e_nd4)]
        if any(_given) and not all(_given):
            raise ValueError('e_nf1, e_nd1, e_nf2, e_nd2, e_nf3, e_nd3, e_nf4, e_nd4 must be given together')
        _given = [x is not None for x in (self.r_disp_n, self.r_force_n, self.u_force_n)]
        if any(_given) and not all(_given):
            raise ValueError('r_disp_n, r_force_n, u_force_n must be given together')
        if (self.e_nf1 is None) != (self.r_disp_n is None):
            raise ValueError('The negative envelope and the negative unloading-reloading parameters must be given together')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.e_pf1, self.e_pd1, self.e_pf2, self.e_pd2, self.e_pf3, self.e_pd3, self.e_pf4, self.e_pd4]
        if self.e_nf1 is not None:
            self._parameters += [self.e_nf1, self.e_nd1, self.e_nf2, self.e_nd2, self.e_nf3, self.e_nd3, self.e_nf4, self.e_nd4]
        self._parameters += [self.r_disp_p, self.r_force_p, self.u_force_p]
        if self.r_disp_n is not None:
            self._parameters += [self.r_disp_n, self.r_force_n, self.u_force_n]
        self._parameters += [self.g_k1, self.g_k2, self.g_k3, self.g_k4, self.g_k_lim, self.g_d1, self.g_d2, self.g_d3, self.g_d4, self.g_d_lim, self.g_f1, self.g_f2, self.g_f3, self.g_f4, self.g_f_lim, self.g_e, self.dmg_type]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PinchingLimitStateMaterial(UniaxialMaterialBase):
    """
    The PinchingLimitStateMaterial UniaxialMaterial Class
    
    This command is used to construct a PinchingLimitState material, which simulates a pinched load-deformation response
    with degradation under cyclic loading, typically for a shear spring in series with a frame member. It works with a
    limit curve that monitors the associated frame member. The material can be used in two modes: direct input of the
    pinching and damage parameters (give pinch_pn, pinch_np, dmg_prop, dmg_e, dmg_r and dmg_s) or calibrated for shear-
    critical reinforced concrete columns (give ele and prop). The nodes, and in the calibrated mode the element, must
    exist when the material is defined.
    """
    op_type = 'PinchingLimitStateMaterial'

    def __init__(self, osi, node_t, node_b, drift_axis, kelas, crv_typ, crv_tag, pinch_pn=None, pinch_np=None, dmg_prop=None, dmg_e=None, dmg_r=None, dmg_s=None, ele=None, prop=None):
        """
        Initial method for PinchingLimitStateMaterial

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        node_t: obj
            Node at the first end of the associated frame member (object or tag)
        node_b: obj
            Node at the last end of the associated frame member (object or tag)
        drift_axis: int
            Axis of the drift along which the lateral strength degrades (1=x, 2=y, 3=z)
        kelas: float
            Initial elastic stiffness (> 0). In the calibrated mode it can also be -1 to -4 to calculate the shear
            stiffness
        crv_typ: int
            Type of limit curve (0=no curve, 1=axial curve (not implemented), 2=shear curve)
        crv_tag: int
            Tag of the limit curve
        pinch_pn: list, optional
            Direct input: [ypinch_upn, ypinch_rpn, xpinch_rpn] unloading force, reloading force and reloading
            displacement pinching factors for loading in the negative direction
        pinch_np: list, optional
            Direct input: [ypinch_unp, ypinch_rnp, xpinch_rnp] pinching factors for loading in the positive direction
        dmg_prop: list, optional
            Direct input: [dmg_strs_lim_e, dmg_disp_max] force limit for elastic stiffness damage and ultimate drift at
            failure
        dmg_e: list, optional
            Direct input: [dmg_e1, dmg_e2, dmg_e3, dmg_e4, dmg_e_lim] elastic stiffness damage factors and limit
        dmg_r: list, optional
            Direct input: [dmg_r1, dmg_r2, dmg_r3, dmg_r4, dmg_r_lim, dmg_r_cyc] reloading stiffness damage factors,
            limit and cyclic damage index
        dmg_s: list, optional
            Direct input: [dmg_s1, dmg_s2, dmg_s3, dmg_s4, dmg_s_lim, dmg_s_cyc] backbone strength damage factors, limit
            and cyclic damage index
        ele: obj, optional
            Calibrated input: beam-column element from which the axial load is obtained (object or tag)
        prop: list, optional
            Calibrated input: [b, d, h, a, st, as, acc, ld, db, rhot, fc, fy, fyt] column width, depth, height, shear
            span, transverse reinforcement spacing, area of longitudinal bars, gross confined concrete area, development
            length, bar diameter, transverse reinforcement ratio, concrete strength, and longitudinal and transverse
            steel yield strengths

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> node_t = o3.node.Node(osi, 0.0, 0.0)
        >>> node_b = o3.node.Node(osi, 0.0, 1.0)
        >>> o3.uniaxial_material.PinchingLimitStateMaterial(osi, node_t=node_t, node_b=node_b, drift_axis=1, kelas=1000.0, crv_typ=0, crv_tag=0, pinch_pn=[0.5, 0.5, 0.5], pinch_np=[0.5, 0.5, 0.5], dmg_prop=[1.0, 1.0], dmg_e=[0.0, 0.0, 0.0, 0.0, 0.0], dmg_r=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], dmg_s=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0])
        """
        self.osi = osi
        self.node_t = node_t
        self.node_b = node_b
        self.drift_axis = int(drift_axis)
        self.kelas = float(kelas)
        self.crv_typ = int(crv_typ)
        self.crv_tag = int(crv_tag)
        if pinch_pn is None:
            self.pinch_pn = None
        else:
            self.pinch_pn = [float(x) for x in pinch_pn]
        if pinch_np is None:
            self.pinch_np = None
        else:
            self.pinch_np = [float(x) for x in pinch_np]
        if dmg_prop is None:
            self.dmg_prop = None
        else:
            self.dmg_prop = [float(x) for x in dmg_prop]
        if dmg_e is None:
            self.dmg_e = None
        else:
            self.dmg_e = [float(x) for x in dmg_e]
        if dmg_r is None:
            self.dmg_r = None
        else:
            self.dmg_r = [float(x) for x in dmg_r]
        if dmg_s is None:
            self.dmg_s = None
        else:
            self.dmg_s = [float(x) for x in dmg_s]
        self.ele = ele
        if prop is None:
            self.prop = None
        else:
            self.prop = [float(x) for x in prop]
        _mode1 = [self.pinch_pn, self.pinch_np, self.dmg_prop, self.dmg_e, self.dmg_r, self.dmg_s]
        _mode2 = [self.ele, self.prop]
        if all(x is not None for x in _mode1) and all(x is None for x in _mode2):
            for _v, _n in zip(_mode1, (3, 3, 2, 5, 6, 6)):
                if len(_v) != _n:
                    raise ValueError('pinch_pn, pinch_np, dmg_prop, dmg_e, dmg_r and dmg_s must have 3, 3, 2, 5, 6 and 6 values')
        elif all(x is None for x in _mode1) and all(x is not None for x in _mode2):
            if len(self.prop) != 13:
                raise ValueError('prop must have 13 values')
        else:
            raise ValueError('Give either the direct input lists (pinch_pn, pinch_np, dmg_prop, dmg_e, dmg_r, dmg_s) or the calibrated input (ele, prop)')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag]
        self._parameters += [_tag_of(self.node_t), _tag_of(self.node_b), self.drift_axis, self.kelas, self.crv_typ, self.crv_tag]
        if self.ele is None:
            self._parameters += self.pinch_pn + self.pinch_np + self.dmg_prop + self.dmg_e + self.dmg_r + self.dmg_s
        else:
            self._parameters += [_tag_of(self.ele)] + self.prop
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SLModel(UniaxialMaterialBase):
    """
    The SLModel UniaxialMaterial Class
    
    This command is used to construct a material based on the Suzuki and Lignos model for steel hollow structural
    section columns under cyclic loading, with strength and stiffness deterioration. The stresses and strains are
    specified as positive values.
    """
    op_type = 'SLModel'

    def __init__(self, osi, dt, e_mod, sigma_y, c, gamma, q_inf, b, sigma_c0, epsilon_c0, ed1, ed2, sigma_dm, a_sigma, a_e, lamb, c_degrad):
        """
        Initial method for SLModel

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        dt: float
            Section slenderness D/t
        e_mod: float
            Young's modulus
        sigma_y: float
            Initial yield stress
        c: float
            Kinematic hardening parameter
        gamma: float
            Saturation rate of kinematic hardening
        q_inf: float
            Isotropic hardening parameter
        b: float
            Saturation rate of isotropic hardening
        sigma_c0: float
            Initial capping stress
        epsilon_c0: float
            Initial capping strain
        ed1: float
            First softening slope
        ed2: float
            Second softening slope
        sigma_dm: float
            Stress at local buckling wave length stabilization
        a_sigma: float
            Cyclic deterioration parameter for yield stress
        a_e: float
            Cyclic deterioration parameter for unloading stiffness
        lamb: float
            Reference cumulative strain capacity
        c_degrad: float
            Parameter defining the rate of cyclic deterioration

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SLModel(osi, dt=25.0, e_mod=200000.0, sigma_y=325.0, c=4200.0, gamma=19.0, q_inf=68.1, b=14.1, sigma_c0=399.6, epsilon_c0=0.0132, ed1=-4330.7, ed2=-543.4, sigma_dm=249.1, a_sigma=0.043, a_e=0.021, lamb=0.83, c_degrad=1.0)
        """
        self.osi = osi
        self.dt = float(dt)
        self.e_mod = float(e_mod)
        self.sigma_y = float(sigma_y)
        self.c = float(c)
        self.gamma = float(gamma)
        self.q_inf = float(q_inf)
        self.b = float(b)
        self.sigma_c0 = float(sigma_c0)
        self.epsilon_c0 = float(epsilon_c0)
        self.ed1 = float(ed1)
        self.ed2 = float(ed2)
        self.sigma_dm = float(sigma_dm)
        self.a_sigma = float(a_sigma)
        self.a_e = float(a_e)
        self.lamb = float(lamb)
        self.c_degrad = float(c_degrad)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.dt, self.e_mod, self.sigma_y, self.c, self.gamma, self.q_inf, self.b, self.sigma_c0, self.epsilon_c0, self.ed1, self.ed2, self.sigma_dm, self.a_sigma, self.a_e, self.lamb, self.c_degrad]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class ShearPanel(UniaxialMaterialBase):
    """
    The ShearPanel UniaxialMaterial Class
    
    This command is used to construct a uniaxial material that represents the pinched, degrading shear response of a
    panel zone, with a four-point envelope in each direction. If the negative envelope and the negative unloading-
    reloading parameters are not given, the response is symmetric.
    """
    op_type = 'ShearPanel'

    def __init__(self, osi, stress1p, strain1p, stress2p, strain2p, stress3p, strain3p, stress4p, strain4p, r_disp_p, r_force_p, u_force_p, gamma_k1, gamma_k2, gamma_k3, gamma_k4, gamma_k_lim, gamma_d1, gamma_d2, gamma_d3, gamma_d4, gamma_d_lim, gamma_f1, gamma_f2, gamma_f3, gamma_f4, gamma_f_lim, gamma_e, yield_stress, stress1n=None, strain1n=None, stress2n=None, strain2n=None, stress3n=None, strain3n=None, stress4n=None, strain4n=None, r_disp_n=None, r_force_n=None, u_force_n=None):
        """
        Initial method for ShearPanel

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        stress1p: float
            Stress at point 1 of the positive envelope
        strain1p: float
            Strain at point 1 of the positive envelope
        stress2p: float
            Stress at point 2 of the positive envelope
        strain2p: float
            Strain at point 2 of the positive envelope
        stress3p: float
            Stress at point 3 of the positive envelope
        strain3p: float
            Strain at point 3 of the positive envelope
        stress4p: float
            Stress at point 4 of the positive envelope
        strain4p: float
            Strain at point 4 of the positive envelope
        r_disp_p: float
            Ratio of the deformation at which reloading occurs to the maximum historic deformation demand (positive
            direction)
        r_force_p: float
            Ratio of the force at which reloading begins to the force corresponding to the maximum historic deformation
            demand (positive direction)
        u_force_p: float
            Ratio of the strength developed on unloading from negative load to the maximum strength developed under
            monotonic loading (positive direction)
        gamma_k1: float
            Parameter 1 controlling the cyclic degradation of the unloading stiffness
        gamma_k2: float
            Parameter 2 controlling the cyclic degradation of the unloading stiffness
        gamma_k3: float
            Parameter 3 controlling the cyclic degradation of the unloading stiffness
        gamma_k4: float
            Parameter 4 controlling the cyclic degradation of the unloading stiffness
        gamma_k_lim: float
            Limit of the cyclic degradation of the unloading stiffness
        gamma_d1: float
            Parameter 1 controlling the cyclic degradation of the reloading stiffness
        gamma_d2: float
            Parameter 2 controlling the cyclic degradation of the reloading stiffness
        gamma_d3: float
            Parameter 3 controlling the cyclic degradation of the reloading stiffness
        gamma_d4: float
            Parameter 4 controlling the cyclic degradation of the reloading stiffness
        gamma_d_lim: float
            Limit of the cyclic degradation of the reloading stiffness
        gamma_f1: float
            Parameter 1 controlling the cyclic degradation of the strength
        gamma_f2: float
            Parameter 2 controlling the cyclic degradation of the strength
        gamma_f3: float
            Parameter 3 controlling the cyclic degradation of the strength
        gamma_f4: float
            Parameter 4 controlling the cyclic degradation of the strength
        gamma_f_lim: float
            Limit of the cyclic degradation of the strength
        gamma_e: float
            Maximum energy dissipation under cyclic loading
        yield_stress: float
            Yield stress
        stress1n: float, optional
            Stress at point 1 of the negative envelope
        strain1n: float, optional
            Strain at point 1 of the negative envelope
        stress2n: float, optional
            Stress at point 2 of the negative envelope
        strain2n: float, optional
            Strain at point 2 of the negative envelope
        stress3n: float, optional
            Stress at point 3 of the negative envelope
        strain3n: float, optional
            Strain at point 3 of the negative envelope
        stress4n: float, optional
            Stress at point 4 of the negative envelope
        strain4n: float, optional
            Strain at point 4 of the negative envelope
        r_disp_n: float, optional
            As r_disp_p for the negative direction (optional, must be given with the negative envelope)
        r_force_n: float, optional
            As r_force_p for the negative direction (optional, must be given with the negative envelope)
        u_force_n: float, optional
            As u_force_p for the negative direction (optional, must be given with the negative envelope)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.ShearPanel(osi, stress1p=100.0, strain1p=0.01, stress2p=150.0, strain2p=0.03, stress3p=180.0, strain3p=0.06, stress4p=50.0, strain4p=0.1, r_disp_p=0.5, r_force_p=0.25, u_force_p=0.05, gamma_k1=1.0, gamma_k2=0.2, gamma_k3=0.3, gamma_k4=0.2, gamma_k_lim=0.9, gamma_d1=0.5, gamma_d2=0.5, gamma_d3=2.0, gamma_d4=2.0, gamma_d_lim=0.5, gamma_f1=1.0, gamma_f2=0.0, gamma_f3=1.0, gamma_f4=1.0, gamma_f_lim=0.9, gamma_e=10.0, yield_stress=100.0)
        """
        self.osi = osi
        self.stress1p = float(stress1p)
        self.strain1p = float(strain1p)
        self.stress2p = float(stress2p)
        self.strain2p = float(strain2p)
        self.stress3p = float(stress3p)
        self.strain3p = float(strain3p)
        self.stress4p = float(stress4p)
        self.strain4p = float(strain4p)
        if stress1n is None:
            self.stress1n = None
        else:
            self.stress1n = float(stress1n)
        if strain1n is None:
            self.strain1n = None
        else:
            self.strain1n = float(strain1n)
        if stress2n is None:
            self.stress2n = None
        else:
            self.stress2n = float(stress2n)
        if strain2n is None:
            self.strain2n = None
        else:
            self.strain2n = float(strain2n)
        if stress3n is None:
            self.stress3n = None
        else:
            self.stress3n = float(stress3n)
        if strain3n is None:
            self.strain3n = None
        else:
            self.strain3n = float(strain3n)
        if stress4n is None:
            self.stress4n = None
        else:
            self.stress4n = float(stress4n)
        if strain4n is None:
            self.strain4n = None
        else:
            self.strain4n = float(strain4n)
        self.r_disp_p = float(r_disp_p)
        self.r_force_p = float(r_force_p)
        self.u_force_p = float(u_force_p)
        if r_disp_n is None:
            self.r_disp_n = None
        else:
            self.r_disp_n = float(r_disp_n)
        if r_force_n is None:
            self.r_force_n = None
        else:
            self.r_force_n = float(r_force_n)
        if u_force_n is None:
            self.u_force_n = None
        else:
            self.u_force_n = float(u_force_n)
        self.gamma_k1 = float(gamma_k1)
        self.gamma_k2 = float(gamma_k2)
        self.gamma_k3 = float(gamma_k3)
        self.gamma_k4 = float(gamma_k4)
        self.gamma_k_lim = float(gamma_k_lim)
        self.gamma_d1 = float(gamma_d1)
        self.gamma_d2 = float(gamma_d2)
        self.gamma_d3 = float(gamma_d3)
        self.gamma_d4 = float(gamma_d4)
        self.gamma_d_lim = float(gamma_d_lim)
        self.gamma_f1 = float(gamma_f1)
        self.gamma_f2 = float(gamma_f2)
        self.gamma_f3 = float(gamma_f3)
        self.gamma_f4 = float(gamma_f4)
        self.gamma_f_lim = float(gamma_f_lim)
        self.gamma_e = float(gamma_e)
        self.yield_stress = float(yield_stress)
        _given = [x is not None for x in (self.stress1n, self.strain1n, self.stress2n, self.strain2n, self.stress3n, self.strain3n, self.stress4n, self.strain4n)]
        if any(_given) and not all(_given):
            raise ValueError('stress1n, strain1n, stress2n, strain2n, stress3n, strain3n, stress4n, strain4n must be given together')
        _given = [x is not None for x in (self.r_disp_n, self.r_force_n, self.u_force_n)]
        if any(_given) and not all(_given):
            raise ValueError('r_disp_n, r_force_n, u_force_n must be given together')
        if (self.stress1n is None) != (self.r_disp_n is None):
            raise ValueError('The negative envelope and the negative unloading-reloading parameters must be given together')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.stress1p, self.strain1p, self.stress2p, self.strain2p, self.stress3p, self.strain3p, self.stress4p, self.strain4p]
        if self.stress1n is not None:
            self._parameters += [self.stress1n, self.strain1n, self.stress2n, self.strain2n, self.stress3n, self.strain3n, self.stress4n, self.strain4n]
        self._parameters += [self.r_disp_p, self.r_force_p, self.u_force_p]
        if self.r_disp_n is not None:
            self._parameters += [self.r_disp_n, self.r_force_n, self.u_force_n]
        self._parameters += [self.gamma_k1, self.gamma_k2, self.gamma_k3, self.gamma_k4, self.gamma_k_lim, self.gamma_d1, self.gamma_d2, self.gamma_d3, self.gamma_d4, self.gamma_d_lim, self.gamma_f1, self.gamma_f2, self.gamma_f3, self.gamma_f4, self.gamma_f_lim, self.gamma_e, self.yield_stress]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class SPSW02(UniaxialMaterialBase):
    """
    The SPSW02 UniaxialMaterial Class
    
    This command is used to construct a uniaxial material for the strip model of a steel plate shear wall (SPSW), with
    Menegotto-Pinto hysteretic response, strength degradation and failure. The strip properties are defined either from
    the plate geometry (give fpy, t, h and l) or directly (give fts, fcs, cmp_unldng_e_fac, sig_t_e_fac, sig_t_f_fac and
    eps_t_f_fac).
    """
    op_type = 'SPSW02'

    def __init__(self, osi, e0, b, fpy=None, t=None, h=None, l=None, fts=None, fcs=None, cmp_unldng_e_fac=None, sig_t_e_fac=None, sig_t_f_fac=None, eps_t_f_fac=None, r=None, eps_pc_fac=None, pst_cap_e_fac=None, gama=None, c=None, res_fac=None):
        """
        Initial method for SPSW02

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        e0: float
            Initial elastic modulus
        b: float
            Strain hardening ratio
        fpy: float, optional
            Geometry input: yield stress of the plate
        t: float, optional
            Geometry input: thickness of the plate
        h: float, optional
            Geometry input: height of the plate
        l: float, optional
            Geometry input: length of the plate
        fts: float, optional
            Params input: yield strength of the tension strip
        fcs: float, optional
            Params input: buckling strength of the compression strip
        cmp_unldng_e_fac: float, optional
            Params input: factor on the modulus for unloading from compression
        sig_t_e_fac: float, optional
            Params input: factor on the stress at which the tension strip reaches a given modulus, as a multiple of fcs
        sig_t_f_fac: float, optional
            Params input: factor on the tension stress, as a multiple of fts
        eps_t_f_fac: float, optional
            Params input: factor on the tension strain
        r: float, optional
            Parameter controlling the shape of the Menegotto-Pinto transition curve (optional, default=50)
        eps_pc_fac: float, optional
            Damage input: post-capping strain factor
        pst_cap_e_fac: float, optional
            Damage input: post-capping modulus factor
        gama: float, optional
            Damage input: factor of the failure energy
        c: float, optional
            Damage input: exponent of the energy damage rule
        res_fac: float, optional
            Damage input: residual strength factor

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.SPSW02(osi, e0=200000.0, b=0.02, fpy=350.0, t=3.0, h=3000.0, l=4000.0, r=25.0, eps_pc_fac=10.0, pst_cap_e_fac=0.01, gama=10000.0, c=1.0, res_fac=0.001)
        """
        self.osi = osi
        self.e0 = float(e0)
        self.b = float(b)
        if fpy is None:
            self.fpy = None
        else:
            self.fpy = float(fpy)
        if t is None:
            self.t = None
        else:
            self.t = float(t)
        if h is None:
            self.h = None
        else:
            self.h = float(h)
        if l is None:
            self.l = None
        else:
            self.l = float(l)
        if fts is None:
            self.fts = None
        else:
            self.fts = float(fts)
        if fcs is None:
            self.fcs = None
        else:
            self.fcs = float(fcs)
        if cmp_unldng_e_fac is None:
            self.cmp_unldng_e_fac = None
        else:
            self.cmp_unldng_e_fac = float(cmp_unldng_e_fac)
        if sig_t_e_fac is None:
            self.sig_t_e_fac = None
        else:
            self.sig_t_e_fac = float(sig_t_e_fac)
        if sig_t_f_fac is None:
            self.sig_t_f_fac = None
        else:
            self.sig_t_f_fac = float(sig_t_f_fac)
        if eps_t_f_fac is None:
            self.eps_t_f_fac = None
        else:
            self.eps_t_f_fac = float(eps_t_f_fac)
        if r is None:
            self.r = None
        else:
            self.r = float(r)
        if eps_pc_fac is None:
            self.eps_pc_fac = None
        else:
            self.eps_pc_fac = float(eps_pc_fac)
        if pst_cap_e_fac is None:
            self.pst_cap_e_fac = None
        else:
            self.pst_cap_e_fac = float(pst_cap_e_fac)
        if gama is None:
            self.gama = None
        else:
            self.gama = float(gama)
        if c is None:
            self.c = None
        else:
            self.c = float(c)
        if res_fac is None:
            self.res_fac = None
        else:
            self.res_fac = float(res_fac)
        _given = [x is not None for x in (self.fpy, self.t, self.h, self.l)]
        if any(_given) and not all(_given):
            raise ValueError('fpy, t, h, l must be given together')
        _given = [x is not None for x in (self.fts, self.fcs, self.cmp_unldng_e_fac, self.sig_t_e_fac, self.sig_t_f_fac, self.eps_t_f_fac)]
        if any(_given) and not all(_given):
            raise ValueError('fts, fcs, cmp_unldng_e_fac, sig_t_e_fac, sig_t_f_fac, eps_t_f_fac must be given together')
        _given = [x is not None for x in (self.eps_pc_fac, self.pst_cap_e_fac, self.gama, self.c, self.res_fac)]
        if any(_given) and not all(_given):
            raise ValueError('eps_pc_fac, pst_cap_e_fac, gama, c, res_fac must be given together')
        if self.fpy is None and self.fts is None:
            raise ValueError('Give either the geometry group (fpy, t, h, l) or the params group (fts, fcs, cmp_unldng_e_fac, sig_t_e_fac, sig_t_f_fac, eps_t_f_fac)')
        if self.fpy is not None and self.fts is not None:
            raise ValueError('The geometry group and the params group cannot both be given')
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag]
        self._parameters += [self.e0, self.b]
        if self.fpy is not None:
            self._parameters += ['-geom', self.fpy, self.t, self.h, self.l]
        else:
            self._parameters += ['-params', self.fts, self.fcs, self.cmp_unldng_e_fac, self.sig_t_e_fac, self.sig_t_f_fac, self.eps_t_f_fac]
        if self.r is not None or self.eps_pc_fac is not None:
            # OpenSees reads the damage parameters only after the -R flag, so use its default R=50 if r is not given
            self._parameters += ['-R', 50.0 if self.r is None else self.r]
        if self.eps_pc_fac is not None:
            self._parameters += ['-Damage', self.eps_pc_fac, self.pst_cap_e_fac, self.gama, self.c, self.res_fac]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Trilinwp(UniaxialMaterialBase):
    """
    The Trilinwp UniaxialMaterial Class
    
    This command is used to construct a trilinear hysteretic material with pinching and damage, whose envelope depends
    on the axial load (given as the strain rate when the material is used in a fiber section or zero-length element).
    The deformation must increase along the positive envelope and decrease along the negative envelope.
    """
    op_type = 'Trilinwp'

    def __init__(self, osi, fcrp, dcrp, fyp, dyp, fup, dup, fcrn, dcrn, fyn, dyn, fun, dun, px, py, d1, d2, beta, pt, pb, itype):
        """
        Initial method for Trilinwp

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fcrp: float
            Cracking force of the positive envelope
        dcrp: float
            Cracking deformation of the positive envelope
        fyp: float
            Yield force of the positive envelope
        dyp: float
            Yield deformation of the positive envelope
        fup: float
            Ultimate force of the positive envelope
        dup: float
            Ultimate deformation of the positive envelope
        fcrn: float
            Cracking force of the negative envelope (negative value)
        dcrn: float
            Cracking deformation of the negative envelope (negative value)
        fyn: float
            Yield force of the negative envelope (negative value)
        dyn: float
            Yield deformation of the negative envelope (negative value)
        fun: float
            Ultimate force of the negative envelope (negative value)
        dun: float
            Ultimate deformation of the negative envelope (negative value)
        px: float
            Pinching factor for deformation during reloading
        py: float
            Pinching factor for force during reloading
        d1: float
            Damage factor due to ductility
        d2: float
            Damage factor due to energy
        beta: float
            Power used to determine the degraded unloading stiffness based on ductility
        pt: float
            Axial load in tension that defines the envelope
        pb: float
            Axial load in compression at balanced failure (negative value)
        itype: int
            Type of envelope (1=flexure, 2=shear)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Trilinwp(osi, fcrp=25.0, dcrp=0.002, fyp=60.0, dyp=0.01, fup=75.0, dup=0.03, fcrn=-25.0, dcrn=-0.002, fyn=-60.0, dyn=-0.01, fun=-75.0, dun=-0.03, px=0.5, py=0.5, d1=0.1, d2=0.1, beta=0.4, pt=1000.0, pb=-1000.0, itype=1)
        """
        self.osi = osi
        self.fcrp = float(fcrp)
        self.dcrp = float(dcrp)
        self.fyp = float(fyp)
        self.dyp = float(dyp)
        self.fup = float(fup)
        self.dup = float(dup)
        self.fcrn = float(fcrn)
        self.dcrn = float(dcrn)
        self.fyn = float(fyn)
        self.dyn = float(dyn)
        self.fun = float(fun)
        self.dun = float(dun)
        self.px = float(px)
        self.py = float(py)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.beta = float(beta)
        self.pt = float(pt)
        self.pb = float(pb)
        self.itype = int(itype)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fcrp, self.dcrp, self.fyp, self.dyp, self.fup, self.dup, self.fcrn, self.dcrn, self.fyn, self.dyn, self.fun, self.dun, self.px, self.py, self.d1, self.d2, self.beta, self.pt, self.pb, self.itype]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class Trilinwp2(UniaxialMaterialBase):
    """
    The Trilinwp2 UniaxialMaterial Class
    
    This command is used to construct a trilinear hysteretic material with pinching and damage, whose envelope depends
    on the axial load. The negative envelope is the mirror image of the positive envelope. The deformation must increase
    along the envelope.
    """
    op_type = 'Trilinwp2'

    def __init__(self, osi, fcrp, dcrp, fyp, dyp, fup, dup, px, py, d1, d2, beta, pt, pb, pc, mb, itype):
        """
        Initial method for Trilinwp2

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        fcrp: float
            Cracking force of the positive envelope
        dcrp: float
            Cracking deformation of the positive envelope
        fyp: float
            Yield force of the positive envelope
        dyp: float
            Yield deformation of the positive envelope
        fup: float
            Ultimate force of the positive envelope
        dup: float
            Ultimate deformation of the positive envelope
        px: float
            Pinching factor for deformation during reloading
        py: float
            Pinching factor for force during reloading
        d1: float
            Damage factor due to ductility
        d2: float
            Damage factor due to energy
        beta: float
            Power used to determine the degraded unloading stiffness based on ductility
        pt: float
            Axial load in tension that defines the envelope
        pb: float
            Axial load in compression at balanced failure (negative value)
        pc: float
            Axial compression capacity (negative value, not used yet by OpenSees)
        mb: float
            Balanced moment (not used yet by OpenSees)
        itype: int
            Type of envelope (1=flexure, 2=shear)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.Trilinwp2(osi, fcrp=25.0, dcrp=0.002, fyp=60.0, dyp=0.01, fup=75.0, dup=0.03, px=0.5, py=0.5, d1=0.1, d2=0.1, beta=0.4, pt=1000.0, pb=-1000.0, pc=-2000.0, mb=10.0, itype=1)
        """
        self.osi = osi
        self.fcrp = float(fcrp)
        self.dcrp = float(dcrp)
        self.fyp = float(fyp)
        self.dyp = float(dyp)
        self.fup = float(fup)
        self.dup = float(dup)
        self.px = float(px)
        self.py = float(py)
        self.d1 = float(d1)
        self.d2 = float(d2)
        self.beta = float(beta)
        self.pt = float(pt)
        self.pb = float(pb)
        self.pc = float(pc)
        self.mb = float(mb)
        self.itype = int(itype)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.fcrp, self.dcrp, self.fyp, self.dyp, self.fup, self.dup, self.px, self.py, self.d1, self.d2, self.beta, self.pt, self.pb, self.pc, self.mb, self.itype]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)
