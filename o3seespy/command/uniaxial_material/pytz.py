from o3seespy.command.uniaxial_material.base_material import UniaxialMaterialBase



class PySimple1(UniaxialMaterialBase):
    """
    The PySimple1 UniaxialMaterial Class
    
    This command is used to construct a PySimple1 uniaxial material object.
    """
    op_type = 'PySimple1'

    def __init__(self, osi, soil_type, pult, y50, cd, c=0.0):
        """
        Initial method for PySimple1

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        soil_type: int
            Soiltype = 1 backbone of p-y curve approximates matlock (1970) soft clay relation. soiltype = 2 backbone of
            p-y curve approximates api (1993) sand relation.
        pult: float
            Ultimate capacity of the p-y material. note that "p" or "pult" are distributed loads [force per length of
            pile] in common design equations, but are both loads for this uniaxial_material [i.e., distributed load times the
            tributary length of the pile].
        y50: float
            Displacement at which 50% of pult is mobilized in monotonic loading.
        cd: float
            Variable that sets the drag resistance within a fully-mobilized gap as cd*pult.
        c: float, optional
            The viscous damping term (dashpot) on the far-field (elastic) component of the displacement rate (velocity).
            (optional default = 0.0). nonzero c values are used to represent radiation damping effects

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.PySimple1(osi, soil_type=1, pult=1.0, y50=1.0, cd=1.0, c=0.0)
        """
        self.osi = osi
        self.soil_type = int(soil_type)
        self.pult = float(pult)
        self.y50 = float(y50)
        self.cd = float(cd)
        self.c = float(c)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.soil_type, self.pult, self.y50, self.cd, self.c]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TzSimple1(UniaxialMaterialBase):
    """
    The TzSimple1 UniaxialMaterial Class
    
    This command is used to construct a TzSimple1 uniaxial material object.
    """
    op_type = 'TzSimple1'

    def __init__(self, osi, soil_type, tult, z50, c=0.0):
        """
        Initial method for TzSimple1

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        soil_type: int
            Soiltype = 1 backbone of t-z curve approximates reese and o'neill (1987). soiltype = 2 backbone of t-z curve
            approximates mosher (1984) relation.
        tult: float
            Ultimate capacity of the t-z material. see note 1.
        z50: float
            Displacement at which 50% of tult is mobilized in monotonic loading.
        c: float, optional
            The viscous damping term (dashpot) on the far-field (elastic) component of the displacement rate (velocity).
            (optional default = 0.0). see note 2.

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.TzSimple1(osi, soil_type=1, tult=1.0, z50=1.0, c=0.0)
        """
        self.osi = osi
        self.soil_type = int(soil_type)
        self.tult = float(tult)
        self.z50 = float(z50)
        self.c = float(c)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.soil_type, self.tult, self.z50, self.c]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class QzSimple1(UniaxialMaterialBase):
    """
    The QzSimple1 UniaxialMaterial Class
    
    This command is used to construct a QzSimple1 uniaxial material object.
    """
    op_type = 'QzSimple1'

    def __init__(self, osi, qz_type, qult, z50, suction=0.0, c=0.0):
        """
        Initial method for QzSimple1

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        qz_type: int
            Qztype = 1 backbone of q-z curve approximates reese and o'neill's (1987) relation for drilled shafts in
            clay. qztype = 2 backbone of q-z curve approximates vijayvergiya's (1977) relation for piles in sand.
        qult: float
            Ultimate capacity of the q-z material. see note 1.
        z50: float
            Displacement at which 50% of qult is mobilized in monotonic loading. see note 2.
        suction: float, optional
            Uplift resistance is equal to suction*qult. default = 0.0. the value of suction must be 0.0 to 0.1.*
        c: float, optional
            The viscous damping term (dashpot) on the far-field (elastic) component of the displacement rate (velocity).
            default = 0.0. nonzero c values are used to represent radiation damping effects.*

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.QzSimple1(osi, qz_type=1, qult=1.0, z50=1.0, suction=0.0, c=0.0)
        """
        self.osi = osi
        self.qz_type = int(qz_type)
        self.qult = float(qult)
        self.z50 = float(z50)
        self.suction = float(suction)
        self.c = float(c)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.qz_type, self.qult, self.z50, self.suction, self.c]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


def _tag_of(obj):
    """Return the tag of an o3seespy object, or the integer tag itself"""
    if hasattr(obj, 'tag'):
        return int(obj.tag)
    return int(obj)


def _liq_source_args(ele1, ele2, time_series):
    """Build the trailing arguments of the *Liq1 materials (two solid element tags, or a time series)"""
    if time_series is not None:
        if ele1 is not None or ele2 is not None:
            raise ValueError('Give either ele1 and ele2, or time_series, not both')
        return ['-timeSeries', _tag_of(time_series)]
    if ele1 is None or ele2 is None:
        raise ValueError('Both ele1 and ele2 are required unless time_series is given')
    return [_tag_of(ele1), _tag_of(ele2)]


class PyLiq1(UniaxialMaterialBase):
    """
    The PyLiq1 UniaxialMaterial Class

    This command is used to construct a uniaxial p-y material that incorporates liquefaction effects. The mean
    effective stress is taken from two solid elements or from a time series.
    """
    op_type = 'PyLiq1'

    def __init__(self, osi, soil_type, pult, y50, cd, c, p_res, ele1=None, ele2=None, time_series=None):
        """
        Initial method for PyLiq1

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        soil_type: int
            Soiltype = 1 backbone of p-y curve approximates matlock (1970) soft clay relation. soiltype = 2 backbone of
            p-y curve approximates api (1993) sand relation.
        pult: float
            Ultimate capacity of the p-y material. note that "p" or "pult" are distributed loads [force per length of
            pile] in common design equations, but are both loads for this uniaxial_material [i.e., distributed load times the
            tributary length of the pile].
        y50: float
            Displacement at which 50% of pult is mobilized in monotonic loading.
        cd: float
            Variable that sets the drag resistance within a fully-mobilized gap as cd*pult.
        c: float
            The viscous damping term (dashpot) on the far-field (elastic) component of the displacement rate (velocity).
            (optional default = 0.0). nonzero c values are used to represent radiation damping effects
        p_res: float
            Sets the minimum (or residual) peak resistance that the material retains as the adjacent solid soil elements
            liquefy
        ele1: obj or int, optional
            Element (or element tag) of the first solid element from which pyliq1 will obtain mean effective
            stresses and excess pore pressures. Required together with ele2 unless time_series is given.
        ele2: obj or int, optional
            Element (or element tag) of the second solid element
        time_series: obj, optional
            Alternatively to ele1 and ele2, mean effective stress can be supplied by a time series (sent as
            ``'-timeSeries'`` and the series tag).

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> ts = o3.time_series.Constant(osi, factor=1.0)
        >>> o3.uniaxial_material.PyLiq1(osi, soil_type=1, pult=100.0, y50=0.01, cd=0.3, c=0.0, p_res=0.1, time_series=ts)
        """
        self.osi = osi
        self.soil_type = int(soil_type)
        self.pult = float(pult)
        self.y50 = float(y50)
        self.cd = float(cd)
        self.c = float(c)
        self.p_res = float(p_res)
        self.ele1 = ele1
        self.ele2 = ele2
        self.time_series = time_series
        src_args = _liq_source_args(ele1, ele2, time_series)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.soil_type, self.pult, self.y50, self.cd, self.c, self.p_res]
        self._parameters += src_args
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_update_material_stage(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'updateMaterialStage', value, ele, eles)


class TzLiq1(UniaxialMaterialBase):
    """
    The TzLiq1 UniaxialMaterial Class

    This command is used to construct a uniaxial t-z material that incorporates liquefaction effects. The mean
    effective stress is taken from two solid elements or from a time series.
    """
    op_type = 'TzLiq1'

    def __init__(self, osi, tz_type, tult, z50, c, ele1=None, ele2=None, time_series=None):
        """
        Initial method for TzLiq1

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        tz_type: int
            Tztype = 1 backbone of t-z curve approximates reese and o'neill (1987). tztype = 2 backbone of t-z curve
            approximates mosher (1984) relation.
        tult: float
            Ultimate capacity of the t-z material. see note 1.
        z50: float
            Displacement at which 50% of tult is mobilized in monotonic loading.
        c: float
            The viscous damping term (dashpot) on the far-field (elastic) component of the displacement rate (velocity).
        ele1: obj or int, optional
            Element (or element tag) of the first solid element from which tzliq1 will obtain mean effective
            stresses and excess pore pressures. Required together with ele2 unless time_series is given.
        ele2: obj or int, optional
            Element (or element tag) of the second solid element
        time_series: obj, optional
            Alternatively to ele1 and ele2, mean effective stress can be supplied by a time series (sent as
            ``'-timeSeries'`` and the series tag).

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> ts = o3.time_series.Constant(osi, factor=1.0)
        >>> o3.uniaxial_material.TzLiq1(osi, tz_type=1, tult=10.0, z50=0.005, c=0.0, time_series=ts)
        """
        self.osi = osi
        self.tz_type = int(tz_type)
        self.tult = float(tult)
        self.z50 = float(z50)
        self.c = float(c)
        self.ele1 = ele1
        self.ele2 = ele2
        self.time_series = time_series
        src_args = _liq_source_args(ele1, ele2, time_series)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.tz_type, self.tult, self.z50, self.c]
        self._parameters += src_args
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_update_material_stage(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'updateMaterialStage', value, ele, eles)


class QzLiq1(UniaxialMaterialBase):
    """
    The QzLiq1 UniaxialMaterial Class

    This command is used to construct a uniaxial q-z material that incorporates liquefaction effects. The mean
    effective stress is taken from two solid elements or from a time series.
    """
    op_type = 'QzLiq1'

    def __init__(self, osi, qz_type, qult, z50, suction, c, alpha, ele1=None, ele2=None, time_series=None):
        """
        Initial method for QzLiq1

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        qz_type: int
            Qztype = 1 backbone of q-z curve approximates reese and o'neill's (1987) relation for drilled shafts in
            clay. qztype = 2 backbone of q-z curve approximates vijayvergiya's (1977) relation for piles in sand.
        qult: float
            Ultimate capacity of the q-z material.
        z50: float
            Displacement at which 50% of qult is mobilized in monotonic loading.
        suction: float
            Uplift resistance is equal to suction*qult (0.0 to 0.1).
        c: float
            The viscous damping term (dashpot).
        alpha: float
            Exponent defining the extent of non-linearity in the capacity and stiffness with excess pore pressure
            ratio ru (capacity and tangent are scaled by (1-ru)**alpha).
        ele1: obj or int, optional
            Element (or element tag) of the first solid element from which qzliq1 will obtain mean effective
            stresses and excess pore pressures. Required together with ele2 unless time_series is given.
        ele2: obj or int, optional
            Element (or element tag) of the second solid element
        time_series: obj, optional
            Alternatively to ele1 and ele2, mean effective stress can be supplied by a time series (sent as
            ``'-timeSeries'`` and the series tag).

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> ts = o3.time_series.Constant(osi, factor=1.0)
        >>> o3.uniaxial_material.QzLiq1(osi, qz_type=2, qult=500.0, z50=0.01, suction=0.0, c=0.0, alpha=0.3, time_series=ts)
        """
        self.osi = osi
        self.qz_type = int(qz_type)
        self.qult = float(qult)
        self.z50 = float(z50)
        self.suction = float(suction)
        self.c = float(c)
        self.alpha = float(alpha)
        self.ele1 = ele1
        self.ele2 = ele2
        self.time_series = time_series
        src_args = _liq_source_args(ele1, ele2, time_series)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.qz_type, self.qult, self.z50, self.suction, self.c,
                            self.alpha]
        self._parameters += src_args
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)

    def set_update_material_stage(self, value, ele=None, eles=None):
        self.set_parameter(self.osi, 'updateMaterialStage', value, ele, eles)


class QbSandCPT(UniaxialMaterialBase):
    """
    The QbSandCPT UniaxialMaterial Class

    This command is used to construct a uniaxial q-z (end-bearing) material according to the unified CPT-based
    method for driven piles in sand (Lehane et al., 2020).
    """
    op_type = 'QbSandCPT'

    def __init__(self, osi, qp, d, t, d_cpt):
        """
        Initial method for QbSandCPT

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        qp: float
            Average cone tip resistance at the pile tip level (kPa)
        d: float
            Pile outside diameter (m)
        t: float
            Pile wall thickness (m), use 0.0 for a closed-ended pile
        d_cpt: float
            Diameter of the standard CPT probe (m), 0.0357 m

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.QbSandCPT(osi, qp=15000.0, d=0.762, t=0.025, d_cpt=0.0357)
        """
        self.osi = osi
        self.qp = float(qp)
        self.d = float(d)
        self.t = float(t)
        self.d_cpt = float(d_cpt)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.qp, self.d, self.t, self.d_cpt]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class TzSandCPT(UniaxialMaterialBase):
    """
    The TzSandCPT UniaxialMaterial Class

    This command is used to construct a uniaxial t-z (shaft friction) material according to the unified CPT-based
    method for driven piles in sand (Lehane et al., 2020).
    """
    op_type = 'TzSandCPT'

    def __init__(self, osi, qc, sigma, d, t, h, dz, d_cpt, pa, delta_f=None):
        """
        Initial method for TzSandCPT

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        qc: float
            Cone tip resistance at the spring depth (kPa)
        sigma: float
            Vertical effective soil stress at the spring depth (kPa)
        d: float
            Pile outside diameter (m)
        t: float
            Pile wall thickness (m)
        h: float
            Distance from the spring to the pile tip (m)
        dz: float
            Local pile length tributary to the spring (m)
        d_cpt: float
            Diameter of the standard CPT probe (m), 0.0357 m
        pa: float
            Atmospheric pressure (kPa)
        delta_f: float, optional
            Interface friction angle in degrees (optional, default=29.0)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.TzSandCPT(osi, qc=10000.0, sigma=100.0, d=0.762, t=0.025, h=20.0, dz=1.0, d_cpt=0.0357, pa=100.0, delta_f=29.0)
        """
        self.osi = osi
        self.qc = float(qc)
        self.sigma = float(sigma)
        self.d = float(d)
        self.t = float(t)
        self.h = float(h)
        self.dz = float(dz)
        self.d_cpt = float(d_cpt)
        self.pa = float(pa)
        if delta_f is None:
            self.delta_f = None
        else:
            self.delta_f = float(delta_f)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.qc, self.sigma, self.d, self.t, self.h, self.dz,
                            self.d_cpt, self.pa]
        if self.delta_f is not None:
            self._parameters += [self.delta_f]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)


class PYUCLA(UniaxialMaterialBase):
    """
    The PYUCLA UniaxialMaterial Class

    This command is used to construct the pyUCLA uniaxial p-y material (Taciroglu, Rha and Wallace, UCLA; implemented
    by Shin and Arduino, U. Washington).
    """
    op_type = 'pyUCLA'

    def __init__(self, osi, soil_type, pult, y50, cd):
        """
        Initial method for PYUCLA

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        soil_type: int
            Soil type flag
        pult: float
            Ultimate capacity of the p-y material
        y50: float
            Displacement at which 50% of pult is mobilized
        cd: float
            Drag resistance ratio

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> o3.uniaxial_material.PYUCLA(osi, soil_type=1, pult=100.0, y50=0.01, cd=0.3)
        """
        self.osi = osi
        self.soil_type = int(soil_type)
        self.pult = float(pult)
        self.y50 = float(y50)
        self.cd = float(cd)
        if osi is not None:
            osi.n_mat += 1
            self._tag = osi.n_mat
        self._parameters = [self.op_type, self._tag, self.soil_type, self.pult, self.y50, self.cd]
        if osi is None:
            self.built = 0
        if osi is not None:
            self.to_process(osi)
