import o3seespy as o3
import pytest

from tests.commands.backend import openseespy_older_than


def test_pressure_depend_multi_yield():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.PressureDependMultiYield(osi, nd=2, rho=1.7, g_mod_ref=6.0e4, bulk_mod_ref=16.0e4, phi=31., peak_strain=0.1, p_ref=101,
                 d=0.5, pt_ang=31., con_rate=0.21, dil_rates=[0., 0.], liquefac=[10, 0.02, 1], n_surf=20.0,
                 e_init=0.85, cs_params=None, c=0.3)


def test_pressure_depend_multi_yield02():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.PressureDependMultiYield02(osi, nd=2, rho=1.7, g_mod_ref=6.0e4, bulk_mod_ref=16.0e4, phi=31.,
                                            peak_strain=0.1, p_ref=101,
                                            d=0.5, pt_ang=31., con_rates=[0.08, 5, 0.18], dil_rates=[0., 3., 0.],
                                            liquefac=[1, 0.], n_surf=20.0,
                                            e_init=0.85, cs_params=None, c=0.3)


def test_multi_yield_surface_clay():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    o3.nd_material.MultiYieldSurfaceClay(osi, nd=2, rho=1.5, ref_shear_modul=15000.0, ref_bulk_modul=75000.0, cohesi=30.0, peak_shear_stra=0.1)


@pytest.mark.skipif(openseespy_older_than((3, 8)),
                    reason='openseespy 3.7 rejects the numberOfYieldSurf argument ("invalid numberOfYieldSurf")')
def test_pressure_independ_multi_yield():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    o3.nd_material.PressureIndependMultiYield(osi, nd=2, rho=1.8, g_mod_ref=1.3e4, bulk_mod_ref=6.5e4, cohesion=37.0,
                                              peak_strain=0.1, phi=0.0, p_ref=80.0, d=0.0, n_surf=20)


def test_pressure_depend_multi_yield03():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    o3.nd_material.PressureDependMultiYield03(osi, nd=2, rho=2.0, ref_shear_modul=9.0e4, ref_bulk_modul=2.2e5,
                                              friction_ang=33.0, peak_shear_stra=0.1, ref_press=80.0,
                                              press_depend_coe=0.5, pt_ang=27.0, m_type=0, ca=0.03, cb=5.0, cc=0.2,
                                              cd=16.0, ce=0.0, da=0.15, db=3.0, dc=0.0)
