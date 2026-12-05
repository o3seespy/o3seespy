import o3seespy as o3  # for testing only
import pytest


class _TagRef(object):
    """Stand-in for an OpenSees object that has no o3seespy wrapper, only a tag"""
    def __init__(self, tag):
        self.tag = tag


def test_initial_state_analysis_wrapper():
    osi = o3.OpenSeesInstance(ndm=2)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
    o3.nd_material.InitialStateAnalysisWrapper(osi, n_d_mat=mat, n_dim=1)


def test_init_stress_nd_material():
    # InitStressNDMaterial calls getCopy() with no arguments, which the generic ElasticIsotropic
    # (ElasticIsotropicMaterial base class) does not implement, so wrap ElasticIsotropic3D instead.
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    osi.n_mat += 1
    mat = _TagRef(osi.n_mat)
    osi.to_process('nDMaterial', ['ElasticIsotropic3D', mat.tag, 30.0e3, 0.3, 0.0])
    o3.nd_material.InitStressNDMaterial(osi, other=mat, init_stress=-100.0, n_dim=3)


def test_init_strain():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    o3.nd_material.InitStrain(osi, other=mat, eps_11=0.001)


def test_init_strain_nd_material():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    o3.nd_material.InitStrainNDMaterial(osi, other=mat, init_strain=0.001, n_dim=3)


def test_beam_fiber():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    o3.nd_material.BeamFiber(osi, other=mat)


def test_beam_fiber_material_alias():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    o3.nd_material.BeamFiberMaterial(osi, other=mat)


def test_beam_fiber2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    o3.nd_material.BeamFiber2d(osi, other=mat)


def test_beam_fiber2d_ps():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    o3.nd_material.BeamFiber2dPS(osi, other=mat)


def test_j2_beam_fiber():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    o3.nd_material.J2BeamFiber(osi, e_mod=200.0e3, nu=0.3, sig_y=250.0, h_iso=0.0, h_kin=1000.0)


def test_j2_plate_fibre():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    o3.nd_material.J2PlateFibre(osi, e_mod=200.0e3, nu=0.3, sig_y=250.0, h_iso=0.0, h_kin=1000.0, rho=0.0, sig_yn=250.0)


def test_min_max():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    o3.nd_material.MinMax(osi, other=mat, min_strain=-0.01, max_strain=0.01)


def test_parallel3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    mat_a = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    mat_b = o3.nd_material.ElasticIsotropic(osi, e_mod=10.0e3, nu=0.2, rho=0.0)
    o3.nd_material.Parallel3D(osi, mats=[mat_a, mat_b], weights=[0.4, 0.6])


def test_series3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    mat_a = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.3, rho=0.0)
    mat_b = o3.nd_material.ElasticIsotropic(osi, e_mod=10.0e3, nu=0.2, rho=0.0)
    o3.nd_material.Series3D(osi, mats=[mat_a, mat_b], weights=[0.4, 0.6], max_iter=20, rel_tol=1.0e-5, abs_tol=1.0e-9)


def test_elastic_isotropic3d_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.ElasticIsotropic3DThermal(osi, e_mod=30.0e3, nu=0.2, rho=2.4e-9, alpha=1.0e-5)


def test_elastic_isotropic_thermal_alias():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.ElasticIsotropicThermal(osi, e_mod=30.0e3, nu=0.2, rho=2.4e-9, alpha=1.0e-5, soft='-cSoft')


def test_j2_plasticity_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.J2PlasticityThermal(osi, k_mod=25.0e3, g_mod=11.5e3, sig0=250.0, sig_inf=300.0, delta=10.0, big_h=1000.0)


def test_j2_thermal_alias():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.J2Thermal(osi, k_mod=25.0e3, g_mod=11.5e3, sig0=250.0, sig_inf=300.0, delta=10.0, big_h=1000.0, eta=0.0)


def test_plate_fiber_material_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    mat = o3.nd_material.ElasticIsotropic3DThermal(osi, e_mod=30.0e3, nu=0.2, rho=2.4e-9, alpha=1.0e-5)
    o3.nd_material.PlateFiberMaterialThermal(osi, other=mat)


def test_plate_fiber_thermal_alias():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    mat = o3.nd_material.ElasticIsotropic3DThermal(osi, e_mod=30.0e3, nu=0.2, rho=2.4e-9, alpha=1.0e-5)
    o3.nd_material.PlateFiberThermal(osi, other=mat)


def test_plate_from_plane_stress_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e3, nu=0.2, rho=0.0)
    o3.nd_material.PlateFromPlaneStressThermal(osi, other=mat, g_mod=12.5e3)


def test_plate_rebar_material_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    mat = o3.uniaxial_material.Steel01(osi, fy=300.0, e0=200.0e3, b=0.01)
    o3.nd_material.PlateRebarMaterialThermal(osi, other=mat, angle=90.0)


def test_plate_rebar_thermal_alias():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    mat = o3.uniaxial_material.Steel01(osi, fy=300.0, e0=200.0e3, b=0.01)
    o3.nd_material.PlateRebarThermal(osi, other=mat, angle=0.0)
