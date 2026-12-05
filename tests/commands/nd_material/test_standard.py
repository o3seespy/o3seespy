import o3seespy as o3  # for testing only
import pytest

from tests.commands.backend import needs_openseespy_3_8


def test_elastic_isotropic():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)


def test_elastic_isotropic_prebuild():
    mat = o3.nd_material.ElasticIsotropic(None, e_mod=1.0, nu=1.0, rho=0.0)
    osi = o3.OpenSeesInstance(ndm=2)
    mat.build(osi)


def test_elastic_orthotropic():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.ElasticOrthotropic(osi, ex=1.0, ey=1.0, ez=1.0, nu_xy=1.0, nu_yz=1.0, nu_zx=1.0, gxy=1.0, gyz=1.0, gzx=1.0, rho=0.0)


def test_j2plasticity():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.J2Plasticity(osi, k_mod=1.0, g_mod=1.0, sig0=1.0, sig_inf=1.0, delta=1.0, big_h=1.0)


def test_drucker_prager():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.DruckerPrager(osi, k_mod=1.0, g_mod=1.0, sigma_y=1.0, rho=1.0, rho_bar=1.0, kinf=1.0, ko=1.0, delta1=1.0, delta2=1.0, big_h=1.0, theta=1.0, den=1.0, p_atm=101e3)


@pytest.mark.skip(reason='Damage2p cannot be built: its source (OPS_Damage2p) is not in the OpenSees repository and is only '
                         'compiled with _HAVE_Damage2p, the Tcl builder reports "Damage2p source code not available"')
def test_damage2p():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.Damage2p(osi, fcc=-30.0, fct=3.0, e_mod=30000.0, ni=0.15, gt=0.0003, gc=0.012, rho_bar=0.2, big_h=7500.0, theta=0.5, tangent=0)


def test_plane_stress():
    osi = o3.OpenSeesInstance(ndm=3)
    mat_3d = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
    o3.nd_material.PlaneStress(osi, mat3d=mat_3d)


def test_plane_strain():
    osi = o3.OpenSeesInstance(ndm=2)
    mat_3d = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
    o3.nd_material.PlaneStrain(osi, mat3d=mat_3d)


def test_multiaxial_cyclic_plasticity():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.MultiaxialCyclicPlasticity(osi, rho=1.0, k_mod=1.0, g_mod=1.0, su=1.0, ho=1.0, h=1.0, m=1.0, beta=1.0, k_coeff=1.0)


def test_bounding_cam_clay():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.BoundingCamClay(osi, mass_density=1.0, big_c=1.0, bulk_mod=1.0, ocr=1.0, mu_o=1.0, alpha=1.0, lamb=1.0, h=1.0, m=1.0)


def test_plate_fiber():
    osi = o3.OpenSeesInstance(ndm=3)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
    o3.nd_material.PlateFiber(osi, three_d=mat)


def test_fsam():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    s_x = o3.uniaxial_material.Elastic(osi, e_mod=200000.0, eta=0.0, eneg=None)
    s_y = o3.uniaxial_material.Elastic(osi, e_mod=200000.0, eta=0.0, eneg=None)
    conc = o3.uniaxial_material.ConcreteCM(osi, fpcc=-41.4, epcc=-0.0021, ec=31000.0, rc=7.3, xcrn=2.3, ft=2.7, et=0.00008,
                                           rt=1.2, xcrp=10000.0)
    o3.nd_material.FSAM(osi, rho=0.0, s_x=s_x, s_y=s_y, conc=conc, rou_x=0.0027, rou_y=0.0027, nu=0.2, alfadow=0.012)


def test_manzari_dafalias():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.ManzariDafalias(osi, g0=111.0, nu=0.05, e_init=0.72, m_c=1.27, c_c=0.712, lambda_c=0.049, e_0=0.845,
                                    ksi=0.27, p_atm=101.3, m_yield=0.01, h_0=5.95, c_h=1.01, n_b=2.0, a_0=1.06, n_d=1.17,
                                   z_max=4.0, c_z=600.0, den=1.6)

def test_sanisandms():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.SAniSandMS(osi, g0=111.0, nu=0.05, e_init=0.72, m_c=1.27, c_c=0.712, lambda_c=0.049, e_0=0.845,
     ksi=0.27, p_atm=101.3, m_yield=0.01, h_0=5.95, c_h=1.01, n_b=2.0, a_0=1.06, n_d=1.17, zeta=0.0005, mu0=260.0,
                              beta=1, den=1.6)


def test_pm4sand():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.PM4Sand(osi, d_r=1.0, g_o=1.0, h_po=1.0, den=1.0, p_atm=1.0, h_o=1.0, e_max=1.0, e_min=1.0, n_b=1.0, n_d=1.0, a_do=1.0, z_max=1.0, c_z=1.0, c_e=1.0, phi_cv=1.0, nu=1.0, g_degr=1.0, c_dr=1.0, c_kaf=1.0, q_bolt=1.0, r_bolt=1.0, m_par=1.0, f_sed=1.0, p_sed=1.0)


def test_stress_density_model():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.StressDensity(osi, den=1.8, e_init=0.8, big_a=250.0, n=0.6, nu=0.1, a1=0.58, b1=0.023, a2=230.0, b2=65.0, a3=79.0, b3=16.0, fd=4.0, mu_0=0.22, mu_cyc=0.0, sc=0.0055, big_m=0.607, p_atm=98.1)


def test_acoustic_medium():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.AcousticMedium(osi, k_mod=1.0, rho=1.0)


def test_j23d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.J23D(osi, g_mod=76923.0, k_mod=166667.0, sig0=400.0, h_kin=0.0, h_iso=2000.0)


def test_simplified3dj2_alias():
    assert o3.nd_material.Simplified3DJ2 is o3.nd_material.J23D


def test_plane_stress_simplified_j2():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.PlaneStressSimplifiedJ2(osi, g_mod=76923.0, k_mod=166667.0, sig0=400.0, h_kin=0.0, h_iso=2000.0)


def test_elastic_isotropic_3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.ElasticIsotropic3D(osi, e_mod=30000.0, nu=0.2, rho=2.4e-9)


def test_elastic_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.ElasticPlaneStress(osi, e_mod=30000.0, nu=0.2, rho=2.4e-9)


def test_elastic_orthotropic_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.ElasticOrthotropicPlaneStress(osi, e1=140000.0, e2=10000.0, nu12=0.3, nu21=0.0214, g12=5000.0, rho=1.6e-9)


def test_pressure_dependent_elastic_3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.PressureDependentElastic3D(osi, e_mod=20000.0, nu=0.3, rho=1.8, exp0=0.5, p_ref=100.0, p_cutoff=1.0)


def test_orthotropic():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    iso_mat = o3.nd_material.ElasticIsotropic(osi, e_mod=200000.0, nu=0.3, rho=0.0)
    o3.nd_material.Orthotropic(osi, iso_mat=iso_mat, ex=300000.0, ey=200000.0, ez=200000.0, gxy=76923.0, gyz=76923.0,
                               gzx=76923.0, nu_xy=0.3, nu_yz=0.3, nu_zx=0.3, asigma_xx=0.667, asigma_yy=1.0,
                               asigma_zz=1.0, asigma_xyxy=1.0, asigma_yzyz=1.0, asigma_xzxz=1.0)


def test_plastic_damage_concrete_3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.PlasticDamageConcrete3d(osi, e_mod=30000.0, nu=0.2, ft=3.0, fc=30.0, beta=0.6, ap=0.5, an=2.0, bn=0.75)


def test_cap_plasticity():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.CapPlasticity(osi, ndm=3, rho=2.0, g_mod=1.0e10, k_mod=1.1e10)


def test_truncated_dp():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.TruncatedDP(osi, ndm=3, rho=2.0, g_mod=1.0e10, k_mod=1.1e10, theta=0.11, alpha=2.6614e7, t=-2.0684e6, tol=1.0e-10)


@needs_openseespy_3_8
def test_linear_elastic_g_gmax():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.LinearElasticGGmax(osi, g_mod=50000.0, k_or_nu=0.3, rho=1.8, curve_type=3, chi=0.0, params=[20.0, 100.0, 1.0])


def test_uvc_multiaxial():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.UVCmultiaxial(osi, e_mod=191020.0, nu=0.3, fy=373.72, q_inf=141.47, b=15.20, d_inf=135.95, a=211.16,
                                 c_k=[25621.0, 942.18], gamma_k=[235.12, 3.16])


def test_uvc_planestress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.UVCplanestress(osi, e_mod=191020.0, nu=0.3, fy=373.72, q_inf=141.47, b=15.20, d_inf=135.95, a=211.16,
                                  c_k=[25621.0, 942.18], gamma_k=[235.12, 3.16])


def test_von_papa_damage():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.VonPapaDamage(osi, e1=140000.0, e2=10000.0, nu12=0.3, nu21=0.0214, g12=5000.0, rho=1.6e-9, xt=2000.0,
                                 xc=1500.0, yt=50.0, yc=200.0, s=80.0, c1=0.5, c2=2.0, c3=0.1, c4=1.0, c5=2.0, c6=1.5,
                                 c7=0.5, c8=0.1, c9=0.05, b=0.2)


def test_asd_concrete_3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    o3.nd_material.ASDConcrete3D(osi, e_mod=30000.0, nu=0.2, te=[0.0001, 0.0002, 0.001], ts=[3.0, 2.0, 0.1],
                                 td=[0.0, 0.4, 0.97], ce=[0.0005, 0.001, 0.002, 0.006], cs=[15.0, 30.0, 20.0, 3.0],
                                 cd=[0.0, 0.0, 0.3, 0.9])


def test_pm4_silt():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.PM4Silt(osi, g_o=600.0, h_po=0.3, den=1.8, s_u=30.0, p_atm=101.3, nu=0.3)


def test_plastic_damage_concrete_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.PlasticDamageConcretePlaneStress(osi, e_mod=30000.0, nu=0.2, ft=3.0, fc=30.0, beta=0.6, ap=0.5, an=2.0, bn=0.75)
