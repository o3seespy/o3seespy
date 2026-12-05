import o3seespy as o3  # for testing only
import pytest


def test_maxwell():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Maxwell(osi, k=1000.0, c=50.0, alpha=0.3, length=1.0)
    o3.uniaxial_material.Maxwell(osi, k=1000.0, c=50.0, alpha=0.3, length=1.0, return_d=True)


def test_damper():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Elastic(osi, e_mod=1000.0, eta=0.1)
    o3.uniaxial_material.Damper(osi, other=other)


def test_coulomb_damper():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.CoulombDamper(osi, tangent=1000.0, friction_force=50.0)
    o3.uniaxial_material.CoulombDamper(osi, tangent=1000.0, friction_force=50.0, tol=1e-6, num_flipped=2,
                                       reduce_fc=True)
    o3.uniaxial_material.CoulombDamper(osi, tangent=1000.0, friction_force=50.0, tol=1e-6, num_flipped=2,
                                       damp_out_tangent=10.0)


def test_viscoelastic_gap():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ViscoelasticGap(osi, k=1.0e5, c=100.0, gap=-0.01)


def test_hook_gap():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HookGap(osi, e_mod=1.0e5, gap=0.01)
    o3.uniaxial_material.HookGap(osi, e_mod=1.0e5, gap=-0.01, gap_pos=0.02)


def test_jankowski_impact():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.JankowskiImpact(osi, kh=1.0e6, xi=0.3, m_eff=10.0, gap=-0.01)
    o3.uniaxial_material.JankowskiImpact(osi, kh=1.0e6, xi=0.3, m_eff=10.0, gap=-0.01, n=1.5)


def test_hertz_damp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HertzDamp(osi, kh=1.0e6, xi_norm=0.5, gap=-0.01)
    o3.uniaxial_material.HertzDamp(osi, kh=1.0e6, xi_norm=0.5, gap=-0.01, n=1.5)


def test_kikuchi_aiken_hdr():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.KikuchiAikenHDR(osi, tp='X0.6', ar=0.36, hr=0.1)
    o3.uniaxial_material.KikuchiAikenHDR(osi, tp='X0.4', ar=0.36, hr=0.1, co_ghu=[1.0, 1.0, 1.0],
                                         co_mss=[0.25, 0.1989])


def test_kikuchi_aiken_lrb():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.KikuchiAikenLRB(osi, otype=1, ar=0.5, hr=0.2, gr=0.39e6, ap=0.0314, tp=8.33e6, alph=0.588e6,
                                         beta=13.0)
    o3.uniaxial_material.KikuchiAikenLRB(osi, otype=1, ar=0.5, hr=0.2, gr=0.39e6, ap=0.0314, tp=8.33e6, alph=0.588e6,
                                         beta=13.0, temp=20.0, co_kq=[1.0, 1.0], co_mss=[0.25, 0.1989])


def test_dowel_type_exponential():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.DowelType(osi, fi=5.0, kp=1.0, ru=0.5, c=1.0, beta=1.1, gamma=1.1, eta=1.1, dy=5.0,
                                   alpha_p=0.5, alpha_u=0.5, alpha_r=0.5, env_type='-exponential',
                                   env_params=[3.0, 0.01, 30.0, 40.0, 0.5])


def test_dowel_type_bezier():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.DowelType(osi, fi=5.0, kp=1.0, ru=0.5, c=1.0, beta=1.1, gamma=1.1, eta=1.1, dy=5.0,
                                   alpha_p=0.5, alpha_u=0.5, alpha_r=0.5, env_type='-bezier',
                                   env_params=[3.0, 10.0, 8.0, 20.0, 20.0, 30.0, 0.5])


def test_dowel_type_piecewise():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.DowelType(osi, fi=5.0, kp=1.0, ru=0.5, c=1.0, beta=1.1, gamma=1.1, eta=1.1, dy=5.0,
                                   alpha_p=0.5, alpha_u=0.5, alpha_r=0.5, env_type='-piecewise',
                                   env_params=[5.0, 20.0, 20.0, 30.0, 40.0, 10.0])


def test_resilience_low():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ResilienceLow(osi, py=50.0, dp_max=0.2, p_max=120.0, ke=1000.0, kd=200.0)


def test_resilience_material_hr():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ResilienceMaterialHR(osi, dy=0.05, py=50.0, dp_max=0.2, p_max=120.0, ke=1000.0, kd=200.0,
                                              coefficient=0.5)
