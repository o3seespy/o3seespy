import o3seespy as o3  # for testing only
import pytest
from tests.commands.uniaxial_material.backend import needs_openseespy_3_8


def test_steel02():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel02(osi, fy=1.0, e0=1.0, b=1.0, params=[15, 0.925, 0.15])



def test_hysteretic():
    osi = o3.OpenSeesInstance(ndm=2)
    p1 = [0.5, 0.5]
    p2 = [1.0, 1.0]
    p3 = [0, 1.5]
    n1 = [-0.5, -0.5]
    n2 = [-1.0, -1.0]
    n3 = [0, -1.5]
    o3.uniaxial_material.Hysteretic(osi, p1=p1, p2=p2, p3=p3, n1=n1, n2=n2, n3=n3, pinch_x=1, pinch_y=0, damage1=0, damage2=0)


def test_reinforcing_steel_ga_buck():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ReinforcingSteelGABuck(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, lsr=1.0, beta=1.0, r=1.0, gamma=1.0)


def test_reinforcing_steel_dm_buck():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ReinforcingSteelDMBuck(osi, fy=1.0, fu=1.0, e_mod=1.0, e_mod_sh=1.0, eps_sh=1.0, eps_ult=1.0, lsr=1, alpha=1.0)


def test_reinforcing_steel_cm_fatigue():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ReinforcingSteelCMFatigue(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, cf=1.0, alpha_2=1, cd=1.0)


def test_reinforcing_steel_iso_hard():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ReinforcingSteelIsoHard(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, a1=4.3, limit=1.0)


def test_reinforcing_steel_mp_curve_params():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ReinforcingSteelMPCurveParams(osi, fy=1.0, fu=1.0, es=1.0, esh=1.0, eps_sh=1.0, eps_ult=1.0, r1=0.333, r2=18.0, r3=4.0)


def test_dodd_restrepo():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.DoddRestrepo(osi, fy=300.0, fsu=450.0, esh=0.008, esu=0.12, youngs=200000.0, eshi=0.0267, fshi=420.0, omega_fac=1.0)


@pytest.mark.skip(reason='Removed from the openseespy build')
def test_ramberg_osgood_steel():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.RambergOsgoodSteel(osi, fy=1.0, e0=1.0, a=1.0, n=1.0)


def test_steel_mpf():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelMPF(osi, fyp=1.0, fyn=1.0, e0=1.0, bp=1.0, bn=1.0, params=[1.0, 1.0, 1.0], a1=0.0, a2=1.0, a3=0.0, a4=1.0)


def test_steel01thermal():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel01Thermal(osi, fy=1.0, e0=1.0, b=1.0, a1=1.0, a2=1.0, a3=1.0, a4=1.0)



@needs_openseespy_3_8
def test_asd_steel1d():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ASDSteel1D(osi, e_mod=200000.0, sy=420.0, su=600.0, eu=0.06)


@needs_openseespy_3_8
def test_asd_steel1d_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ASDSteel1D(osi, e_mod=200000.0, sy=420.0, su=600.0, eu=0.06, implex=True,
                                    auto_regularization=True, lch=100.0, r_buck=8.0, k_alpha=0.5, max_iter=100,
                                    tol_u=1.0e-6, tol_r=1.0e-6)


def test_steel02_fatigue():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel02Fatigue(osi, fy=60.0, e0=29000.0, b=0.01, cd=0.35, cf=0.16, alpha=0.44, beta=0.44,
                                        min_strain=-0.1, max_strain=0.1)


def test_steel02_fatigue_all_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel02Fatigue(osi, fy=60.0, e0=29000.0, b=0.01, cd=0.35, cf=0.16, alpha=0.44, beta=0.44,
                                        min_strain=-0.1, max_strain=0.1, params=[18.5, 0.925, 0.15], a1=0.0, a2=1.0,
                                        a3=0.0, a4=1.0, sig_init=0.0)


def test_steel02_thermal():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel02Thermal(osi, fy=300.0, e0=200000.0, b=0.01)


def test_steel02_thermal_all_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel02Thermal(osi, fy=300.0, e0=200000.0, b=0.01, params=[18.5, 0.925, 0.15], a1=0.0,
                                        a2=1.0, a3=0.0, a4=1.0, sig_init=0.0)


def test_steel03():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel03(osi, fy=300.0, e0=200000.0, b=0.01, r=18.5, cr1=0.925, cr2=0.15)


def test_steel03_hardening():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel03(osi, fy=300.0, e0=200000.0, b=0.01, r=18.5, cr1=0.925, cr2=0.15, a1=0.0, a2=1.0,
                                 a3=0.0, a4=1.0)


def test_steel2():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel2(osi, fy=300.0, e0=200000.0, b=0.01)


def test_steel2_all_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel2(osi, fy=300.0, e0=200000.0, b=0.01, params=[18.5, 0.925, 0.15], a1=0.0, a2=1.0,
                                a3=0.0, a4=1.0, sig_init=0.0)


def test_steel4():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel4(osi, fy=60.0, e0=29000.0, kin=[0.01, 20.0, 0.9, 0.15])


def test_steel4_all_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel4(osi, fy=60.0, e0=29000.0, kin=[0.01, 20.0, 0.9, 0.15],
                                iso=[0.01, 1.0, 0.001, 20.0, 2.0], ult=[90.0, 5.0], mem=50, init=10.0)


def test_steel4_asym():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel4(osi, fy=60.0, e0=29000.0, asym=True,
                                kin=[0.01, 20.0, 0.9, 0.15, 0.02, 20.0, 0.9, 0.15],
                                ult=[90.0, 5.0, 80.0, 5.0])


def test_steel_brb():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelBRB(osi, e_mod=200000.0, sigma_y0=250.0, sigma_y_t=320.0, alpha_t=2.0, beta_t=0.01,
                                  delta_t=0.1, sigma_y_c=350.0, alpha_c=2.0, beta_c=0.01, delta_c=0.1)


def test_steel_drc():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelDRC(osi, es=200000.0, fy=450.0, eu=0.1, fu=650.0, esh=0.01)


def test_steel_drc_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelDRC(osi, es=200000.0, fy=450.0, eu=0.1, fu=650.0, esh=0.01, psh=3.0, omega_fac=1.0,
                                  fract_strain=0.15, bausch=1, stiff_output=0, viscous_damper=[0.0, 1.0], dfu=1.0)


def test_steel_fracture_di():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelFractureDI(osi, fy=60.0, fyc=60.0, e0=30000.0, b=0.02, params=[20.0, 0.925, 0.15],
                                         a1=0.08, a2=1.0, a3=0.08, a4=1.0, sig_cr=120.0, beta=0.8, sig_min=20.0,
                                         fi_lim=1.0)


def test_steel_mp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelMP(osi, fy=300.0, e0=200000.0, b=0.01)


def test_steel_mp_all_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelMP(osi, fy=300.0, e0=200000.0, b=0.01, params=[20.0, 18.5, 0.15], a1=0.0, a2=0.0)


def test_steel_z01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.02)


def test_steel_z01_ac_rc():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.02, ac=1.9, rc=1.5)


def test_uvc_uniaxial():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.UVCuniaxial(osi, e_mod=191020.0, fy=373.72, q_inf=141.47, b=15.20, d_inf=135.95, a=211.16,
                                     c_k=[25621.0, 942.18], gamma_k=[235.12, 3.16])


def test_uniaxial_j2_plasticity():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.UniaxialJ2Plasticity(osi, e_mod=200000.0, sigma_y=300.0, h_kin=2000.0, h_iso=1000.0)


def test_ductile_fracture():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Steel02(osi, fy=64.7, e0=30944.0, b=0.012, params=[18, 0.925, 0.15])
    o3.uniaxial_material.DuctileFracture(osi, other=other, c_mono=1.255, c_cycl=1.383, c_symm=1.05, e_s=30944.0,
                                         esu=0.10, k1=11.30, k2=4.49, db=0.63, b1=0.04, b2=0.02)


def test_simple_fracture():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Hardening(osi, e_mod=3.0, sigma_y=1.0, h_iso=0.0, h_kin=0.1)
    o3.uniaxial_material.SimpleFracture(osi, other=other, max_strain=0.8)


def test_tendon_l01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.01, epsp=0.005)


def test_tendon_l01_ac_rc():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.01, epsp=0.005, ac=1.9, rc=1.5)


def test_asd_sma3k():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ASDSMA3K(osi, k1=1000.0, k2=100.0, k3=500.0, sig_f=100.0, beta=0.5)


def test_sma():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SMA(osi, e_mod=60000.0, eps_l=0.06, sig_am_s=400.0, sig_am_f=500.0, sig_ma_s=300.0,
                             sig_ma_f=200.0)


def test_cable():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Cable(osi, prestress=500000.0, e_mod=195000000.0, eff_unit_weight=78.5, l_element=10.0)


def test_pipe():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Pipe(osi, points=[[20.0, 200000.0, 0.3, 1.2e-5], [200.0, 190000.0, 0.3, 1.3e-5]])


def test_steel01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Steel01(osi, fy=300.0, e0=200000.0, b=0.01)
    o3.uniaxial_material.Steel01(osi, fy=300.0, e0=200000.0, b=0.01, a1=0.0, a2=1.0, a3=0.0, a4=1.0)


def test_reinforcing_steel():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ReinforcingSteel(osi, fy=420.0, fu=620.0, e_mod=200000.0, e_mod_sh=2000.0, eps_sh=0.01, eps_ult=0.1)
    o3.uniaxial_material.ReinforcingSteel(osi, fy=420.0, fu=620.0, e_mod=200000.0, e_mod_sh=2000.0, eps_sh=0.01, eps_ult=0.1,
                                          cm_fatigue={'cf': 0.26, 'alpha': 0.506, 'cd': 0.389}, mp_curve={})
