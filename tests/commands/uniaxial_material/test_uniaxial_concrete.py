import o3seespy as o3  # for testing only
import pytest
from tests.commands.uniaxial_material.backend import needs_openseespy_3_8

def test_concrete01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete01(osi, fpc=1.0, epsc0=1.0, fpcu=1.0, eps_u=1.0)


def test_concrete02():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete02(osi, fpc=1.0, epsc0=1.0, fpcu=1.0, eps_u=1.0, lamb=1.0, ft=1.0, ets=1.0)


def test_concrete04():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete04(osi, fc=1.0, epsc=1.0, epscu=1.0, ec=1.0, fct=1.0, et=1.0, beta=1.0)


def test_concrete06():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete06(osi, fc=1.0, e0=1.0, n=1.0, k=1.0, alpha1=1.0, fcr=1.0, ecr=1.0, b=1.0, alpha2=1.0)


def test_concrete07():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete07(osi, fc=1.0, epsc=1.0, ec=1.0, ft=1.0, et=1.0, xp=1.0, xn=1.0, r=1.0)


def test_concrete01with_sitc():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete01WithSITC(osi, fpc=1.0, epsc0=1.0, fpcu=1.0, eps_u=1.0, end_strain_sitc=0.01)


def test_confined_concrete01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConfinedConcrete01(osi, sec_type='R', fpc=1.0, ec=1.0, epscu_type=1, epscu_val=1.0, nu=1, l1=1.0, l2=1.0, l3=1.0, phis=1.0, big_s=1.0, fyh=1.0, es0=1.0, ha_ratio=1.0, mu=1.0, phi_lon=1.0, gravel=1, tol=1.0, max_num_iter=1, epscu_limit=1.0, st_ratio=1)


def test_concrete_d():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteD(osi, fc=1.0, epsc=1.0, ft=1.0, epst=1.0, ec=1.0, alphac=1.0, alphat=1.0, cesp=0.25, etap=1.15)


@pytest.mark.skip(reason='Removed from the openseespy build')
def test_frp_confined_concrete():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.FRPConfinedConcrete(osi, fpc1=1.0, fpc2=1.0, epsc0=1.0, big_d=1.0, c=1.0, ej=1.0, sj=1.0, tj=1.0, eju=1.0, big_s=1.0, fyl=1.0, fyh=1.0, dlong=1.0, dtrans=1.0, es=1.0, nu0=1.0, k=1.0, use_buck=1.0)

def test_concrete_cm():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteCM(osi, fpcc=-30.0, epcc=-0.002, ec=30000.0, rc=2.0, xcrn=1.3, ft=3.0, et=0.0001, rt=1.2, xcrp=10000.0, gap_close=0)


def test_concrete_cm_mon():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteCM(osi, fpcc=-30.0, epcc=-0.002, ec=30000.0, rc=2.0, xcrn=1.3, ft=3.0, et=0.0001, rt=1.2, xcrp=10000.0, mon=0)


def test_concrete02_is():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete02IS(osi, e0=30000.0, fpc=-30.0, epsc0=-0.002, fpcu=-6.0, eps_u=-0.0035, lamb=0.1, ft=3.0, ets=1500.0)


def test_concrete02_thermal():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Concrete02Thermal(osi, fpc=-30.0, epsc0=-0.002, fpcu=-6.0, eps_u=-0.0035, lamb=0.1, ft=3.0, ets=1500.0)


def test_concrete_sakai_kawashima():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteSakaiKawashima(osi, e0=30000.0, sig_cc=-30.0, eps_cc=-0.002)


def test_concrete_l01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)


def test_concrete_z01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteZ01(osi, fpc=-30.0, epsc0=-0.002)


def test_smooth_ps_concrete():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SmoothPSConcrete(osi, fc=-30.0, fu=-6.0, ec=30000.0, eps0=-0.002, epsu=-0.005, eta=0.2)


def test_concrete_zbh_fitted():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteZBH_fitted(osi, fc0=-30.0, ec0=-0.002, ec=25000.0, fccs=-45.0, eccs=-0.005, rs=1.5625, e1=-0.5, e2=0.5, e3=0.5, e4=0.1, e5=0.1, e6=-0.2, e7=0.3, e8=0.2, e9=0.1, eps_cy=1.0, eps_ccuf=3.0, sig_ccuf=1.2, eps_ccus=6.0, sig_ccus=1.5, beta=0.7)


def test_concrete_zbh_original():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteZBH_original(osi, fc0=-30.0, ec0=-0.002, ec=25000.0, es=200000.0, fy=400.0, eults=0.1, s=100.0, as_t=78.5, ef=80000.0, eultf=0.015, tf=1.0, big_d=300.0, big_ds=270.0, as_l=1257.0, kg_f=1.0, ks_s=1.0, ks_f=1.0, type_reinf=2.0, beta=0.7)


def test_concrete_zbh_smoothed():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcreteZBH_smoothed(osi, fc0=-30.0, ec0=-0.002, ec=25000.0, es=200000.0, fy=400.0, eults=0.1, s=100.0, as_t=78.5, ef=80000.0, eultf=0.015, tf=1.0, big_d=300.0, big_ds=270.0, as_l=1257.0, kg_f=1.0, ks_s=1.0, ks_f=1.0, type_reinf=2.0, beta=0.7)


def test_td_concrete_nl():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TDConcreteNL(osi, fc=-30.0, fcu=-6.0, epscu=-0.008, ft=3.0, ec=30000.0, beta=0.4, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, epscru=0.0008, psicr1=0.6, psicr2=10.0, tcast=2.0)


def test_frcc():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.FRCC(osi, ec=25000.0, et1=0.00012, ft1=3.0, et2=0.004, ft2=4.5, etu=0.006, ftu=4.0, stu=500.0, para_t1=0.5, para_t2=0.2, para_t3=0.3, para_t4=0.4, para_t5=0.5, para_t6=0.3, ecp=-0.003, fcp=-40.0, ecu=-0.006, para_c1=0.5, para_c2=0.2, para_c3=0.3, para_c4=0.4, para_c5=0.5, para_c6=0.3, rc=2.0)


def test_gmg_cyclic_reinforced_concrete():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.GMGCyclicReinforcedConcrete(osi, ke_pos=442032.89, ke_neg=442032.9, my_pos=3302.7, my_neg=-3302.7, mc_pos=3824.2, mc_neg=-3824.2, theta_c_pos=0.042, theta_c_neg=-0.042, kd_pos=-44203.2, kd_neg=-44203.2, mr_pos=627.4, mr_neg=-627.4, theta_u_pos=0.8, theta_u_neg=-0.8, alpha_er_h=0.2, beta_er_h=-0.21, alpha_er_c=0.2, beta_er_c=-0.21, er_max_h=0.6, er_max_c=0.3, alpha_kunl_h=32.4, alpha_kunl_c=25.4, beta_krel_h=1.4, beta_krel_c=1.0, mu=0.1, gamma=20.0, c1=0.75, c2=0.8, c3=1.0, nu_h=0.12, nu_d=0.55)


def test_masonry():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Masonry(osi, fm=-3.0, ft=0.15, um=-0.002, uult=-0.02, ucl=0.0001, emo=2500.0, length=1.0, a1=1.0, a2=0.5, d1=-0.002, d2=-0.01, ach=0.4, are=0.3, ba=1.8, bch=0.7, gun=2.0, gplu=0.6, gplr=1.3, exp1=1.8, exp2=1.2, ienv=1)


def test_masonryt():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Masonryt(osi, fm=-3.0, ft=0.15, um=-0.002, uult=-0.02, ucl=0.0001, emo=2500.0, length=1.0, a1=1.0, a2=0.5, d1=-0.002, d2=-0.01, ach=0.4, are=0.3, ba=1.8, bch=0.7, gun=2.0, gplu=0.6, gplr=1.3, exp1=1.8, exp2=1.2, ienv=1)


def test_asd_concrete1d():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ASDConcrete1D(osi, e=30000.0, fc=30.0, ft=3.0)


def test_asd_concrete1d_lists():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ASDConcrete1D(osi, e=30000.0, te=[0.0001, 0.0003, 0.002], ts=[3.0, 2.0, 0.3], td=[0.0, 0.3, 0.9],
                                       ce=[0.0007, 0.002, 0.004, 0.012], cs=[21.0, 30.0, 24.0, 6.0],
                                       implex=True, implex_control=[0.05, 0.01], implex_alpha=1.0, tangent=True)


def test_concretew_beta():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConcretewBeta(osi, fpc=-30.0, ec0=-0.002, fcint=-20.0, ecint=-0.004, fcres=-6.0, ecres=-0.01, ft=3.0, ftint=1.5, etint=0.0003, ftres=0.3, etres=0.001, lamb=0.5, alpha=1.0, beta=[0.8, 0.002, 0.4, 0.006], e=30000.0, conf=[-40.0, -0.003])


def test_confined_concrete():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ConfinedConcrete(osi, sec_type='C', fpc=-30.0, ec=25000.0, l1=400.0, phis=10.0, big_s=100.0, fyh=400.0, es0=200000.0, ha_ratio=0.01, mu=10.0, phi_lon=20.0, epscu=0.01, nu=0.2)


@needs_openseespy_3_8
def test_creep_shrinkage_aci209():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Elastic(osi, e_mod=30000.0)
    o3.uniaxial_material.CreepShrinkageACI209(osi, other=other, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, phiu=2.35, psicr1=0.6, psicr2=10.0, tcast=2.0)


def test_creep():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Elastic(osi, e_mod=30000.0)
    o3.uniaxial_material.Creep(osi, other=other, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, phiu=2.35, psicr1=0.6, psicr2=10.0, tcast=2.0)


def test_frp_confined_concrete02_jacket_c():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.FRPConfinedConcrete02JacketC(osi, fc0=-30.0, ec=25900.0, ec0=-0.002, tfrp=1.0, efrp=230000.0, erup=0.01, big_r=150.0, ft=3.46, ets=1300.0, unit=1)


def test_frp_confined_concrete02_ultimate():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.FRPConfinedConcrete02Ultimate(osi, fc0=-30.0, ec=25900.0, ec0=-0.002, fcu=-60.0, ecu=-0.02, ft=3.46, ets=1300.0, unit=1)


def test_td_concrete():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TDConcrete(osi, fc=-30.0, fct=3.0, ec=25000.0, beta=0.4, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, phiu=2.0, psicr1=0.6, psicr2=10.0, tcast=0.0)


def test_td_concrete_exp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TDConcreteEXP(osi, fc=-30.0, fct=3.0, ec=25000.0, beta=0.4, t_d=14.0, epsshu=-0.0005, psish=35.0, tcr=28.0, epscru=-0.0006, sig_cr=-10.0, psicr1=0.6, psicr2=10.0, tcast=0.0)


def test_td_concrete_mc10():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TDConcreteMC10(osi, fc=-30.0, fct=3.0, ec=30000.0, ecm=30000.0, beta=0.4, t_d=7.0, epsba=-0.00006, epsbb=1.0, epsda=-0.0004, epsdb=150.0, phiba=0.5, phibb=1.0, phida=2.0, phidb=0.3, tcast=0.0, cem=1.0)


def test_td_concrete_mc10_nl():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TDConcreteMC10NL(osi, fc=-30.0, fcu=-6.0, epscu=-0.008, fct=3.0, ec=30000.0, ecm=30000.0, beta=0.4, t_d=7.0, epsba=-0.00006, epsbb=1.0, epsda=-0.0004, epsdb=150.0, phiba=0.5, phibb=1.0, phida=2.0, phidb=0.3, tcast=0.0, cem=1.0)
