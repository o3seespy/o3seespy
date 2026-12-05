import o3seespy as o3  # for testing only
import pytest


def test_hardening():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)


def test_cast():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Cast(osi, n=4, bo=50.0, h=10.0, fy=350.0, e_mod=200000.0, big_l=100.0, b=0.01, ro=20.0, c_r1=0.925, c_r2=0.15)
    o3.uniaxial_material.Cast(osi, n=4, bo=50.0, h=10.0, fy=350.0, e_mod=200000.0, big_l=100.0, b=0.01, ro=20.0, c_r1=0.925, c_r2=0.15, a1=0.5, a2=1.0, a3=0.5, a4=1.0)


def test_viscous_damper():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ViscousDamper(osi, k_el=1.0, cd=1.0, alpha=1.0, l_gap=0.0, nm=1, rel_tol=1e-6, abs_tol=1e-10, max_half=15)


def test_bilinear_oil_damper():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.BilinearOilDamper(osi, k_el=1.0, cd=1.0, fr=1.0, p=1.0, l_gap=0.0, nm=1, rel_tol=1e-6, abs_tol=1e-10, max_half=15)


def test_bilin():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Bilin(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0, n_factor=0.0)


def test_mod_imk_peak_oriented():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ModIMKPeakOriented(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)


def test_mod_imk_pinching():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ModIMKPinching(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, fpr_pos=1.0, fpr_neg=1.0, a_pinch=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)


def test_saws():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SAWS(osi, f0=1.0, fi=1.0, du=1.0, s0=1.0, r1=1.0, r2=1.0, r3=1.0, r4=1.0, alpha=1.0, beta=1.0)


def test_bar_slip():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.BarSlip(osi, fc=4000.0, fy=60000.0, es=29000000.0, fu=90000.0, eh=300000.0, db=1.0, ld=30.0, nb=4, depth=24.0, height=24.0, bs_flag='strong', otype='column')
    o3.uniaxial_material.BarSlip(osi, fc=27.6, fy=414.0, es=200000.0, fu=620.0, eh=2000.0, db=25.0, ld=750.0, nb=4, depth=600.0, height=600.0, anc_lratio=0.8, bs_flag='weak', otype='beamtop', damage='damage2', unit='MPa')


def test_bond_sp01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.BondSP01(osi, fy=1.0, sy=1.0, fu=1.0, su=1.0, b=1.0, big_r=1.0)


def test_fatigue():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)
    o3.uniaxial_material.Fatigue(osi, other=other, e0=0.191, m=-0.458, min=-1e16, max=1e16)


def test_impact_material():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ImpactMaterial(osi, k1=100000.0, k2=20000.0, sigy=-0.01, gap=-0.005)


def test_hyperbolic_gap_material():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HyperbolicGapMaterial(osi, kmax=20300.0, kur=20300.0, rf=0.7, fult=-326.0, gap=-0.0254)


def test_limit_state():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.LimitState(osi, s1p=40.0, e1p=0.005, s2p=60.0, e2p=0.02, s3p=40.0, e3p=0.05, s1n=-40.0, e1n=-0.005, s2n=-60.0, e2n=-0.02, s3n=-40.0, e3n=-0.05, pinch_x=0.8, pinch_y=0.2, damage1=0.0, damage2=0.0, beta=0.4)


@pytest.mark.skip(reason='o3seespy has no wrapper for the limitCurve command that LimitState needs when a limit curve is used')
def test_limit_state_with_curve():
    osi = o3.OpenSeesInstance(ndm=2)
    curve = 1  # a limit curve with this tag would have to be defined with the limitCurve command
    o3.uniaxial_material.LimitState(osi, s1p=40.0, e1p=0.005, s2p=60.0, e2p=0.02, s3p=40.0, e3p=0.05, s1n=-40.0, e1n=-0.005, s2n=-60.0, e2n=-0.02, s3n=-40.0, e3n=-0.05, pinch_x=0.8, pinch_y=0.2, damage1=0.0, damage2=0.0, beta=0.4, curve=curve, curve_type=1)


def test_min_max():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)
    o3.uniaxial_material.MinMax(osi, other=other, min_strain=1e-16, max_strain=1e16)


def test_elastic_bilin():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ElasticBilin(osi, ep1=1.0, ep2=1.0, eps_p2=1.0, en1=None, en2=None, eps_n2=None)


def test_elastic_multi_linear():
    osi = o3.OpenSeesInstance(ndm=2)
    strain = [1.0, 1.0]
    stress = [1.0, 1.0]
    o3.uniaxial_material.ElasticMultiLinear(osi, eta=0.0, strain=strain, stress=stress)


def test_multi_linear():
    osi = o3.OpenSeesInstance(ndm=2)
    pts = [0.01, 1.0, 0.02, 2.0]
    o3.uniaxial_material.MultiLinear(osi, pts=pts)


def test_init_strain_material():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.ModIMKPinching(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0, fpr_pos=1.0, fpr_neg=1.0, a_pinch=1.0, lamda_s=1.0, lamda_c=1.0, lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0, theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0, theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)
    o3.uniaxial_material.InitStrainMaterial(osi, other=other, init_strain=1.0)


def test_init_stress_material():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.ModIMKPinching(osi, k0=1.0, as_plus=1.0, as_neg=1.0, my_plus=1.0, my_neg=1.0,
                                                fpr_pos=1.0, fpr_neg=1.0, a_pinch=1.0, lamda_s=1.0, lamda_c=1.0,
                                                lamda_a=1.0, lamda_k=1.0, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0,
                                                theta_p_plus=1.0, theta_p_neg=1.0, theta_pc_plus=1.0,
                                                theta_pc_neg=1.0, res_pos=1.0, res_neg=1.0, theta_u_plus=1.0,
                                                theta_u_neg=1.0, d_plus=1.0, d_neg=1.0)
    o3.uniaxial_material.InitStressMaterial(osi, other=other, init_stress=-1.0)


def test_path_independent():
    osi = o3.OpenSeesInstance(ndm=2)
    other = o3.uniaxial_material.Hardening(osi, e_mod=1.0, sigma_y=1.0, h_iso=1.0, h_kin=1.0, eta=0.0)
    o3.uniaxial_material.PathIndependent(osi, other=other)


def test_ecc01():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ECC01(osi, sigt0=1.0, epst0=1.0, sigt1=1.0, epst1=1.0, epst2=1.0, sigc0=1.0, epsc0=1.0, epsc1=1.0, alpha_t1=1.0, alpha_t2=1.0, alpha_c=1.0, alpha_cu=1.0, beta_t=1.0, beta_c=1.0)


def test_self_centering():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SelfCentering(osi, k1=1.0, k2=1.0, sig_act=1.0, beta=1.0, eps_slip=0, eps_bear=0, r_bear=None)


def test_viscous():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Viscous(osi, big_c=1.0, alpha=1.0)


def test_bouc_wen():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.BoucWen(osi, alpha=1.0, ko=1.0, n=1.0, gamma=1.0, beta=1.0, ao=1.0, delta_a=1.0, delta_nu=1.0, delta_eta=1.0)


def test_bwbn():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.BWBN(osi, alpha=0.05, ko=100.0, n=2.0, gamma=0.5, beta=0.5, ao=1.0, q=0.1, zetas=0.9, p=1.0, shi=0.1, delta_shi=0.01, lamb=0.5, tol=1e-08, max_iter=20)


def test_axial_sp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.AxialSp(osi, sce=1.0, fty=1.0, fcy=1.0, bte=1.0, bty=1.0, bcy=1.0, fcr=1.0)


def test_axial_sp_hd():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.AxialSpHD(osi, sce=1.0, fty=1.0, fcy=1.0, bte=1.0, bty=1.0, bth=1.0, bcy=1.0, fcr=1.0, ath=1.0)


@pytest.mark.skip(reason='Removed from the openseespy build')
def test_cfswswp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.CFSWSWP(osi, height=1.0, width=1.0, fut=1.0, tf=1.0, ife=1.0, ifi=1.0, ts=1.0, np=1.0, ds=1.0, vs=1.0, sc=1.0, nc=1.0, otype=1, opening_area=1.0, opening_length=1.0)


@pytest.mark.skip(reason='Removed from the openseespy build')
def test_cfssswp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.CFSSSWP(osi, height=1.0, width=1.0, fuf=1.0, fyf=1.0, tf=1.0, af=1.0, fus=1.0, fys=1.0, ts=1.0, np=1.0, ds=1.0, vs=1.0, sc=1.0, dt=1.0, opening_area=1.0, opening_length=1.0)


def test_bilin02():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Bilin02(osi, k0=10000.0, as_plus=0.03, as_neg=0.03, my_plus=100.0, my_neg=-100.0, lamda_s=0.5, lamda_d=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_d=1.0, c_a=1.0, c_k=1.0, theta_p_plus=0.025, theta_p_neg=0.025, theta_pc_plus=0.2, theta_pc_neg=0.2, k_pos=0.2, k_neg=0.2, theta_u_plus=0.4, theta_u_neg=0.4, pd_plus=1.0, pd_neg=1.0)


def test_bouc_wen_infill():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.BoucWenInfill(osi, mass=1.0, alpha=0.06, beta0=0.25, eta0=0.1, n=1.2, k=65.0, xy=1.0, deltak=0.005, deltaf=0.005, psi=0.001, zs=0.01, a_s=5.0, epsp=10000.0, tol=1e-06, max_iter=1000)


def test_bouc_wen_original():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.BoucWenOriginal(osi, ei=10000.0, fy=100.0, alpha_l=0.02, alpha_nl=0.0, mu=2.0, eta=1.0, beta=0.5, gamma=0.5, tol=1e-08, max_iter=25)


def test_hysteretic_asym():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HystereticAsym(osi, ka=5.0, kb=0.5, fo=0.45, beta1=1.5, beta2=1.0, gamma=0.3)
    o3.uniaxial_material.HystereticAsym(osi, ka=5.0, kb=0.5, fo=5.0, beta1=1.5, beta2=1.0, gamma=0.3, use_alpha=True)


def test_hysteretic_poly():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HystereticPoly(osi, ka=100.0, kb=10.0, alpha=20.0, beta1=-10.0, beta2=10.0, delta=1e-20)


def test_hysteretic_sm():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HystereticSM(osi, pos_env=[100.0, 0.01, 150.0, 0.03, 120.0, 0.06], neg_env=[-100.0, -0.01, -150.0, -0.03, -120.0, -0.06], pinch=[0.5, 0.5], damage=[0.1, 0.1], beta=0.4)
    o3.uniaxial_material.HystereticSM(osi, pos_env=[0.01, 100.0, 0.03, 150.0], xy_order=True)


def test_hysteretic_sm_options():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HystereticSM(osi, pos_env=[100.0, 0.01, 150.0, 0.03], deg_env=[0.1], rot_y=[0.001], defo_limit_states=[0.02, 0.05], force_limit_states=[120.0, 150.0])


def test_hysteretic_smooth():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.HystereticSmooth(osi, ka=5.0, kb=0.5, fbar=0.45, beta=-1.0)
    o3.uniaxial_material.HystereticSmooth(osi, ka=5.0, kb=0.5, fbar=5.0, beta=-1.0, use_alpha=True)


def test_imk_bilin():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.IMKBilin(osi, ke=10000.0, dp_pos=0.01, dpc_pos=0.05, du_pos=0.08, fy_pos=100.0, fmax_fy_pos=1.1, fres_fy_pos=0.1, dp_neg=0.01, dpc_neg=0.05, du_neg=0.08, fy_neg=100.0, fmax_fy_neg=1.1, fres_fy_neg=0.1, lamda_s=0.5, lamda_c=0.5, lamda_k=0.5, c_s=1.0, c_c=1.0, c_k=1.0, d_pos=1.0, d_neg=1.0)


def test_imk_peak_oriented():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.IMKPeakOriented(osi, ke=10000.0, dp_pos=0.01, dpc_pos=0.05, du_pos=0.08, fy_pos=100.0, fmax_fy_pos=1.1, fres_fy_pos=0.1, dp_neg=0.01, dpc_neg=0.05, du_neg=0.08, fy_neg=100.0, fmax_fy_neg=1.1, fres_fy_neg=0.1, lamda_s=0.5, lamda_c=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, d_pos=1.0, d_neg=1.0)


def test_imk_pinching():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.IMKPinching(osi, ke=10000.0, dp_pos=0.01, dpc_pos=0.05, du_pos=0.08, fy_pos=100.0, fmax_fy_pos=1.1, fres_fy_pos=0.1, dp_neg=0.01, dpc_neg=0.05, du_neg=0.08, fy_neg=100.0, fmax_fy_neg=1.1, fres_fy_neg=0.1, lamda_s=0.5, lamda_c=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_c=1.0, c_a=1.0, c_k=1.0, d_pos=1.0, d_neg=1.0, kappa_f=0.5, kappa_d=0.5)


def test_mod_imk_peak_oriented02():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ModIMKPeakOriented02(osi, k0=10000.0, as_plus=0.03, as_neg=0.03, my_plus=100.0, my_neg=-100.0, lamda_s=0.5, lamda_d=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_d=1.0, c_a=1.0, c_k=1.0, theta_p_plus=0.025, theta_p_neg=0.025, theta_pc_plus=0.2, theta_pc_neg=0.2, res_pos=0.2, res_neg=0.2, frac_disp_pos=0.4, frac_disp_neg=0.4, d_plus=1.0, d_neg=1.0, c_fp=0.1, c_fn=0.1, n_factor=10.0)


def test_mod_imk_pinching02():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ModIMKPinching02(osi, k0=10000.0, as_plus=0.03, as_neg=0.03, my_plus=100.0, my_neg=-100.0, fpr_pos=0.5, fpr_neg=0.5, a_pinch=0.5, lamda_s=0.5, lamda_d=0.5, lamda_a=0.5, lamda_k=0.5, c_s=1.0, c_d=1.0, c_a=1.0, c_k=1.0, theta_p_plus=0.025, theta_p_neg=0.025, theta_pc_plus=0.2, theta_pc_neg=0.2, res_pos=0.2, res_neg=0.2, frac_disp_pos=0.4, frac_disp_neg=0.4, d_plus=1.0, d_neg=1.0)


@pytest.mark.skip(reason='o3seespy has no wrappers for the hystereticBackbone, unloadingRule, stiffnessDegradation and strengthDegradation commands that OOHysteretic needs')
def test_oo_hysteretic():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.OOHysteretic(osi, b_tag_pos=1, unl_rule_tag_pos=1, stf_deg_tag_pos=1, str_deg_tag_pos=1)


def test_pinching4():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Pinching4(osi, e_pf1=100.0, e_pd1=0.01, e_pf2=150.0, e_pd2=0.03, e_pf3=180.0, e_pd3=0.06, e_pf4=50.0, e_pd4=0.1, r_disp_p=0.5, r_force_p=0.25, u_force_p=0.05, g_k1=1.0, g_k2=0.2, g_k3=0.3, g_k4=0.2, g_k_lim=0.9, g_d1=0.5, g_d2=0.5, g_d3=2.0, g_d4=2.0, g_d_lim=0.5, g_f1=1.0, g_f2=0.0, g_f3=1.0, g_f4=1.0, g_f_lim=0.9, g_e=10.0, dmg_type='energy')
    o3.uniaxial_material.Pinching4(osi, e_pf1=100.0, e_pd1=0.01, e_pf2=150.0, e_pd2=0.03, e_pf3=180.0, e_pd3=0.06, e_pf4=50.0, e_pd4=0.10, r_disp_p=0.5, r_force_p=0.25, u_force_p=0.05, g_k1=1.0, g_k2=0.2, g_k3=0.3, g_k4=0.2, g_k_lim=0.9, g_d1=0.5, g_d2=0.5, g_d3=2.0, g_d4=2.0, g_d_lim=0.5, g_f1=1.0, g_f2=0.0, g_f3=1.0, g_f4=1.0, g_f_lim=0.9, g_e=10.0, dmg_type='cycle', e_nf1=-100.0, e_nd1=-0.01, e_nf2=-150.0, e_nd2=-0.03, e_nf3=-180.0, e_nd3=-0.06, e_nf4=-50.0, e_nd4=-0.10, r_disp_n=0.5, r_force_n=0.25, u_force_n=0.05)


def test_pinching_limit_state_material():
    osi = o3.OpenSeesInstance(ndm=2)
    node_t = o3.node.Node(osi, 0.0, 0.0)
    node_b = o3.node.Node(osi, 0.0, 1.0)
    o3.uniaxial_material.PinchingLimitStateMaterial(osi, node_t=node_t, node_b=node_b, drift_axis=1, kelas=1000.0, crv_typ=0, crv_tag=0, pinch_pn=[0.5, 0.5, 0.5], pinch_np=[0.5, 0.5, 0.5], dmg_prop=[1.0, 1.0], dmg_e=[0.0, 0.0, 0.0, 0.0, 0.0], dmg_r=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0], dmg_s=[0.0, 0.0, 0.0, 0.0, 0.0, 0.0])


def test_sl_model():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SLModel(osi, dt=25.0, e_mod=200000.0, sigma_y=325.0, c=4200.0, gamma=19.0, q_inf=68.1, b=14.1, sigma_c0=399.6, epsilon_c0=0.0132, ed1=-4330.7, ed2=-543.4, sigma_dm=249.1, a_sigma=0.043, a_e=0.021, lamb=0.83, c_degrad=1.0)


def test_shear_panel():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ShearPanel(osi, stress1p=100.0, strain1p=0.01, stress2p=150.0, strain2p=0.03, stress3p=180.0, strain3p=0.06, stress4p=50.0, strain4p=0.1, r_disp_p=0.5, r_force_p=0.25, u_force_p=0.05, gamma_k1=1.0, gamma_k2=0.2, gamma_k3=0.3, gamma_k4=0.2, gamma_k_lim=0.9, gamma_d1=0.5, gamma_d2=0.5, gamma_d3=2.0, gamma_d4=2.0, gamma_d_lim=0.5, gamma_f1=1.0, gamma_f2=0.0, gamma_f3=1.0, gamma_f4=1.0, gamma_f_lim=0.9, gamma_e=10.0, yield_stress=100.0)
    o3.uniaxial_material.ShearPanel(osi, stress1p=100.0, strain1p=0.01, stress2p=150.0, strain2p=0.03, stress3p=180.0, strain3p=0.06, stress4p=50.0, strain4p=0.10, r_disp_p=0.5, r_force_p=0.25, u_force_p=0.05, gamma_k1=1.0, gamma_k2=0.2, gamma_k3=0.3, gamma_k4=0.2, gamma_k_lim=0.9, gamma_d1=0.5, gamma_d2=0.5, gamma_d3=2.0, gamma_d4=2.0, gamma_d_lim=0.5, gamma_f1=1.0, gamma_f2=0.0, gamma_f3=1.0, gamma_f4=1.0, gamma_f_lim=0.9, gamma_e=10.0, yield_stress=100.0, stress1n=-100.0, strain1n=-0.01, stress2n=-150.0, strain2n=-0.03, stress3n=-180.0, strain3n=-0.06, stress4n=-50.0, strain4n=-0.10, r_disp_n=0.5, r_force_n=0.25, u_force_n=0.05)


def test_spsw02():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.SPSW02(osi, e0=200000.0, b=0.02, fpy=350.0, t=3.0, h=3000.0, l=4000.0, r=25.0, eps_pc_fac=10.0, pst_cap_e_fac=0.01, gama=10000.0, c=1.0, res_fac=0.001)
    o3.uniaxial_material.SPSW02(osi, e0=200000.0, b=0.02, fts=300.0, fcs=50.0, cmp_unldng_e_fac=0.2, sig_t_e_fac=0.5, sig_t_f_fac=0.2, eps_t_f_fac=0.5)


def test_trilinwp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Trilinwp(osi, fcrp=25.0, dcrp=0.002, fyp=60.0, dyp=0.01, fup=75.0, dup=0.03, fcrn=-25.0, dcrn=-0.002, fyn=-60.0, dyn=-0.01, fun=-75.0, dun=-0.03, px=0.5, py=0.5, d1=0.1, d2=0.1, beta=0.4, pt=1000.0, pb=-1000.0, itype=1)


def test_trilinwp2():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Trilinwp2(osi, fcrp=25.0, dcrp=0.002, fyp=60.0, dyp=0.01, fup=75.0, dup=0.03, px=0.5, py=0.5, d1=0.1, d2=0.1, beta=0.4, pt=1000.0, pb=-1000.0, pc=-2000.0, mb=10.0, itype=1)


if __name__ == '__main__':
    test_init_stress_material()