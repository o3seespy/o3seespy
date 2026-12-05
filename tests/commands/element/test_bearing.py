import o3seespy as o3  # for testing only
import pytest


def test_elastomeric_bearing_plasticity2d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    o3.element.ElastomericBearingPlasticity2D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
                                              mu=1.0, p_mat=p_mat, mz_mat=mz_mat)


def test_elastomeric_bearing_plasticity3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    orient_vals = [1, 0, 0]
    o3.element.ElastomericBearingPlasticity3D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
                                              mu=1.0, p_mat=p_mat, t_mat=t_mat, my_mat=my_mat, mz_mat=mz_mat,
                                              orient=orient_vals)


def test_elastomeric_bearing_bouc_wen2d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    orient_vals = [1, 0, 0, 1, 0, 1]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    o3.element.ElastomericBearingBoucWen2D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
                                           mu=1.0, eta=1.0, beta=1.0, gamma=1.0, p_mat=p_mat, mz_mat=mz_mat,
                                           orient_vals=orient_vals, shear_dist=1.0, do_rayleigh=False, mass=1.0)


def test_elastomeric_bearing_bouc_wen3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    orient_vals = [1, 0, 0]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    o3.element.ElastomericBearingBoucWen3D(osi, ele_nodes=ele_nodes, k_init=1.0, qd=1.0, alpha1=1.0, alpha2=1.0,
                                           mu=1.0, eta=1.0, beta=1.0, gamma=1.0, p_mat=p_mat, t_mat=t_mat,
                                           my_mat=my_mat, mz_mat=mz_mat, orient_vals=orient_vals,
                                           shear_dist=1.0, do_rayleigh=False, mass=1.0)


def test_flat_slider_bearing2d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
    o3.element.FlatSliderBearing2D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, k_init=1.0, p_mat=p_mat, mz_mat=mz_mat,
                                   do_rayleigh=False, max_iter=1, tol=1.0, orient=None, mass=1.0, shear_dist=1.0)


def test_flat_slider_bearing3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
    orient_vals = [1, 0, 0]
    o3.element.FlatSliderBearing3D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, k_init=1.0, p_mat=p_mat, t_mat=t_mat,
                                   my_mat=my_mat, mz_mat=mz_mat, do_rayleigh=False, max_iter=None, tol=None,
                                   mass=1.0, shear_dist=1.0, orient=orient_vals)


def test_single_fp_bearing2d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
    o3.element.SingleFPBearing2D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, reff=1.0, k_init=1.0, p_mat=p_mat,
                                 mz_mat=mz_mat, do_rayleigh=False, max_iter=1, tol=1.0, orient=None,
                                 mass=1.0, shear_dist=1.0)


def test_single_fp_bearing3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    t_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    my_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)
    frn1 = o3.friction_model.Coulomb(osi, mu=1.0)
    orient_vals = [1, 0, 0]
    o3.element.SingleFPBearing3D(osi, ele_nodes=ele_nodes, frn_mdl=frn1, reff=1.0, k_init=1.0, p_mat=p_mat, t_mat=t_mat,
                                 my_mat=my_mat, mz_mat=mz_mat, do_rayleigh=False, max_iter=None, tol=None,
                                 orient=orient_vals, mass=1.0, shear_dist=1.0)


def test_tfp():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.TFP(osi, ele_nodes=ele_nodes,
                   r1=1.0, r2=1.0, r3=1.0, r4=1.0,
                   db1=1.0, db2=1.0, db3=1.0, db4=1.0,
                   d1=1.0, d2=1.0, d3=1.0, d4=1.0,
                   mu1=0.3, mu2=0.4, mu3=0.5, mu4=0.5,
                   h1=1.0, h2=1.0, h3=1.0, h4=1.0,
                   h0=1.0, col_load=1.0, big_k=None)


def test_triple_friction_pendulum():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    frn1 = o3.friction_model.Coulomb(osi, mu=0.01)
    frn2 = o3.friction_model.Coulomb(osi, mu=0.04)
    frn3 = o3.friction_model.Coulomb(osi, mu=0.08)
    vert_mat = o3.uniaxial_material.Elastic(osi, e_mod=8.0e9, eta=0.0, eneg=None)
    rot_z_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
    rot_x_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
    rot_y_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
    o3.element.TripleFrictionPendulum(osi, ele_nodes=ele_nodes, frn1=frn1, frn2=frn2, frn3=frn3, vert_mat=vert_mat,
                                      rot_z_mat=rot_z_mat, rot_x_mat=rot_x_mat, rot_y_mat=rot_y_mat, l1=0.3937,
                                      l2=3.7465, l3=3.7465, d1=0.0716, d2=0.5043, d3=0.5043, big_w=1.3345e7,
                                      uy=0.001, kvt=1.0, min_fv=0.1, tol=1.0e-5)


def test_multiple_shear_spring():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 1.0)
    o3.element.MultipleShearSpring(osi, ele_nodes=ele_nodes, n_spring=1, mat=mat, lim=1.0, mass=1.0, orient=None)


def test_kikuchi_bearingadjust_pd_output():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0.2, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat_mss = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
    mat_mns = o3.uniaxial_material.Elastic(osi, e_mod=1.0e8, eta=0.0, eneg=None)
    o3.element.KikuchiBearingadjustPDOutput(osi, ele_nodes=ele_nodes, shape='round', size=0.5, total_rubber=0.2,
                                            n_mss=8, mat_mss=mat_mss, n_mns=4, mat_mns=mat_mns, ci=0.5, cj=0.5,
                                            total_height=0.2, lim_disp=0.005, mass=100.0)


def test_kikuchi_bearingdo_balance():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0.2, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat_mss = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
    mat_mns = o3.uniaxial_material.Elastic(osi, e_mod=1.0e8, eta=0.0, eneg=None)
    o3.element.KikuchiBearingdoBalance(osi, ele_nodes=ele_nodes, shape='round', size=0.5, total_rubber=0.2,
                                       n_mss=8, mat_mss=mat_mss, n_mns=4, mat_mns=mat_mns, lim_fo=1.0e-3,
                                       lim_fi=1.0e-3, n_iter=5, total_height=0.2, lim_disp=0.005, mass=100.0)


def test_yamamoto_biaxial_hd_rco_rs():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0.2, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.YamamotoBiaxialHDRcoRS(osi, ele_nodes=ele_nodes, tp=1, d_do=0.5, d_di=0.05, hr=0.2, cr=1.0, cs=1.0,
                                      mass=100.0)


def test_elastomeric_x():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.ElastomericX(osi, ele_nodes=ele_nodes, fy=2.0e4, alpha=0.1, gr=0.4e6, kbulk=2.0e9, d1=0.0, d2=0.5,
                            ts=0.003, tr=0.01, n=10, x1=1.0, x2=0.0, x3=0.0, y1=0.0, y2=1.0, y3=0.0, kc=10.0,
                            phi_m=0.5, ac=1.0, s_dratio=0.5, m=100.0, cd=0.0, tc=0.0, tag1=1, tag2=1, tag3=1,
                            tag4=1)


def test_rj_watson_eqs_bearing2d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    vy_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    mz_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    frn_mdl = o3.friction_model.Coulomb(osi, mu=1.0)
    o3.element.RJWatsonEqsBearing2D(osi, ele_nodes=ele_nodes, frn_mdl=frn_mdl, k_init=1.0, p_mat=p_mat, vy_mat=vy_mat,
                                    mz_mat=mz_mat, do_rayleigh=False, max_iter=1, tol=1.0, orient=None, mass=1.0,
                                    shear_dist=1.0)


def test_rj_watson_eqs_bearing3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    p_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    vy_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    vz_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    t_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    my_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    mz_mat = o3.uniaxial_material.Elastic(osi, 1, 1)
    orient_vals = [1, 0, 0]
    frn_mdl = o3.friction_model.Coulomb(osi, mu=1.0)
    o3.element.RJWatsonEqsBearing3D(osi, ele_nodes=ele_nodes, frn_mdl=frn_mdl, k_init=1.0, p_mat=p_mat,
                                    vy_mat=vy_mat, vz_mat=vz_mat, t_mat=t_mat, my_mat=my_mat, mz_mat=mz_mat,
                                    do_rayleigh=False, max_iter=1, tol=1.0, orient=orient_vals, mass=1.0, shear_dist=1.0)


def test_lead_rubber_x():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.LeadRubberX(osi, ele_nodes=ele_nodes, fy=5.0e4, alpha=0.1, gr=0.4e6, kbulk=2.0e9, d1=0.1, d2=0.5,
                           ts=0.003, tr=0.01, n=10, x1=1.0, x2=0.0, x3=0.0, y1=0.0, y2=1.0, y3=0.0, kc=10.0,
                           phi_m=0.5, ac=1.0, s_dratio=0.5, m=100.0, cd=0.0, tc=0.0, q_l=11200.0, c_l=130.0,
                           k_s=50.0, a_s=1.41e-5, tag1=1, tag2=1, tag3=1, tag4=1, tag5=1)


def test_hdr():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.HDR(osi, ele_nodes=ele_nodes, gr=0.4e6, kbulk=2.0e9, d1=0.0, d2=0.5, ts=0.003, tr=0.01, n=10,
                   a1=7.8e5, a2=1.0e7, a3=1.0e9, b1=1.0e4, b2=1.0e6, b3=10.0, c1=0.5, c2=0.3, c3=0.3, c4=0.5,
                   x1=1.0, x2=0.0, x3=0.0, y1=0.0, y2=1.0, y3=0.0, kc=10.0, phi_m=0.5, ac=1.0, s_dratio=0.5,
                   m=100.0, tc=0.0)


def test_fp_bearing_ptv():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat_a = o3.uniaxial_material.Elastic(osi, e_mod=1.0e10, eta=0.0, eneg=None)
    mat_b = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
    mat_c = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
    mat_d = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6, eta=0.0, eneg=None)
    o3.element.FPBearingPTV(osi, ele_nodes=ele_nodes, mu_ref=0.06, is_pressure_dependent=1, p_ref=50.0e6,
                            is_temperature_dependent=1, diffusivity=4.44e-6, conductivity=18.0,
                            is_velocity_dependent=1, rate_parameter=100.0, reffective_fp=2.2352, radius_contact=0.2,
                            k_initial=3.77e8, the_material_a=mat_a, the_material_b=mat_b, the_material_c=mat_c,
                            the_material_d=mat_d, x1=0.0, x2=0.0, x3=1.0, y1=1.0, y2=0.0, y3=0.0, shear_dist=0.0,
                            do_rayleigh=0, mass=0.0, max_iter=100, tol=1.0e-8, unit=1)


def test_elastomeric_bearing_bouc_wen_mod():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.ElastomericBearingBoucWenMod(osi, ele_nodes=ele_nodes, k_init=3.0e6, fy=2.0e4, gr=0.4e6,
                                            kbulk=2.0e9, d1=0.0, d2=0.5, ts=0.003, tr=0.01, n=10, alpha1=0.1,
                                            alpha2=0.0, mu=2.0, eta=1.0, beta=0.5, gamma=0.5, p_mod=[0.0, 1.0],
                                            shear_dist=0.5, mass=100.0, orient=[1, 0, 0, 0, 1, 0])


@pytest.mark.skip(reason='OPS_ElastomericBearingUFRP2d reads only one double (uy) and then expects the -P flag, '
                         'so the command cannot be parsed in openseespy 3.7/3.8')
def test_elastomeric_bearing_ufrp():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    p_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0e9, eta=0.0, eneg=None)
    mz_mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0e3, eta=0.0, eneg=None)
    o3.element.ElastomericBearingUFRP(osi, ele_nodes=ele_nodes, uy=0.005, a1=0.1, a2=0.1, a3=0.1, a4=0.1, a5=0.1,
                                      b=0.1, c=0.1, eta=1.0, beta=0.5, gamma=0.5, p_mat=p_mat, mz_mat=mz_mat)


def test_multi_fp2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.MultiFP2d(osi, ele_nodes=ele_nodes, w0=1.0e6, axial_case=1, r=[2.0, 0.5, 0.5], h=[0.1, 0.05, 0.05],
                         big_d=[0.6, 0.45, 0.45], d=[0.3, 0.2, 0.2], mu=[0.01, 0.04, 0.09], k_vert=1.0e9)


def test_triple_friction_pendulum_x():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    # the parser looks up a material with the tag tag2 (=2) as well as the four materials, so create tags 1 and 2
    vert_mat = o3.uniaxial_material.Elastic(osi, e_mod=8.0e9, eta=0.0, eneg=None)
    rot_mat = o3.uniaxial_material.Elastic(osi, e_mod=10.0, eta=0.0, eneg=None)
    o3.element.TripleFrictionPendulumX(osi, ele_nodes=ele_nodes, tag1=1, tag2=2, vert_mat=vert_mat,
                                       rot_z_mat=rot_mat, rot_x_mat=rot_mat, rot_y_mat=rot_mat, kp_factor=0,
                                       kt_factor=1, kv_factor=1, mu1=0.01, mu2=0.04, mu3=0.08, l1=0.3937,
                                       l2=3.7465, l3=3.7465, d1=0.0716, d2=0.5043, d3=0.5043, b1=0.508,
                                       b2=0.711, b3=0.711, t2=0.02, t3=0.02, big_w=1.3345e7, uy=0.001, kvt=1.0,
                                       min_fv=0.1, tol=1.0e-5, ref_p1=6.58e7, ref_p2=3.36e7, ref_p3=3.36e7,
                                       diffusivity=0.444e-5, conductivity=18.0, temperature0=20.0,
                                       rate_parameter=100.0, kt_model=1, unit=1)


def test_tpb1d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.TPB1D(osi, ele_nodes=ele_nodes, direction=1, mu=[0.01, 0.04, 0.09], r=[2.0, 0.5, 0.5],
                     h=[0.1, 0.05, 0.05], big_d=[0.6, 0.45, 0.45], d=[0.3, 0.2, 0.2], big_w=1.0e6)


def test_mns():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [0.2, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, e_mod=1.0e8, eta=0.0, eneg=None)
    o3.element.MNS(osi, ele_nodes=ele_nodes, n_divide=4, mat=mat, shape='round', size=0.5)


if __name__ == '__main__':
    test_elastomeric_bearing_bouc_wen2d()
