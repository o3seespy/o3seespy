import o3seespy as o3  # for testing only
import pytest


def test_elastic_beam_column2d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    o3.element.ElasticBeamColumn2D(osi, ele_nodes=ele_nodes, area=1.0, e_mod=1.0, iz=1.0, transf=transf, mass=1.0)


def test_elastic_beam_column3d():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [1, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    #transf = o3.geom_transf.Linear3D(osi, [])
    transf = o3.geom_transf.Linear3D(osi, vecxz=[1.0, 1.0, 0.0], d_i=[1.0, 1.0, 0.0], d_j=[1.0, 1.0, 0.5])
    o3.element.ElasticBeamColumn3D(osi, ele_nodes=ele_nodes, area=1.0, e_mod=1.0, g_mod=1.0, jxx=1.0, iy=1.0, iz=1.0, transf=transf, mass=1.0)


def test_mod_elastic_beam2dmass():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    o3.element.ModElasticBeam2D(osi, ele_nodes=ele_nodes, area=1.0, e_mod=1.0, iz=1.0, k11=1.0, k33=1.0, k44=1.0, transf=transf, mass=1.0)


def test_elastic_timoshenko_beam2d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    o3.element.ElasticTimoshenkoBeam2D(osi, ele_nodes=ele_nodes, e_mod=1.0, g_mod=1.0, area=1.0, iz=1.0, avy=1.0, transf=transf, mass=1.0)


def test_elastic_timoshenko_beam3d():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
    o3.element.ElasticTimoshenkoBeam3D(osi, ele_nodes=ele_nodes, e_mod=2.0e8, g_mod=8.0e7, area=0.01, jxx=1.6e-4, iy=8.0e-5, iz=8.0e-5, avy=0.005, avz=0.005, transf=transf, mass=0.08, c_mass=True)


def test_disp_beam_column():
    osi = o3.OpenSeesInstance(ndm=2)
    i_node = o3.node.Node(osi, 0.0, 0.0)
    j_node = o3.node.Node(osi, 0.0, 1.0)
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.DispBeamColumn(osi, ele_nodes=[i_node, j_node], transf=transf, integration=integration, c_mass=1, mass=0.0)


def test_force_beam_column():
    osi = o3.OpenSeesInstance(ndm=2)
    i_node = o3.node.Node(osi, 0.0, 0.0)
    j_node = o3.node.Node(osi, 0.0, 1.0)
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.ForceBeamColumn(osi, ele_nodes=[i_node, j_node], transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.0)


def test_nonlinear_beam_column():
    osi = o3.OpenSeesInstance(ndm=2)
    i_node = o3.node.Node(osi, 0.0, 0.0)
    j_node = o3.node.Node(osi, 3.0, 0.0)
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    transf = o3.geom_transf.Linear2D(osi, [])
    o3.element.NonlinearBeamColumn(osi, ele_nodes=[i_node, j_node], num_intgr_pts=5, sec=sec, transf=transf,
                                   max_iter=10, tol=1e-12, mass=0.0, int_type="Radau")


@pytest.mark.skip(reason='DispBeamColumn2dInt only accepts FiberSection2dInt sections and a LinearInt transformation '
                         '(otherwise OpenSees calls exit(-1)), and openseespy has no command to create either of them')


def test_disp_beam_column_int():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    transf = o3.geom_transf.Linear2D(osi, [])
    o3.element.DispBeamColumnInt(osi, ele_nodes=ele_nodes, num_intgr_pts=4, sec=sec, transf=transf, c_rot=0.5, mass=0.08)


def test_mvlem():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 2]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    conc = o3.uniaxial_material.Concrete01(osi, fpc=-30.0e3, epsc0=-0.002, fpcu=-6.0e3, eps_u=-0.006)
    steel = o3.uniaxial_material.Steel02(osi, fy=400.0e3, e0=2.0e8, b=0.01, params=[18.0, 0.925, 0.15])
    mat_shear = o3.uniaxial_material.Elastic(osi, e_mod=1.0e6)
    o3.element.MVLEM(osi, dens=2.4, ele_nodes=ele_nodes, m=2, c=0.4, thick=[0.2, 0.2], widths=[0.5, 0.5],
                     rho=[0.01, 0.01], mat_concretes=[conc, conc], mat_steels=[steel, steel], mat_shear=mat_shear)


def test_sfimvlem():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 2]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    mats = [o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2), o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2)]
    o3.element.SFIMVLEM(osi, ele_nodes=ele_nodes, m=2, c=0.4, thick=[0.2, 0.2], widths=[0.5, 0.5], mats=mats)


def test_beam_with_hinges():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    o3.element.BeamWithHinges(osi,
        ele_nodes=ele_nodes, sec_i=sec, lp_i=0.3, sec_j=sec, lp_j=0.3, e_mod=2.0e8, area=0.01, iz=8.0e-5,
        transf=transf, max_iter=10, tol=1e-12, num_sub=4, sub_fac=10.0, mass=0.08)


def test_beam_gt():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    mat_flex = o3.uniaxial_material.Elastic(osi, 5.0e4)
    mat_shear = o3.uniaxial_material.Elastic(osi, 2.0e5)
    mat_axial = o3.uniaxial_material.Elastic(osi, 3.0e6)
    o3.element.BeamGT(osi,
        ele_nodes=ele_nodes, mat_flex=mat_flex, mat_shear=mat_shear, mat_axial=mat_axial, lp1=0.2, lp2=0.2,
        lr=0.5, fc=1.2)


@pytest.mark.skip(reason='openseespy 3.8 never returns from creating dispBeamColumn3dID (hangs)')
def test_disp_beam_column3d_id():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
    sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.DispBeamColumn3dID(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)


def test_disp_beam_column_asym():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
    sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.DispBeamColumnAsym(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08,
        shear_center=[0.02, 0.01])


def test_disp_beam_column_nl():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.DispBeamColumnNL(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)


def test_disp_beam_column_thermal():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.DispBeamColumnThermal(osi, ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)


def test_disp_beam_column_warping():
    osi = o3.OpenSeesInstance(ndm=3)
    osi.to_process('model', ['BasicBuilder', '-ndm', 3, '-ndf', 7])
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Corotational3D(osi, vecxz=[0.0, 0.0, 1.0])
    sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.DispBeamColumnWarping(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)


def test_disp_beam_column_with_sensitivity():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.DispBeamColumnWithSensitivity(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)


def test_timoshenko_beam_column():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5, g_mod=8.0e7, alpha_y=0.833)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.TimoshenkoBeamColumn(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08)


def test_force_beam_column_cbdi():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.ForceBeamColumnCBDI(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, shear=True,
        mass=0.08)


def test_force_beam_column_csbdi():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.ForceBeamColumnCSBDI(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.08)


def test_force_beam_column_thermal():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
    sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.ForceBeamColumnThermal(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.08)


def test_force_beam_column_warping():
    osi = o3.OpenSeesInstance(ndm=2, ndf=4)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Corotational2D(osi)
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.ForceBeamColumnWarping(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, max_iter=10, tol=1e-12, mass=0.08)


def test_elastic_force_beam_column():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.ElasticForceBeamColumn(osi, ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)


def test_elastic_force_beam_column_warping():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.ElasticForceBeamColumnWarping(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08)


def test_gradient_inelastic_beam_column():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.GradientInelasticBeamColumn(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, lc=0.5, const_h=True, max_iter=50,
        min_tol=1e-10, max_tol=1e-8, cor_control=[0.01, 0.02])


def test_mixed_beam_column():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    sec = o3.section.Elastic2D(osi, 2.0e8, 0.01, 8.0e-5)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.MixedBeamColumn(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, mass=0.08, do_rayleigh=1,
        geom_nonlinear=True)


def test_mixed_beam_column_asym():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
    sec = o3.section.Elastic3D(osi, 2.0e8, 0.01, 8.0e-5, 8.0e-5, 8.0e7, 1.6e-4)
    integration = o3.beam_integration.Lobatto(osi, sec, 5)
    o3.element.MixedBeamColumnAsym(osi,
        ele_nodes=ele_nodes, transf=transf, integration=integration, c_mass=True, mass=0.08,
        shear_center=[0.02, 0.01], do_rayleigh=1, geom_linear=True)


def test_elastic_beam_column_warping():
    osi = o3.OpenSeesInstance(ndm=3)
    osi.to_process('model', ['BasicBuilder', '-ndm', 3, '-ndf', 7])
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Corotational3D(osi, vecxz=[0.0, 0.0, 1.0])
    o3.element.ElasticBeamColumnWarping(osi,
        ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, g_mod=8.0e7, jxx=1.6e-4, iy=8.0e-5, iz=8.0e-5,
        transf=transf, cw=1.0e-7, mass=0.08)


def test_elastic2d_gnl():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.Elastic2dGNL(osi, ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, linear=False)


def test_mod_elastic_beam3d():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear3D(osi, vecxz=[0.0, 0.0, 1.0])
    o3.element.ModElasticBeam3D(osi,
        ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, g_mod=8.0e7, jxx=1.6e-4, iy=8.0e-5, iz=8.0e-5,
        k11y=1.1, k33y=1.1, k44y=1.1, k11z=1.1, k33z=1.1, k44z=1.1, transf=transf, c_mass=True, mass=0.08)


def test_component_element():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    transf = o3.geom_transf.Linear2D(osi, [])
    mat = o3.uniaxial_material.Elastic(osi, 5.0e4)
    o3.element.ComponentElement(osi,
        ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, transf=transf, hinges=[mat, mat], rho=0.08,
        c_mass=True)


def test_pipe():
    from types import SimpleNamespace
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [3, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    # no o3seespy wrapper for the Pipe section: create it with openseespy and wrap its tag
    osi.n_mat += 1
    pipe_mat = SimpleNamespace(tag=osi.n_mat)
    osi.to_process('uniaxialMaterial', ['Pipe', pipe_mat.tag, 2, 20.0, 2.0e8, 0.3, 1.2e-5, 200.0, 1.9e8, 0.3, 1.3e-5])
    osi.n_sect += 1
    pipe_sec = SimpleNamespace(tag=osi.n_sect)
    osi.to_process('section', ['Pipe', pipe_sec.tag, 0.1683, 0.0071])
    o3.element.Pipe(osi,
        ele_nodes=ele_nodes, pipe_mat=pipe_mat, pipe_sec=pipe_sec, t0=20.0, pressure=1.0e3,
        no_thermal_load=False, no_pressure_load=False)


def test_curved_pipe():
    from types import SimpleNamespace
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[1, 0, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    # no o3seespy wrapper for the Pipe section: create it with openseespy and wrap its tag
    osi.n_mat += 1
    pipe_mat = SimpleNamespace(tag=osi.n_mat)
    osi.to_process('uniaxialMaterial', ['Pipe', pipe_mat.tag, 2, 20.0, 2.0e8, 0.3, 1.2e-5, 200.0, 1.9e8, 0.3, 1.3e-5])
    osi.n_sect += 1
    pipe_sec = SimpleNamespace(tag=osi.n_sect)
    osi.to_process('section', ['Pipe', pipe_sec.tag, 0.1683, 0.0071])
    o3.element.CurvedPipe(osi,
        ele_nodes=ele_nodes, pipe_mat=pipe_mat, pipe_sec=pipe_sec, center=[0.0, 0.0, 0.0], t0=20.0,
        pressure=1.0e3, tol_wall=0.1)


@pytest.mark.skip(reason='openseespy has no command that creates a YieldSurface_BC (or CyclicModel) object, so OPS_getYieldSurface_BC returns null and the element cannot be built')


def test_inelastic2d_ys01():
    from types import SimpleNamespace
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    # no o3seespy wrapper or openseespy command exists for a yield surface: stand-in with a tag only
    ys = SimpleNamespace(tag=1)
    o3.element.Inelastic2dYS01(osi,
        ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, ys1=ys, ys2=ys, rf_algo=-1)


@pytest.mark.skip(reason='openseespy has no command that creates a YieldSurface_BC (or CyclicModel) object, so OPS_getYieldSurface_BC returns null and the element cannot be built')


def test_inelastic2d_ys02():
    from types import SimpleNamespace
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    # no o3seespy wrapper or openseespy command exists for a yield surface: stand-in with a tag only
    ys = SimpleNamespace(tag=1)
    o3.element.Inelastic2dYS02(osi,
        ele_nodes=ele_nodes, area=0.01, e_mod=2.0e8, iz=8.0e-5, ys1=ys, ys2=ys, cyc_type=1, delp_max=0.01,
        alfa=0.1, beta=0.1)


@pytest.mark.skip(reason='openseespy has no command that creates a YieldSurface_BC (or CyclicModel) object, so OPS_getYieldSurface_BC returns null and the element cannot be built')


def test_inelastic2d_ys03():
    from types import SimpleNamespace
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [3, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    # no o3seespy wrapper or openseespy command exists for a yield surface: stand-in with a tag only
    ys = SimpleNamespace(tag=1)
    o3.element.Inelastic2dYS03(osi,
        ele_nodes=ele_nodes, a_tens=0.01, a_comp=0.01, e_mod=2.0e8, i_pos=8.0e-5, i_neg=8.0e-5, ys1=ys,
        ys2=ys, rf_algo=-1)


def test_mefi():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 2], [0, 2]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    sec = o3.section.Elastic2D(osi, 3.0e7, 0.2, 1.0e-3, g_mod=1.25e7, alpha_y=0.833)
    o3.element.MEFI(osi, ele_nodes=ele_nodes, m=2, widths=[0.5, 0.5], secs=[sec, sec])


def test_esfi():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 2]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    mats = [o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2), o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2)]
    o3.element.ESFI(osi, ele_nodes=ele_nodes, m=2, c=0.4, thick=[0.2, 0.2], widths=[0.5, 0.5], mats=mats)


def test_esfimvlem3d():
    osi = o3.OpenSeesInstance(ndm=3)
    coords = [[0, 0, 0], [1, 0, 0], [0, 2, 0], [1, 2, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    mats = [o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2), o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.2)]
    o3.element.ESFIMVLEM3D(osi,
        ele_nodes=ele_nodes, m=2, thick=[0.2, 0.2], widths=[0.5, 0.5], mats=mats, c=0.4, thick_mod=0.63,
        poisson=0.25, density=2.4, eave=3.0e7)
