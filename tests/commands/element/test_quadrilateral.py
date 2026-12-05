import o3seespy as o3  # for testing only
import pytest


def test_quad():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    obj = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.Quad(osi, ele_nodes=ele_nodes, thick=1.0, otype='PlaneStrain', mat=obj, pressure=1.0, rho=1.0, b1=0.0, b2=0.0)



def test_shell_mitc4():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
    o3.element.ShellMITC4(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_dkgq():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
    o3.element.ShellDKGQ(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_dkgt():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
    o3.element.ShellDKGT(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_nldkgq():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
    o3.element.ShellNLDKGQ(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_nldkgt():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
    o3.element.ShellNLDKGT(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_nl():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0], [1, 0.5], [0.5, 1], [0, 0.5], [0.5, 0.5]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
    o3.element.ShellNL(osi, ele_nodes=ele_nodes, sec=sec)


def test_bbar_quad():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.BbarQuad(osi, ele_nodes=ele_nodes, thick=1.0, mat=mat)


def test_enhanced_quad():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    obj = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.EnhancedQuad(osi, ele_nodes=ele_nodes, thick=1.0, otype='PlaneStress', mat=obj)


def test_ss_pquad():
    osi = o3.OpenSeesInstance(ndm=2)
    obj = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.SSPquad(osi, ele_nodes=ele_nodes, mat=obj, otype='PlaneStrain', thick=1.0, b1=0.0, b2=0.0)


if __name__ == '__main__':
    test_bbar_quad()



def test_asd_shell_q4():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
    o3.element.ASDShellQ4(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_mitc4_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
    o3.element.ShellMITC4Thermal(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_nldkgq_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
    o3.element.ShellNLDKGQThermal(osi, ele_nodes=ele_nodes, sec=sec)


def test_quad3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.Quad3d(osi, ele_nodes=ele_nodes, thick=0.5, otype='PlaneStrain', mat=mat, pressure=0.0, rho=2.0, b1=0.0, b2=0.0)


def test_quad8n():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0], [1, 0.5], [0.5, 1], [0, 0.5]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.Quad8n(osi, ele_nodes=ele_nodes, thick=0.5, otype='PlaneStrain', mat=mat, pressure=0.0, rho=2.0, b1=0.0, b2=0.0)


def test_quad9n():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0], [1, 0.5], [0.5, 1], [0, 0.5], [0.5, 0.5]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.Quad9n(osi, ele_nodes=ele_nodes, thick=0.5, otype='PlaneStrain', mat=mat, pressure=0.0, rho=2.0, b1=0.0, b2=0.0)


def test_quad_with_sensitivity():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.QuadWithSensitivity(osi, ele_nodes=ele_nodes, thick=0.5, otype='PlaneStrain', mat=mat, pressure=0.0, rho=2.0, b1=0.0, b2=0.0)


def test_nine_node_quad():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0], [1, 0.5], [0.5, 1], [0, 0.5], [0.5, 0.5]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.NineNodeQuad(osi, ele_nodes=ele_nodes, mat=mat)


def test_quad4_fiber_overlay():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    mat = o3.uniaxial_material.Elastic(osi, 2.0e8)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.Quad4FiberOverlay(osi, ele_nodes=ele_nodes, mat=mat, area_fiber=0.001, beta1=1.5, beta2=3.5)


def _wall_nodes(osi):
    # 2000 mm wide, 3000 mm high wall panel in the x-z plane, nodes counter-clockwise from the bottom left
    coords = [[0, 0, 0], [2000, 0, 0], [2000, 0, 3000], [0, 0, 3000]]
    return [o3.node.Node(osi, *crd) for crd in coords]


def _mvlem_3d_inputs(osi):
    # four macro-fibers (N, mm, MPa): boundary elements with 3 % steel and web fibers with 1 % steel
    widths = [200.0, 800.0, 800.0, 200.0]
    inputs = dict(m=4, thick=[200.0] * 4, widths=widths, rho=[0.03, 0.01, 0.01, 0.03])
    conc = o3.uniaxial_material.Concrete02(osi, fpc=-30.0, epsc0=-0.002, fpcu=-6.0, eps_u=-0.01, lamb=0.1, ft=3.0,
                                           ets=3000.0)
    steel = o3.uniaxial_material.Steel02(osi, fy=420.0, e0=200000.0, b=0.01, params=[18.0, 0.925, 0.15])
    inputs['mat_concretes'] = [conc] * 4
    inputs['mat_steels'] = [steel] * 4
    inputs['mat_shear'] = o3.uniaxial_material.Elastic(osi, e_mod=2.0e6)
    return inputs


def test_mvlem_3d_cor():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _mvlem_3d_inputs(osi)
    o3.element.MVLEM3DCoR(osi, ele_nodes=ele_nodes, c=0.4, **inputs)


def test_mvlem_3d_thick_mod():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _mvlem_3d_inputs(osi)
    o3.element.MVLEM3DThickMod(osi, ele_nodes=ele_nodes, t_mod=0.63, **inputs)


def test_mvlem_3d_poisson():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _mvlem_3d_inputs(osi)
    o3.element.MVLEM3DPoisson(osi, ele_nodes=ele_nodes, nu=0.25, **inputs)


def test_mvlem_3d_density():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _mvlem_3d_inputs(osi)
    o3.element.MVLEM3DDensity(osi, ele_nodes=ele_nodes, dens=2.4e-9, **inputs)


def _sfi_mvlem_3d_inputs(osi):
    # four macro-fibers (N, mm, MPa), each with its own FSAM nD material
    s_x = o3.uniaxial_material.Elastic(osi, e_mod=200000.0, eta=0.0, eneg=None)
    s_y = o3.uniaxial_material.Elastic(osi, e_mod=200000.0, eta=0.0, eneg=None)
    conc = o3.uniaxial_material.ConcreteCM(osi, fpcc=-41.4, epcc=-0.0021, ec=31000.0, rc=7.3, xcrn=2.3, ft=2.7,
                                           et=0.00008, rt=1.2, xcrp=10000.0)
    mats = [o3.nd_material.FSAM(osi, rho=0.0, s_x=s_x, s_y=s_y, conc=conc, rou_x=0.0027, rou_y=0.0027, nu=0.2,
                                alfadow=0.012) for _ in range(4)]
    return dict(m=4, thicks=[200.0] * 4, widths=[200.0, 800.0, 800.0, 200.0], mats=mats)


def test_sfi_mvlem_3d_cor():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _sfi_mvlem_3d_inputs(osi)
    o3.element.SFIMVLEM3DCoR(osi, ele_nodes=ele_nodes, c=0.4, **inputs)


def test_sfi_mvlem_3d_thick_mod():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _sfi_mvlem_3d_inputs(osi)
    o3.element.SFIMVLEM3DThickMod(osi, ele_nodes=ele_nodes, t_mod=0.63, **inputs)


def test_sfi_mvlem_3d_poisson():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _sfi_mvlem_3d_inputs(osi)
    o3.element.SFIMVLEM3DPoisson(osi, ele_nodes=ele_nodes, nu=0.25, **inputs)


def test_sfi_mvlem_3d_density():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_nodes = _wall_nodes(osi)
    inputs = _sfi_mvlem_3d_inputs(osi)
    o3.element.SFIMVLEM3DDensity(osi, ele_nodes=ele_nodes, dens=2.4e-9, **inputs)
