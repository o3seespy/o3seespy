import sys
from types import SimpleNamespace

import o3seespy as o3  # for testing only
import pytest

from tests.commands.backend import needs_openseespy_3_8


def _node_with_ndf(osi, coords, ndf):
    """Create a node with its own number of DOFs (o3.node.Node always uses the model ndf)."""
    osi.n_node += 1
    osi.to_process('node', [osi.n_node, *coords, '-ndf', ndf])
    return SimpleNamespace(tag=osi.n_node)


def test_surface_load():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.SurfaceLoad(osi, ele_nodes=ele_nodes, p=1.0)


def test_vs3d4():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.VS3D4(osi, ele_nodes=ele_nodes, big_e=1.0, big_g=1.0, rho=1.0, big_r=1.0, alpha_n=1.0, alpha_t=1.0)


def test_ac3d8():
    osi = o3.OpenSeesInstance(ndm=3, ndf=1)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(8)]
    mat = o3.nd_material.AcousticMedium(osi, k_mod=2.2e9, rho=1000.0)
    o3.element.AC3D8(osi, ele_nodes=ele_nodes, mat=mat)


def test_asi3d8():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    ele_nodes1 = [o3.node.Node(osi, *coords[x]) for x in range(4)]  # solid nodes, 3 DOFs
    ele_nodes2 = [_node_with_ndf(osi, coords[x], 1) for x in range(4)]  # acoustic nodes, 1 DOF
    o3.element.ASI3D8(osi, ele_nodes1=ele_nodes1, ele_nodes2=ele_nodes2)


def test_av3d4():
    osi = o3.OpenSeesInstance(ndm=3, ndf=1)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    mat = o3.nd_material.AcousticMedium(osi, k_mod=2.2e9, rho=1000.0)
    o3.element.AV3D4(osi, ele_nodes=ele_nodes, mat=mat)


@pytest.mark.skipif(sys.platform == 'win32', reason='creating PML crashes openseespy 3.8 on Windows')
def test_pml():
    osi = o3.OpenSeesInstance(ndm=2, ndf=5)
    coords = [[10, -2], [11, -2], [11, -1], [10, -1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.PML(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, ele_type=1, thickness=1.0, m=2.0,
                   big_r=1e-8, rd_half_width_x=10.0, depth=5.0, alpha=0.0, beta=0.0)


@pytest.mark.skipif(sys.platform == 'win32', reason='creating PML2D_12 crashes openseespy 3.8 on Windows')
def test_pml2d12():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[10, -2], [11, -2], [11, -1], [10, -1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    ele_nodes.append(_node_with_ndf(osi, [11.0, -1.0], 12))  # node with the 12 extra PML DOFs
    o3.element.PML2D12(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, ele_type=1, thickness=1.0, m=2.0,
                       big_r=1e-8, rd_half_width_x=10.0, depth=5.0, alpha=0.0, beta=0.0)


def test_pml2d3():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[10, -2], [10, -1], [11, -2], [11, -1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    ele_nodes.append(_node_with_ndf(osi, [11.0, -1.0], 3))  # same position as the last corner node
    o3.element.PML2D3(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, pml_thickness_x=1.0,
                      pml_thickness_y=1.0, half_width=10.0, depth=5.0, r0=1.25, big_r=1e-3, vc=60.0)


def test_pml2d5():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[10, -2], [10, -1], [11, -2], [11, -1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    ele_nodes.append(_node_with_ndf(osi, [11.0, -1.0], 5))  # same position as the last corner node
    o3.element.PML2D5(osi, ele_nodes=ele_nodes, e_mod=2.5e7, nu=0.3, rho=2.0, pml_thickness_x=1.0,
                      pml_thickness_y=1.0, half_width=10.0, depth=5.0, r0=1.25, big_r=1e-3, vc=60.0)


@pytest.mark.skipif(sys.platform == 'win32', reason='creating PML2DVISCOUS crashes openseespy 3.8 on Windows')
def test_pml2d_viscous():
    osi = o3.OpenSeesInstance(ndm=2, ndf=5)
    coords = [[10, -2], [11, -2], [11, -1], [10, -1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.PML2DViscous(osi, ele_nodes=ele_nodes, newmark_eta=1.0 / 12, newmark_beta=0.25, newmark_gamma=0.5,
                            e_mod=2.5e7, nu=0.3, rho=2.0, ele_type=1, thickness=1.0, m=2.0, big_r=1e-8,
                            rd_half_width_x=10.0, depth=5.0, alpha=0.0, beta=0.0)


@needs_openseespy_3_8
def test_pml3d_viscous():
    osi = o3.OpenSeesInstance(ndm=3, ndf=9)
    coords = [[10, 0, -1], [11, 0, -1], [11, 1, -1], [10, 1, -1], [10, 0, 0], [11, 0, 0], [11, 1, 0], [10, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(8)]
    mat = o3.nd_material.ElasticIsotropic(osi, 2.5e7, 0.3, 2.0)
    o3.element.PML3DViscous(osi, ele_nodes=ele_nodes, mat=mat, pml_thickness=1.0, mesh_type='General',
                            mesh_params=[10.0, 0.0, 0.0, 1.0, 0.0, 0.0])


def test_asd_absorbing_boundary2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.ASDAbsorbingBoundary2D(osi, ele_nodes=ele_nodes, big_g=1.15e9, nu=0.3, rho=2100.0, thickness=1.0,
                                      btype='L')


def test_asd_absorbing_boundary3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(8)]
    o3.element.ASDAbsorbingBoundary3D(osi, ele_nodes=ele_nodes, big_g=1.15e9, nu=0.3, rho=2100.0, btype='L')


def test_asd_embedded_node_element():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [0, 1]]
    r_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
    c_node = o3.node.Node(osi, 0.25, 0.25)
    o3.element.ASDEmbeddedNodeElement(osi, c_node=c_node, r_nodes=r_nodes, big_k=1.0e8)


def test_mason_pan12():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [4 / 3, 0], [8 / 3, 0], [4, 0], [4, 1], [4, 2], [4, 3], [8 / 3, 3], [4 / 3, 3], [0, 3], [0, 2],
              [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(12)]
    mat_1 = o3.uniaxial_material.Elastic(osi, 1.0e6)
    mat_2 = o3.uniaxial_material.Elastic(osi, 1.0e6)
    o3.element.MasonPan12(osi, ele_nodes=ele_nodes, mat_1=mat_1, mat_2=mat_2, thick=0.2, w_tot=0.1, w_1=0.5)


def test_mason_pan3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [4 / 3, 0, 0], [8 / 3, 0, 0], [4, 0, 0], [4, 1, 0], [4, 2, 0], [4, 3, 0], [8 / 3, 3, 0],
              [4 / 3, 3, 0], [0, 3, 0], [0, 2, 0], [0, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(12)]
    mat_1 = o3.uniaxial_material.Elastic(osi, 1.0e6)
    mat_2 = o3.uniaxial_material.Elastic(osi, 1.0e6)
    o3.element.MasonPan3D(osi, ele_nodes=ele_nodes, mat_1=mat_1, mat_2=mat_2, thick=0.2, w_tot=0.1, w_1=0.5)


def test_fsi_fluid_boundary_element2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=1)
    coords = [[0, 0], [1, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.FSIFluidBoundaryElement2D(osi, ele_nodes=ele_nodes, cc=1440.0, alpha=0.5, g=9.81, thickness=1.0)


def test_fsi_fluid_element2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=1)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.FSIFluidElement2D(osi, ele_nodes=ele_nodes, cc=1440.0, thickness=1.0)


def test_fsi_interface_element2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [1, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.FSIInterfaceElement2D(osi, ele_nodes=ele_nodes, rho=1000.0, thickness=1.0)


def test_pile_toe3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    ele_node = o3.node.Node(osi, 0.0, 0.0, 0.0)
    beam_node_i = o3.node.Node(osi, 0.0, 0.0, 0.0)
    beam_node_j = o3.node.Node(osi, 0.0, 0.0, 1.0)
    transf = o3.geom_transf.Linear3D(osi, vecxz=[1.0, 0.0, 0.0])
    o3.element.PileToe3D(osi, ele_node=ele_node, beam_node_i=beam_node_i, beam_node_j=beam_node_j, radius=0.5,
                         k=1.0e5, transf=transf)


def test_py_macro2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    ele_nodes = [o3.node.Node(osi, 0.0, 0.0), o3.node.Node(osi, 1.0, 0.0)]
    o3.element.PYMacro2D(osi, ele_nodes=ele_nodes, big_k=1.0e4, py=100.0, a=10.0, b=0.5, g=0.5, m1=1.0, m2=1.0,
                         w1=1.0, p1=1.0, big_s1=1.0, beta=1.0, s1=1.0, tolerance=1.0e-8, max_num_iter=20)


def test_rocking_bc():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    ele_nodes = [o3.node.Node(osi, 0.0, 2.4665), o3.node.Node(osi, 0.0, 0.0)]
    o3.element.RockingBC(osi, ele_nodes=ele_nodes, nw=15, e_mod=2.42e7, nu=0.0, sy=-2.42e4, big_b=1.0, w=1.0, mu=0.0)
