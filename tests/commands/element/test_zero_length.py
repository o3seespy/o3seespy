import o3seespy as o3  # for testing only
import pytest


def test_zero_length():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    bilinear_mat = o3.uniaxial_material.Steel01(osi, fy=300., e0=200.0e3, b=0.01)
    o3.element.ZeroLength(osi, ele_nodes, mats=[bilinear_mat], dirs=[o3.cc.DOF2D_X], r_flag=1)


def test_zero_length_nd():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e6, nu=0.3)
    uni = o3.uniaxial_material.Elastic(osi, e_mod=30.0e6)
    o3.element.ZeroLengthND(osi, ele_nodes=ele_nodes, mat=mat, uni=uni, orient=[1, 0, 0, 0, 1, 0])


def test_zero_length_section():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    sec = o3.section.Elastic2D(osi, 10.0, 1.0, 1.0)
    o3.element.ZeroLengthSection(osi, ele_nodes=ele_nodes, sec=sec, r_flag=1.0, orient=[1.0, 1.0, 1.0])


def test_coupled_zero_length():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    mat = o3.uniaxial_material.Elastic(osi, 1.0)
    o3.element.CoupledZeroLength(osi, ele_nodes=ele_nodes, dirn1=1, dirn2=1, mat=mat, r_flag=1)


def test_zero_length_contact2dnormal():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.ZeroLengthContact2Dnormal(osi, ele_nodes=ele_nodes, kn=1.0e9, kt=1.0e9, mu=0.5, nx=1.0, ny=0.0)


def test_zero_length_contact3d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.ZeroLengthContact3D(osi, ele_nodes=ele_nodes, kn=1.0, kt=1.0, mu=1.0, c=1.0, direction=1)


def test_zero_length_contact_nts2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0.5, 0.0], [0, 0], [1.0, 0.0]]
    nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
    o3.element.ZeroLengthContactNTS2D(osi, s_nd_num=1, m_nd_num=2, nodes=nodes, kn=1.0e9, kt=1.0e9, phi=30.0)


def test_zero_length_interface2ddof():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0.5, 0.0], [0, 0], [1.0, 0.0]]
    nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
    o3.element.ZeroLengthInterface2Ddof(osi, s_nd_num=1, m_nd_num=2, sdof=2, mdof=2, nodes=nodes, kn=1.0e9,
                                        kt=1.0e9, phi=30.0)


def test_zero_length_impact3d():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.ZeroLengthImpact3D(osi, ele_nodes=ele_nodes, direction=1, init_gap=1.0, friction_ratio=1.0, kt=1.0, kn=1.0, kn2=1.0, delta_y=1.0, cohesion=1.0)


def test_zero_length_contact_asd_implex():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.ZeroLengthContactASDimplex(osi, ele_nodes=ele_nodes, kn=1.0e10, kt=100.0, mu=0.5,
                                          orient=[0.0, 1.0, 0.0], int_type=0)


def test_zero_length_rocking():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.ZeroLengthRocking(osi, ele_nodes=ele_nodes, kr=1.0e6, radius=1.0, theta0=0.1, kappa=1.0e8,
                                 orient=[1, 0, 0, 0, 1, 0], xi=1.0e-8, d_tol=1.0e-7, v_tol=1.0e-7)
