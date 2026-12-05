import o3seespy as o3  # for testing only
import pytest


def test_truss():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 200.0e3)
    o3.element.Truss(osi, ele_nodes=ele_nodes, big_a=0.01, mat=mat, rho=0.5, c_flag=1, r_flag=1)


def test_corot_truss():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 200.0e3)
    o3.element.CorotTruss(osi, ele_nodes=ele_nodes, big_a=0.01, mat=mat, rho=0.5, c_flag=1, r_flag=1)


def test_truss2():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [2, 0], [2, 1]]
    nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 200.0e3)
    o3.element.Truss2(osi, ele_nodes=nodes[:2], aux_nodes=nodes[2:], big_a=0.01, mat=mat, rho=0.5, r_flag=1)


def test_corot_truss2():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [2, 0], [2, 1]]
    nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 200.0e3)
    o3.element.CorotTruss2(osi, ele_nodes=nodes[:2], aux_nodes=nodes[2:], big_a=0.01, mat=mat, rho=0.5)


def test_truss_section():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 200.0e3)
    sec = o3.section.Uniaxial(osi, mat=mat, quantity='P')
    o3.element.TrussSection(osi, ele_nodes=ele_nodes, sec=sec, rho=0.5, c_flag=1, r_flag=1)


def test_corot_truss_section():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 200.0e3)
    sec = o3.section.Uniaxial(osi, mat=mat, quantity='P')
    o3.element.CorotTrussSection(osi, ele_nodes=ele_nodes, sec=sec, rho=0.5, c_flag=1, r_flag=1)


def test_n4_biaxial_truss():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [2, 0], [2, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.uniaxial_material.Elastic(osi, 200.0e3)
    o3.element.N4BiaxialTruss(osi, ele_nodes=ele_nodes, big_a=0.01, mat=mat, rho=0.5, r_flag=1)


def test_inertia_truss():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.InertiaTruss(osi, ele_nodes=ele_nodes, mr=10.0)


def test_f_truss():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.FTruss(osi, ele_nodes=ele_nodes, big_a=0.01, e_mod=200.0e3)
