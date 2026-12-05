from types import SimpleNamespace

import o3seespy as o3  # for testing only
import pytest


def test_tri31():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
    mat = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
    o3.element.Tri31(osi, ele_nodes=ele_nodes, thick=1.0, otype=o3.cc.PLANE_STRAIN, mat=mat, pressure=1.0, rho=1.0, b1=1.0, b2=1.0)



def test_asd_shell_t3():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
    o3.element.ASDShellT3(osi, ele_nodes=ele_nodes, sec=sec)


def test_shell_nldkgt_thermal():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    sec = o3.section.ElasticMembranePlateSection(osi, e_mod=3.0e7, nu=0.2, h=0.2, rho=0.0)
    o3.element.ShellNLDKGTThermal(osi, ele_nodes=ele_nodes, sec=sec)


def test_tri6n():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
    coords = [[0, 0], [1, 0], [0, 1], [0.5, 0], [0.5, 0.5], [0, 0.5]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.Tri6n(osi, ele_nodes=ele_nodes, thick=0.5, otype='PlaneStrain', mat=mat, pressure=0.0, rho=2.0, b1=0.0, b2=0.0)


def test_tri_surface_load():
    osi = o3.OpenSeesInstance(ndm=3, ndf=3)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.TriSurfaceLoad(osi, ele_nodes=ele_nodes, pressure=10.0, rho_h=0.0)


@pytest.mark.skip(reason='segfaults in openseespy when created outside a PFEM model (pressureConstraint/PFEM mesh)')
def test_mini():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    for node in ele_nodes:  # each velocity node needs a pressure node
        osi.to_process('pressureConstraint', [node.tag, node.tag + 100])
    ele_nodes.append(SimpleNamespace(tag=200))  # tag of the bubble node, which the element creates itself
    o3.element.MINI(osi, ele_nodes=ele_nodes, rho=1000.0, mu=1.0e-3, b1=0.0, b2=-9.81, thickness=1.0, kappa=2.0e9)
