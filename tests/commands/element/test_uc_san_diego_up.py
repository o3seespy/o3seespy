from types import SimpleNamespace

import o3seespy as o3  # for testing only
import pytest


def _node_with_ndf(osi, coords, ndf):
    """Create a node with its own number of DOFs (o3.node.Node always uses the model ndf)."""
    osi.n_node += 1
    osi.to_process('node', [osi.n_node, *coords, '-ndf', ndf])
    return SimpleNamespace(tag=osi.n_node)


def test_quad_up():
    osi = o3.OpenSeesInstance(ndm=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.QuadUP(osi, ele_nodes=ele_nodes, thick=1.0, mat=mat, bulk=1.0, fmass=1.0, h_perm=1.0, v_perm=1.0, b1=0, b2=0, t=0)


def test_brick_up():
    osi = o3.OpenSeesInstance(ndm=3, ndf=4)  # u-p bricks need 3 displacement DOFs and 1 pressure DOF
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.nd_material.ElasticIsotropic(osi, 2.0e4, 0.3)
    o3.element.BrickUP(osi, ele_nodes=ele_nodes, mat=mat, bulk=2.2e6, fmass=1.0, perm_x=1.0e-4, perm_y=1.0e-4, perm_z=1.0e-4, b_x=0, b_y=0, b_z=-9.81)


def test_bbar_quad_up():
    osi = o3.OpenSeesInstance(ndm=2)
    mat = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    o3.element.BbarQuadUP(osi, ele_nodes=ele_nodes, thick=1.0, mat=mat, bulk=1.0, fmass=1.0, h_perm=1.0, v_perm=1.0, b1=0, b2=0, t=0)


def test_bbar_brick_up():
    osi = o3.OpenSeesInstance(ndm=3, ndf=4)  # u-p bricks need 3 displacement DOFs and 1 pressure DOF
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
    mat = o3.nd_material.ElasticIsotropic(osi, 2.0e4, 0.3)
    o3.element.BbarBrickUP(osi, ele_nodes=ele_nodes, mat=mat, bulk=2.2e6, fmass=1.0, perm_x=1.0e-4, perm_y=1.0e-4, perm_z=1.0e-4, b_x=0, b_y=0, b_z=-9.81)


def test_n94quad_up():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    # nine nodes: the four corner nodes have 3 DOFs (u, u, p), the five other nodes have 2 DOFs (u, u)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1], [0.5, 0], [1, 0.5], [0.5, 1], [0, 0.5], [0.5, 0.5]]
    ele_nodes = [_node_with_ndf(osi, coords[x], 3 if x < 4 else 2) for x in range(len(coords))]
    mat = o3.nd_material.ElasticIsotropic(osi, 2.0e4, 0.3)
    o3.element.N94QuadUP(osi, ele_nodes=ele_nodes, thick=1.0, mat=mat, bulk=2.2e6, fmass=1.0, h_perm=1.0e-4, v_perm=1.0e-4, b1=0, b2=-9.81)


def test_n208brick_up():
    osi = o3.OpenSeesInstance(ndm=3, ndf=4)
    # twenty nodes: the eight corner nodes have 4 DOFs (u, u, u, p), the twelve mid-edge nodes have 3 DOFs (u, u, u)
    coords = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1],
              [0.5, 0, 0], [1, 0.5, 0], [0.5, 1, 0], [0, 0.5, 0], [0.5, 0, 1], [1, 0.5, 1], [0.5, 1, 1], [0, 0.5, 1],
              [0, 0, 0.5], [1, 0, 0.5], [1, 1, 0.5], [0, 1, 0.5]]
    ele_nodes = [_node_with_ndf(osi, coords[x], 4 if x < 8 else 3) for x in range(len(coords))]
    mat = o3.nd_material.ElasticIsotropic(osi, 2.0e4, 0.3)
    o3.element.N208BrickUP(osi, ele_nodes=ele_nodes, mat=mat, bulk=2.2e6, fmass=1.0, perm_x=1.0e-4, perm_y=1.0e-4, perm_z=1.0e-4, b_x=0, b_y=0, b_z=-9.81)
