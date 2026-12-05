import o3seespy as o3  # for testing only
import pytest


def test_beam_column_joint():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None) for x in range(13)]
    o3.element.BeamColumnJoint(osi, ele_nodes, *mats, ele_height_fac=1.0, ele_width_fac=1.0)


def test_elastic_tubular_joint():
    osi = o3.OpenSeesInstance(ndm=2)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    o3.element.ElasticTubularJoint(osi, ele_nodes=ele_nodes, brace_diameter=1.0, brace_angle=1.0, big_e=1.0, chord_diameter=1.0, chord_thickness=1.0, chord_angle=1.0)


def test_joint2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0.5], [0.5, 0], [1, 0.5], [0.5, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    ele_nodes.append(o3.node.Node(osi, 0.5, 0.5, build=0))  # internal node must not exist in the domain
    mat_c = o3.uniaxial_material.Elastic(osi, e_mod=1.0e5)
    o3.element.Joint2D(osi, ele_nodes=ele_nodes, mat_c=mat_c, lrg_dsp=0)


@pytest.mark.skip(reason="OPS_Joint3D checks for 12 remaining arguments after reading them all, "
                         "so it always takes the 'damage not implemented' branch and creates no element")
def test_joint3d():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[-0.5, 0, 0], [0.5, 0, 0], [0, -0.5, 0], [0, 0.5, 0], [0, 0, -0.5], [0, 0, 0.5]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(6)]
    ele_nodes.append(o3.node.Node(osi, 0.0, 0.0, 0.0, build=0))  # internal node must not exist in the domain
    mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0e5) for x in range(3)]
    o3.element.Joint3D(osi, ele_nodes, *mats, lrg_dsp=0)


def test_lehigh_joint2d():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
    mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0e5) for x in range(9)]
    o3.element.LehighJoint2D(osi, ele_nodes, *mats)


def test_inno3d_pn_p_joint():
    osi = o3.OpenSeesInstance(ndm=3, ndf=6)
    coords = [[0, 0, 0.5], [0.5, 0, 0], [0, 0, -0.5], [-0.5, 0, 0], [0, 0, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(5)]
    mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0e5) for x in range(32)]
    o3.element.Inno3DPnPJoint(osi, ele_nodes, mats)
