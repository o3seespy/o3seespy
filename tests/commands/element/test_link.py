import o3seespy as o3  # for testing only
import pytest

from tests.commands.backend import needs_openseespy_3_8


def test_two_node_link():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    mats = [o3.uniaxial_material.Elastic(osi, 1000.0),
            o3.uniaxial_material.Elastic(osi, 500.0)]
    p_delta_vals = [0.5, 0.5]
    o3.element.TwoNodeLink(osi, ele_nodes=ele_nodes, mats=mats, dirs=[1, 2], p_delta_vals=p_delta_vals)


@needs_openseespy_3_8
def test_two_node_link_section():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    sec = o3.section.Elastic2D(osi, e_mod=1000.0, area=1.0, iz=1.0)
    o3.element.TwoNodeLinkSection(osi, ele_nodes=ele_nodes, sec=sec, p_delta_vals=[0.5, 0.5], mass=1.0)


def test_linear_elastic_spring():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.LinearElasticSpring(osi, ele_nodes=ele_nodes, dirs=[1, 2], stif=[[1000.0, 0.0], [0.0, 500.0]],
                                   p_delta_vals=[0.5, 0.5], damp=[[1.0, 0.0], [0.0, 1.0]])


def test_inerter():
    osi = o3.OpenSeesInstance(ndm=2, ndf=3)
    coords = [[0, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.Inerter(osi, ele_nodes=ele_nodes, dirs=[1, 2], inertance=[[10.0, 0.0], [0.0, 10.0]],
                       p_delta_vals=[0.5, 0.5], damp=[[1.0, 0.0], [0.0, 1.0]], mass=1.0)


@pytest.mark.skip(reason='openseespy blocks while creating the actuator, waiting for a TCP connection to the control system')
def test_actuator():
    # the connection to the control system is only opened when the analysis starts
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.Actuator(osi, ele_nodes=ele_nodes, ea=1000.0, ip_port=8090, rho=0.5)


@pytest.mark.skip(reason='openseespy blocks while creating the actuator, waiting for a TCP connection to the control system')
def test_corot_actuator():
    # the connection to the control system is only opened when the analysis starts
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.CorotActuator(osi, ele_nodes=ele_nodes, ea=1000.0, ip_port=8090, rho=0.5)


@pytest.mark.skip(reason='adapter opens a network connection (TCP socket server) to an experimental control system')
def test_adapter():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    stif = [[1000.0, -1000.0], [-1000.0, 1000.0]]
    o3.element.Adapter(osi, ele_nodes=ele_nodes, dofs=[[1], [1]], stif=stif, ip_port=8090)


@pytest.mark.skip(reason='genericClient opens a network connection (TCP socket client) to an experimental server')
def test_generic_client():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    o3.element.GenericClient(osi, ele_nodes=ele_nodes, dofs=[[1], [1]], ip_port=8090)


@pytest.mark.skip(reason='OPS_GenericCopy reads node tags until an integer read fails, which in openseespy also '
                         "consumes '-src', so it then reports 'expecting -src srcTag'")
def test_generic_copy():
    # the copy only references the source element, no connection is opened
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(2)]
    mat = o3.uniaxial_material.Elastic(osi, 1000.0)
    src_ele = o3.element.Truss(osi, ele_nodes=ele_nodes, big_a=1.0, mat=mat)
    o3.element.GenericCopy(osi, ele_nodes=ele_nodes, src_ele=src_ele)
