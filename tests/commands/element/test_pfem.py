from types import SimpleNamespace

import o3seespy as o3  # for testing only
import pytest


@pytest.mark.skip(reason='segfaults in openseespy when created outside a PFEM model (pressureConstraint/PFEM mesh)')
def test_pfem_element_bubble():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
    for node in ele_nodes:  # each fluid node needs a pressure node
        osi.to_process('pressureConstraint', [node.tag, node.tag + 100])
    o3.element.PFEMElementBubble(osi, ele_nodes, rho=1000.0, mu=1.0e-3, b1=0.0, b2=-9.81, thickness=1.0, kappa=2.15e9)


@pytest.mark.skip(reason='segfaults in openseespy when created outside a PFEM model (pressureConstraint/PFEM mesh)')
def test_pfem_element_compressible():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    coords = [[0, 0], [1, 0], [0, 1]]
    ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
    for node in ele_nodes:  # each fluid node needs a pressure node
        osi.to_process('pressureConstraint', [node.tag, node.tag + 100])
    ele_nodes.append(SimpleNamespace(tag=200))  # tag of the bubble node, which the element creates itself
    o3.element.PFEMElementCompressible(osi, ele_nodes, rho=1000.0, mu=1.0e-3, b1=0.0, b2=-9.81, thickness=1.0,
                                       kappa=2.15e9)
