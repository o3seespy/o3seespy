from o3seespy.command.element.base_element import ElementBase


class PFEMElementBubble(ElementBase):
    """
    The PFEMElementBubble Element Class

    Create a PFEM Bubble element, which is a fluid element for FSI analysis. Every node needs a pressure constraint
    (``pressureConstraint``) that creates its pressure node.
    """
    op_type = 'PFEMElementBubble'

    def __init__(self, osi, ele_nodes, rho, mu, b1, b2, b3=None, thickness=None, kappa=None):
        """
        Initial method for PFEMElementBubble

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of three (2d) or four (3d) element nodes
        rho: float
            Fluid density
        mu: float
            Fluid viscosity
        b1: float
            Body body acceleration in x direction
        b2: float
            Body body acceleration in y direction
        b3: float, optional
            Body body acceleration in z direction (required for 3d, not used for 2d)
        thickness: float, optional
            Element thickness (2d only, OpenSees default is 1.0)
        kappa: float, optional
            Fluid bulk modulus (OpenSees default is -1)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
        >>> for node in ele_nodes:  # each node needs a pressure node
        >>>     osi.to_process('pressureConstraint', [node.tag, node.tag + 100])
        >>> o3.element.PFEMElementBubble(osi, ele_nodes, rho=1000.0, mu=1.0e-3, b1=0.0, b2=-9.81, thickness=1.0, kappa=2.15e9)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.rho = float(rho)
        self.mu = float(mu)
        self.b1 = float(b1)
        self.b2 = float(b2)
        self.b3 = None if b3 is None else float(b3)
        self.thickness = None if thickness is None else float(thickness)
        self.kappa = None if kappa is None else float(kappa)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.rho, self.mu, self.b1, self.b2]
        if osi.ndm == 3:
            # OpenSees 3d reads: rho, mu, b1, b2, b3, (kappa)
            if self.b3 is None:
                raise ValueError('b3 is required when ndm=3')
            self._parameters += [self.b3]
        elif self.thickness is not None or self.kappa is not None:
            # OpenSees 2d reads: rho, mu, b1, b2, (thickness, kappa)
            self._parameters += [1.0 if self.thickness is None else self.thickness]
        if self.kappa is not None:
            self._parameters += [self.kappa]
        self.to_process(osi)


class PFEMElementCompressible(ElementBase):
    """
    The PFEMElementCompressible Element Class
    
    Create a PFEM compressible element, which is a fluid element for FSI analysis. Each of the three fluid nodes
    needs a pressure constraint (``pressureConstraint``) that creates its pressure node.
    """
    op_type = 'PFEMElementCompressible'

    def __init__(self, osi, ele_nodes, rho, mu, b1, b2, thickness, kappa):
        """
        Initial method for PFEMElementCompressible

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of four element nodes: the three fluid nodes and the last one is the tag of the middle (bubble)
            node, which the element creates itself, so it must not be the tag of an existing node
        rho: float
            Fluid density
        mu: float
            Fluid viscosity
        b1: float
            Body body acceleration in x direction
        b2: float
            Body body acceleration in y direction
        thickness: float
            Element thickness 
        kappa: float
            Fluid bulk modulus 

        Examples
        --------
        >>> import o3seespy as o3
        >>> from types import SimpleNamespace
        >>> osi = o3.OpenSeesInstance(ndm=2, ndf=2)
        >>> coords = [[0, 0], [1, 0], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(3)]
        >>> for node in ele_nodes:  # each node needs a pressure node
        >>>     osi.to_process('pressureConstraint', [node.tag, node.tag + 100])
        >>> ele_nodes.append(SimpleNamespace(tag=200))  # tag of the bubble node created by the element
        >>> o3.element.PFEMElementCompressible(osi, ele_nodes, rho=1000.0, mu=1.0e-3, b1=0.0, b2=-9.81, thickness=1.0, kappa=2.15e9)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.rho = float(rho)
        self.mu = float(mu)
        self.b1 = float(b1)
        self.b2 = float(b2)
        self.thickness = float(thickness)
        self.kappa = float(kappa)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.rho, self.mu, self.b1, self.b2, self.thickness, self.kappa]
        self.to_process(osi)
