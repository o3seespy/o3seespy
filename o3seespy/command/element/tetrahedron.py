from o3seespy.command.element.base_element import ElementBase


class FourNodeTetrahedron(ElementBase):
    """
    The FourNodeTetrahedron Element Class
    
    This command is used to construct a standard four-node tetrahedron element objec with one-point Gauss integration.


       
    """
    op_type = 'FourNodeTetrahedron'

    def __init__(self, osi, ele_nodes, mat, b1, b2, b3):
        """
        Initial method for FourNodeTetrahedron

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of four element nodes
        mat: obj
            Object of ndmaterial
        b1: float
            Body forces in global x,y,z directions
        b2: float
            Body forces in global x,y,z directions
        b3: float
            Body forces in global x,y,z directions

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=2)
        >>> coords = [[0, 0], [1, 0], [1, 1], [0, 1]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(4)]
        >>> mat = o3.nd_material.ElasticIsotropic(osi, 1, 0.45)
        >>> o3.element.FourNodeTetrahedron(osi, ele_nodes=ele_nodes, mat=mat, b1=1.0, b2=1.0, b3=1.0)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat = mat
        self.b1 = float(b1)
        self.b2 = float(b2)
        self.b3 = float(b3)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat.tag, self.b1, self.b2, self.b3]
        self.to_process(osi)


class TenNodeTetrahedron(ElementBase):
    """
    The TenNodeTetrahedron Element Class

    This command is used to construct a ten-node quadratic tetrahedron element object. The mid-side node numbering
    follows the Gmsh convention (node 9 on edge 3-4 and node 10 on edge 2-4).

    """
    op_type = 'TenNodeTetrahedron'

    def __init__(self, osi, ele_nodes, mat, b1=0.0, b2=0.0, b3=0.0, do_init_disp=None):
        """
        Initial method for TenNodeTetrahedron

        Parameters
        ----------
        osi: o3seespy.OpenSeesInstance
        ele_nodes: list
            A list of ten element nodes: four corner nodes followed by six mid-edge nodes (5: 1-2, 6: 2-3, 7:
            3-1, 8: 1-4, 9: 3-4, 10: 2-4)
        mat: obj
            Object of ndmaterial
        b1: float, optional
            Body force in global x direction (default=0.0)
        b2: float, optional
            Body force in global y direction (default=0.0)
        b3: float, optional
            Body force in global z direction (default=0.0)
        do_init_disp: int, optional
            If given, the flag is sent with ``-doInitDisp`` (non-zero: use initial displacement)

        Examples
        --------
        >>> import o3seespy as o3
        >>> osi = o3.OpenSeesInstance(ndm=3, ndf=3)
        >>> mat = o3.nd_material.ElasticIsotropic(osi, 3.0e7, 0.3)
        >>> coords = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0.5, 0, 0], [0.5, 0.5, 0], [0, 0.5, 0], [0, 0, 0.5], [0, 0.5, 0.5], [0.5, 0, 0.5]]
        >>> ele_nodes = [o3.node.Node(osi, *coords[x]) for x in range(len(coords))]
        >>> o3.element.TenNodeTetrahedron(osi, ele_nodes=ele_nodes, mat=mat)
        """
        self.osi = osi
        self.ele_node_tags = [x.tag for x in ele_nodes]
        self.ele_nodes = ele_nodes
        self.mat = mat
        self.b1 = float(b1)
        self.b2 = float(b2)
        self.b3 = float(b3)
        self.do_init_disp = None if do_init_disp is None else int(do_init_disp)
        osi.n_ele += 1
        self._tag = osi.n_ele
        self._parameters = [self.op_type, self._tag, *self.ele_node_tags, self.mat.tag, self.b1, self.b2, self.b3]
        if self.do_init_disp is not None:
            self._parameters += ['-doInitDisp', self.do_init_disp]
        self.to_process(osi)
