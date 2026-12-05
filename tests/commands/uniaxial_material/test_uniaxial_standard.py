import o3seespy as o3  # for testing only
import pytest


def test_elastic():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)


def test_elastic_pp():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ElasticPP(osi, e_mod=1.0, epsy_p=1.0, epsy_n=None, eps0=0.0)


def test_elastic_pp_gap():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ElasticPPGap(osi, e_mod=1.0, fy=1.0, gap=1.0, eta=0.0, damage='noDamage')


def test_ent():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ENT(osi, e_mod=1.0)



def test_parallel():
    osi = o3.OpenSeesInstance(ndm=2)
    mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None),
            o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)]
    factor_args = [1.0, 1.0]
    o3.uniaxial_material.Parallel(osi, mats=mats, factor_args=factor_args)



def test_series():
    osi = o3.OpenSeesInstance(ndm=2)
    mats = [o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None),
            o3.uniaxial_material.Elastic(osi, e_mod=1.0, eta=0.0, eneg=None)]
    o3.uniaxial_material.Series(osi, mats=mats)



def test_elastic2():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Elastic2(osi, e_mod=200000.0, eta=0.0)


def test_elastic_power_func():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ElasticPowerFunc(osi, coeffs=[1000.0, 200.0], exps=[1.0, 0.5], eta=0.0)


def test_elastic_thermal():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.ElasticThermal(osi, e_mod=200000.0, alpha=1.2e-5, soft_type='-SteelSoft', eta=0.0, eneg=None)


class _BackboneRef(object):
    """Minimal stand-in for a hystereticBackbone object (o3seespy has no wrapper for that command)"""
    def __init__(self, tag):
        self.tag = tag


def test_backbone():
    osi = o3.OpenSeesInstance(ndm=2)
    bb_tag = 1
    osi.to_process('hystereticBackbone', ['Multilinear', bb_tag, 0.002, 100.0, 0.01, 150.0, 0.05, 160.0])
    backbone = _BackboneRef(bb_tag)
    o3.uniaxial_material.Backbone(osi, backbone=backbone, multiplier=1.0)


def test_continuum():
    osi = o3.OpenSeesInstance(ndm=2)
    nd_mat = o3.nd_material.ElasticIsotropic(osi, e_mod=30.0e6, nu=0.3, rho=0.0)
    o3.uniaxial_material.Continuum(osi, nd_mat=nd_mat)


def test_multiplier():
    osi = o3.OpenSeesInstance(ndm=2)
    other_mat = o3.uniaxial_material.Elastic(osi, e_mod=1000.0)
    o3.uniaxial_material.Multiplier(osi, other_mat=other_mat, multiplier=0.8)


def test_tension_only():
    osi = o3.OpenSeesInstance(ndm=2)
    other_mat = o3.uniaxial_material.Elastic(osi, e_mod=1000.0)
    o3.uniaxial_material.TensionOnly(osi, other_mat=other_mat)


def test_penalty():
    osi = o3.OpenSeesInstance(ndm=2)
    other_mat = o3.uniaxial_material.ElasticPP(osi, e_mod=1000.0, epsy_p=0.01)
    o3.uniaxial_material.Penalty(osi, other_mat=other_mat, penalty=1.0, no_stress=True)


def test_origin_centered():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.OriginCentered(osi, f1=100.0, e1=0.002, f2=150.0, e2=0.01, f3=160.0, e3=0.05)


def test_flag_shape():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.FlagShape(osi, e_mod=100.0, fy=100.0, eh=10.0, beta=0.5)


def test_gng():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.GNG(osi, e_mod=200000.0, sig_y=300.0, p=0.005, eta=0.0)


def test_ratchet():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.Ratchet(osi, e_mod=1000.0, f_travel=0.01, f_travel_init=0.005, rat_type=1)
