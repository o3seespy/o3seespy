import o3seespy as o3  # for testing only
import pytest

def test_py_simple1():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.PySimple1(osi, soil_type=1, pult=1.0, y50=1.0, cd=1.0, c=0.0)


def test_tz_simple1():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TzSimple1(osi, soil_type=1, tult=1.0, z50=1.0, c=0.0)


def test_qz_simple1():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.QzSimple1(osi, qz_type=1, qult=1.0, z50=1.0, suction=0.0, c=0.0)


def test_py_liq1():
    osi = o3.OpenSeesInstance(ndm=2)
    # mean effective stress supplied by a time series, so no solid elements are needed
    ts = o3.time_series.Constant(osi, factor=1.0)
    o3.uniaxial_material.PyLiq1(osi, soil_type=1, pult=100.0, y50=0.01, cd=0.3, c=0.0, p_res=0.1, time_series=ts)


def test_tz_liq1():
    osi = o3.OpenSeesInstance(ndm=2)
    ts = o3.time_series.Constant(osi, factor=1.0)
    o3.uniaxial_material.TzLiq1(osi, tz_type=1, tult=10.0, z50=0.005, c=0.0, time_series=ts)


def test_qz_liq1():
    osi = o3.OpenSeesInstance(ndm=2)
    ts = o3.time_series.Constant(osi, factor=1.0)
    o3.uniaxial_material.QzLiq1(osi, qz_type=2, qult=500.0, z50=0.01, suction=0.0, c=0.0, alpha=0.3, time_series=ts)


def test_qb_sand_cpt():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.QbSandCPT(osi, qp=15000.0, d=0.762, t=0.025, d_cpt=0.0357)


def test_tz_sand_cpt():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TzSandCPT(osi, qc=10000.0, sigma=100.0, d=0.762, t=0.025, h=20.0, dz=1.0, d_cpt=0.0357,
                                   pa=100.0, delta_f=29.0)


def test_pyucla():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.PYUCLA(osi, soil_type=1, pult=100.0, y50=0.01, cd=0.3)


def test_py_simple2():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.PySimple2(osi, soil_type=1, pult=10.0, y50=0.01, cd=0.1, c=0.0)


def test_qz_simple2():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.QzSimple2(osi, qz_type=1, qult=100.0, z50=0.01, suction=0.0, c=0.0)


def test_tz_simple2():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.uniaxial_material.TzSimple2(osi, soil_type=1, tult=10.0, z50=0.01, c=0.0)
