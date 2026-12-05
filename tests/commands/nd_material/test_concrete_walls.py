import sys

import o3seespy as o3  # for testing only
import pytest

pytestmark = pytest.mark.skipif(
    sys.platform == 'win32',
    reason='PlaneStressUserMaterial corrupts the heap in the Windows OpenSees build and crashes Python')


def test_plane_stress_user_material():
    osi = o3.OpenSeesInstance(ndm=2)
    o3.nd_material.PlaneStressUserMaterial(osi, nstatevs=1, nprops=1, fc=1.0, ft=1.0, fcu=1.0, epsc0=1.0, epscu=1.0, epstu=1.0, stc=1.0)


def test_plate_from_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2)
    mat = o3.nd_material.ElasticIsotropic(osi, e_mod=1.0, nu=1.0, rho=0.0)
    o3.nd_material.PlateFromPlaneStress(osi, pre_def_mat=mat, outof_plane_modulus=1.0)


def test_plate_rebar():
    osi = o3.OpenSeesInstance(ndm=2)
    mat = o3.uniaxial_material.Elastic(osi, 1.0)
    o3.nd_material.PlateRebar(osi, pre_def_mat=mat, sita=1.0)



def test_concrete_mcft_nonlinear5():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.ConcreteMcftNonlinear5(osi, fcu=-30.0, ecu=-0.002, ec=30000.0, fcr=2.0, esv=200000.0, fyv=400.0, alpha_v=1.5708, ro_v=0.01)


def test_concrete_mcft_nonlinear7():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.ConcreteMcftNonlinear7(osi, fcu=-30.0, ecu=-0.002, ec=30000.0, fcr=2.0, esv=200000.0, fyv=400.0, alpha_v=1.5708, ro_v=0.01)


def test_concrete_s():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.ConcreteS(osi, e_mod=30000.0, nu=0.2, fc=30.0, ft=3.0, es=200000.0)


def test_orthotropic_ra_concrete():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    conc = o3.uniaxial_material.Concrete02(osi, fpc=-30.0, epsc0=-0.002, fpcu=-6.0, eps_u=-0.006, lamb=0.1, ft=3.0, ets=3000.0)
    o3.nd_material.OrthotropicRAConcrete(osi, conc=conc, ecr=0.00008, ec=-0.002, rho=0.0, damage_cte1=0.14, damage_cte2=0.6)


def test_smeared_steel_double_layer():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    s1 = o3.uniaxial_material.Steel01(osi, fy=400.0, e0=200000.0, b=0.01)
    s2 = o3.uniaxial_material.Steel01(osi, fy=400.0, e0=200000.0, b=0.01)
    o3.nd_material.SmearedSteelDoubleLayer(osi, s1=s1, s2=s2, ratio_steel_layer1=0.01, ratio_steel_layer2=0.01, orientation_embedded_steel=0.0)


def test_material_cmm():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    o3.nd_material.MaterialCMM(osi, layer=1, mat_pars=[0.1 * (i + 1) for i in range(71)])


def test_fa_four_steel_pc_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
    t2 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.FAFourSteelPCPlaneStress(osi, rho=2.4e-9, t1=t1, t2=t2, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, pstrain1=0.005, pstrain2=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)


def test_fa_four_steel_rc_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s3 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s4 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.FAFourSteelRCPlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, s3=s3, s4=s4, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)


def test_fa_prestressed_concrete_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.01, epsp=0.005)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.FAPrestressedConcretePlaneStress(osi, rho=2.4e-9, t1=t1, s1=s1, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, pstrain=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)


def test_fa_reinforce_concrete_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
    s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.FAReinforceConcretePlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)


def test_prestressed_concrete_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.01, epsp=0.005)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.PrestressedConcretePlaneStress(osi, rho=2.4e-9, t1=t1, s1=s1, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, pstrain=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)


def test_ra_four_steel_pc_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    t1 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
    t2 = o3.uniaxial_material.TendonL01(osi, fpy=1600.0, e_ps=195000.0, fpu=1860.0, rou=0.005, epsp=0.005)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.RAFourSteelPCPlaneStress(osi, rho=2.4e-9, t1=t1, t2=t2, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, pstrain1=0.005, pstrain2=0.005, fpc=30.0, fy1=400.0, fy2=400.0, e0=200000.0, epsc0=-0.002)


def test_ra_four_steel_rc_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s3 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    s4 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.005)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.RAFourSteelRCPlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, s3=s3, s4=s4, c1=c1, c2=c2, angle1=90.0, angle2=0.0, angle3=45.0, angle4=-45.0, rou1=0.005, rou2=0.005, rou3=0.005, rou4=0.005, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)


def test_reinforce_concrete_plane_stress():
    osi = o3.OpenSeesInstance(ndm=2, ndf=2)
    s1 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
    s2 = o3.uniaxial_material.SteelZ01(osi, fy=400.0, e0=200000.0, fpc=30.0, rou=0.01)
    c1 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    c2 = o3.uniaxial_material.ConcreteL01(osi, fpc=-30.0, epsc0=-0.002)
    o3.nd_material.ReinforceConcretePlaneStress(osi, rho=2.4e-9, s1=s1, s2=s2, c1=c1, c2=c2, angle1=90.0, angle2=0.0, rou1=0.01, rou2=0.01, fpc=30.0, fy=400.0, e0=200000.0, epsc0=-0.002)
