import copy
from types import SimpleNamespace
import pytest
from openmm import System, NonbondedForce, unit
from scientific.membrane import compare_nonbonded, topology_scope

def system():
    s=System(); n=NonbondedForce()
    for mass,q in [(14.01,.25),(12.01,-.2),(1.008,.1)]:
        s.addParticle(mass); n.addParticle(q,.3,.2)
    n.addException(0,1,-.01,.28,.1); n.addException(0,2,0,1,0)
    s.addForce(n); return s

def test_same_parameters():
    assert compare_nonbonded(system(),system())['passed']

@pytest.mark.parametrize('change', ['mass','charge','sigma','epsilon','pair_charge','pair_epsilon','extra_exception'])
def test_reject_changed_parameters(change):
    a,b=system(),system(); n=b.getForce(0)
    if change=='mass': b.setParticleMass(0,14.00672)
    elif change in ('charge','sigma','epsilon'):
        q,s,e=n.getParticleParameters(0)
        n.setParticleParameters(0,q+.01*unit.elementary_charge if change=='charge' else q,s+.01*unit.nanometer if change=='sigma' else s,e+.01*unit.kilojoule_per_mole if change=='epsilon' else e)
    elif change=='extra_exception': n.addException(1,2,0,.5,0)
    else:
        i,j,q,s,e=n.getExceptionParameters(0)
        n.setExceptionParameters(0,i,j,q+.01*unit.elementary_charge**2 if change=='pair_charge' else q,s,e+.01*unit.kilojoule_per_mole if change=='pair_epsilon' else e)
    assert not compare_nonbonded(a,b)['passed']

def test_zero_lj_exception_sigma_is_inapplicable():
    a,b=system(),system();b.getForce(0).setExceptionParameters(1,0,2,0,.5,0)
    assert compare_nonbonded(a,b)['passed']

def test_reject_offsets():
    a,b=system(),system();n=b.getForce(0);n.addGlobalParameter('lambda',0);n.addParticleParameterOffset('lambda',0,1,0,0)
    assert not compare_nonbonded(a,b)['passed']

@pytest.mark.parametrize('text,passes', [
    ('[ defaults ]\n1 2 no 1 .833333333\n[ moleculetype ]\nP 3\n[ pairs ]\n1 2 1 .3 .1\n',True),
    ('[ defaults ]\n1 2 no .5 .833333333\n',False),
    ('[ defaults ]\n1 2 no 1 .833333333\n[ pairs ]\n1 2 1\n',False),
    ('#include "external.itp"\n',False),
    ('[ defaults ]\n1 2 no 1 .833333333\n[ nonbond_params ]\n',False),
    ('[ defaults ]\n1 2 no nan .833333333\n',False),
    ('[ defaults ]\n1 2 no 1 .833333333\n[ moleculetype ]\nP 3\n[ pairs ]\n1 2 1 .3 .1\n2 1 1 .3 .1\n',False),
    ('[ defaults ]\n1 2 no 1 .833333333\n[ moleculetype ]\nP 3\n[ pairs ]\n1 1 1 .3 .1\n',False),
])
def test_scope(tmp_path,text,passes):
    path=tmp_path/'test.top';path.write_text(text)
    assert topology_scope(path,SimpleNamespace(atoms=[],unknown_functional=False))['passed']==passes
