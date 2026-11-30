import numpy as np
import pytest
from quantumlab import solve,transmission,potential_for

def test_box():
    x,v,e,p=solve(); assert np.allclose(e,np.arange(1,5)**2*np.pi**2/200,rtol=1e-4)
def test_harmonic():
    x,v,e,p=solve(potential=potential_for('harmonic')); assert np.allclose(e,np.arange(4)+.5,atol=.001)
def test_orthogonality():
    x,v,e,p=solve(); assert np.allclose(p.T@p*(x[1]-x[0]),np.eye(4),atol=1e-10)
def test_barrier():
    assert transmission(1,2,2)<transmission(1,2,1)<1
    assert transmission(1,0,2)==1
    assert transmission(2,2,1)==pytest.approx(.5)
def test_continuity():
    assert transmission(2-1e-7,2,1)==pytest.approx(transmission(2+1e-7,2,1),abs=1e-6)
def test_invalid():
    with pytest.raises(ValueError): solve(points=2)
    with pytest.raises(ValueError): transmission(0,2,1)
