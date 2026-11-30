import numpy as np
from advanced import convergence,observables,evolve,double_well,dense_reference
from quantumlab import solve,potential_for

def test_second_order():
    r=convergence(); order=np.log(r[-2,2]/r[-1,2])/np.log(r[-2,1]/r[-1,1]); assert 1.98<order<2.02

def test_dense_agreement():
    assert np.allclose(dense_reference(),solve(points=100)[2],atol=1e-10)

def test_ground_observables():
    x,v,e,p=solve(12,600,potential_for('harmonic')); a=observables(x,p[:,0],v)
    assert abs(a['x'])<1e-8 and abs(a['p'])<1e-8 and abs(a['uncertainty']-.5)<1e-4 and abs(a['energy']-e[0])<1e-9

def test_evolution_conservation():
    x,v,e,p=solve(12,300,potential_for('harmonic')); t,s=evolve(x,v,p[:,0]+p[:,1]); dx=x[1]-x[0]
    assert np.max(abs(dx*np.sum(abs(s)**2,axis=1)-1))<1e-10
    assert max(abs(observables(x,z,v)['energy']-observables(x,s[0],v)['energy']) for z in s)<1e-9

def test_stationary_density():
    x,v,e,p=solve(points=200); t,s=evolve(x,v,p[:,0],steps=50); assert np.max(abs(abs(s[-1])**2-abs(s[0])**2))<1e-10

def test_well_splitting():
    assert 0<double_well(half_distance=2.5)[2][1]-double_well(half_distance=2.5)[2][0]<double_well(half_distance=2)[2][1]-double_well(half_distance=2)[2][0]

def test_packet_motion():
    x,v,e,p=solve(16,600,potential_for('harmonic')); initial=np.exp(-.5*(x-2)**2); t,s=evolve(x,v,initial,dt=.005,steps=200,stride=200)
    assert abs(observables(x,s[-1],v)['x']-2*np.cos(1))<.005
