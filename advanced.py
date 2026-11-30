"""Scaled units hbar=m=1; finite Dirichlet grid, no external data."""
import numpy as np
from scipy.linalg import solve_banded, eigh
from quantumlab import solve, potential_for

def convergence(length=10, grids=(50,100,200,400,800), states=4):
    exact=np.arange(1,states+1)**2*np.pi**2/(2*length**2)
    rows=[]
    for n in grids:
        x,v,e,p=solve(length,n,states=states)
        rows.append((n,length/(n+1),np.max(abs(e-exact)),np.max(abs((e-exact)/exact))*100))
    return np.array(rows)

def observables(x, psi, v):
    dx=x[1]-x[0]; psi=np.asarray(psi,complex); norm=dx*np.vdot(psi,psi).real
    if not np.isfinite(norm) or norm<=0: raise ValueError('Invalid wavefunction')
    p=psi/np.sqrt(norm); pad=np.pad(p,1)
    dp=(pad[2:]-pad[:-2])/(2*dx); lap=(pad[2:]-2*p+pad[:-2])/dx**2
    avg=lambda a: float((dx*np.vdot(p,a)).real)
    mx=avg(x*p); mp=avg(-1j*dp); p2=avg(-lap)
    sx=np.sqrt(max(0,avg(x*x*p)-mx*mx)); sp=np.sqrt(max(0,p2-mp*mp))
    return dict(norm=norm,x=mx,p=mp,energy=avg(-.5*lap+v*p),sigma_x=sx,sigma_p=sp,uncertainty=sx*sp)

def evolve(x,v,psi,dt=0.01,steps=400,stride=10):
    """Crank-Nicolson propagation of the same discrete Hamiltonian."""
    x=np.asarray(x); v=np.asarray(v); p=np.asarray(psi,complex).copy()
    if dt<=0 or steps<1 or stride<1 or len(x)<3 or v.shape!=x.shape or p.shape!=x.shape: raise ValueError('Invalid evolution inputs')
    dx=x[1]-x[0]
    if dx<=0 or not np.allclose(np.diff(x),dx) or not np.isfinite(v).all(): raise ValueError('Invalid grid or potential')
    norm=dx*np.vdot(p,p).real
    if norm<=0 or not np.isfinite(norm): raise ValueError('Invalid state')
    p/=np.sqrt(norm); d=1/dx**2+v; off=-.5/dx**2
    a=np.zeros((3,len(x)),complex); a[1]=1+ .5j*dt*d; a[0,1:]=a[2,:-1]=.5j*dt*off
    times=[0.]; states=[p.copy()]
    for j in range(1,steps+1):
        rhs=(1-.5j*dt*d)*p; rhs[1:]-=.5j*dt*off*p[:-1]; rhs[:-1]-=.5j*dt*off*p[1:]
        p=solve_banded((1,1),a,rhs)
        if j%stride==0 or j==steps: times.append(j*dt); states.append(p.copy())
    return np.array(times),np.array(states)

def double_well(length=14,points=800,half_distance=2.,strength=.08):
    if half_distance<=0 or strength<=0: raise ValueError('Positive well parameters required')
    return solve(length,points,lambda x:strength*(x*x-half_distance**2)**2,4)

def dense_reference(length=10,points=100,states=4):
    dx=length/(points+1); d=np.full(points,1/dx**2); o=np.full(points-1,-.5/dx**2)
    return eigh(np.diag(d)+np.diag(o,1)+np.diag(o,-1),subset_by_index=(0,states-1),eigvals_only=True)
