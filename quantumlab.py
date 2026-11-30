"""Dimensionless 1D stationary quantum mechanics, hbar=m=1."""
import numpy as np
from scipy.linalg import eigh_tridiagonal

def solve(length=10., points=800, potential=None, states=4):
    if length <= 0 or points < 3 or not 1 <= states <= points:
        raise ValueError('Invalid domain or state count')
    dx=length/(points+1)
    x=np.linspace(-length/2+dx,length/2-dx,points)
    v=np.zeros_like(x) if potential is None else np.asarray(potential(x),float)
    if v.shape != x.shape or not np.isfinite(v).all():
        raise ValueError('Potential must be finite and match grid')
    e,p=eigh_tridiagonal(1/dx**2+v,np.full(points-1,-.5/dx**2),select='i',select_range=(0,states-1))
    return x,v,e,p/np.sqrt(dx)

def transmission(energy,height,width):
    """Exact rectangular barrier transmission for E>0, V>=0, a>=0."""
    E,V,a=map(float,(energy,height,width))
    if not np.isfinite([E,V,a]).all() or E<=0 or V<0 or a<0: raise ValueError('Invalid barrier parameters')
    if V==0 or a==0: return 1.
    if E==V: return 1/(1+V*a*a/2)
    if E<V:
        z=np.sqrt(2*(V-E))*a
        if z>350: return 0.
        f=np.sinh(z)**2
    else: f=np.sin(np.sqrt(2*(E-V))*a)**2
    return float(1/(1+V**2*f/(4*E*abs(E-V))))

def potential_for(name):
    return {'box':lambda x:np.zeros_like(x),'harmonic':lambda x:x*x/2,'double well':lambda x:0.08*(x*x-4)**2}[name]
