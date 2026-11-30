from pathlib import Path
import csv,json,time,platform
import numpy as np
import scipy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from quantumlab import solve,potential_for
from advanced import convergence,observables,evolve,double_well,dense_reference
out=Path(__file__).parent/'examples'; out.mkdir(exist_ok=True)
r=convergence(); order=np.polyfit(np.log(r[:,1]),np.log(r[:,2]),1)[0]
x,v,e,p=solve(16,600,potential_for('harmonic')); t,s=evolve(x,v,np.exp(-.5*(x-2)**2),dt=.005,steps=1200,stride=10)
a=[observables(x,z,v) for z in s]; xx=np.array([z['x'] for z in a]); norm=np.array([z['norm'] for z in a]); en=np.array([z['energy'] for z in a]); ds=np.array([1.5,1.75,2,2.25,2.5]); gaps=np.array([np.diff(double_well(half_distance=d)[2][:2])[0] for d in ds]);
np.savetxt(out/'convergence.csv',r,delimiter=',',header='points,dx,max_abs_error,max_relative_error_percent',comments=''); np.savetxt(out/'dynamics.csv',np.column_stack([t,xx,2*np.cos(t),norm,en]),delimiter=',',header='time,mean_x,analytic_x,norm,energy',comments=''); np.savetxt(out/'splitting.csv',np.column_stack([ds,gaps]),delimiter=',',header='half_distance,gap',comments='')
timings=[]
for n in (100,200,400):
    row=[n]
    for fn in (lambda:solve(points=n)[2],lambda:dense_reference(points=n)):
        vals=[]
        for _ in range(3):
            start=time.perf_counter(); fn(); vals.append(time.perf_counter()-start)
        row.append(float(np.median(vals)))
    timings.append(row)
np.savetxt(out/'timings.csv',timings,delimiter=',',header='points,tridiagonal_seconds,dense_seconds',comments='')
metrics=dict(order=float(order),error_800=float(r[-1,2]),relative_error_percent_800=float(r[-1,3]),norm_drift=float(max(abs(norm-1))),energy_drift=float(max(abs(en-en[0]))),position_max_error=float(max(abs(xx-2*np.cos(t)))),gap_at_2=float(gaps[2]),gap_at_2_5=float(gaps[-1]),ground_state=observables(x,p[:,0],v),dense_agreement=float(max(abs(dense_reference()-solve(points=100)[2]))),python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__)
(out/'metrics_v2.json').write_text(json.dumps(metrics,indent=2)); print(json.dumps(metrics,indent=2))
fig,axs=plt.subplots(2,2,figsize=(11,8),layout='constrained'); ax=axs[0,0]; ax.loglog(r[:,1],r[:,2],'o-',label='Numerical'); ax.loglog(r[:,1],r[0,2]*(r[:,1]/r[0,1])**2,'--',label='Second order'); ax.set(xlabel='Grid spacing',ylabel='Maximum absolute energy error',title='A | Box convergence'); ax.legend(); ax=axs[0,1]; ax.semilogy(ds,gaps,'o-'); ax.set(xlabel='Well half-separation',ylabel='E1 − E0',title='B | Double-well splitting'); ax=axs[1,0]; ax.plot(t,xx,label='Numerical'); ax.plot(t,2*np.cos(t),'--',label='Exact'); ax.set(xlabel='Time',ylabel='Mean position',title='C | Harmonic packet dynamics'); ax.legend(); ax=axs[1,1]; im=ax.pcolormesh(x,t,abs(s)**2,shading='auto'); ax.set(xlabel='Position',ylabel='Time',title='D | Probability density'); fig.colorbar(im,ax=ax,label='Density'); fig.suptitle('QuantumLab v2 | Dimensionless numerical benchmarks'); fig.savefig(out/'benchmark_v2.png',dpi=200); plt.close(fig)
