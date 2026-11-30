from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from quantumlab import solve,transmission,potential_for
out=Path(__file__).parent/'examples';out.mkdir(exist_ok=True)
fig,axs=plt.subplots(1,3,figsize=(13,4),layout='constrained')
for ax,name in zip(axs[:2],['harmonic','double well']):
    x,v,e,p=solve(potential=potential_for(name))
    ax.plot(x,v,label='Potential',color='black');ax.set_ylim(0,max(e)+1.5)
    for i,en in enumerate(e): ax.plot(x,en+0.7*p[:,i],label=f'E{i}={en:.3f}');ax.axhline(en,alpha=.2)
    ax.set(title=name.title(),xlabel='Position (scaled)',ylabel='Energy (scaled)');ax.legend(fontsize=8)
E=np.linspace(.05,5,300)
for a in [.5,1,2]: axs[2].plot(E,[transmission(t,2,a) for t in E],label=f'Width {a}')
axs[2].axvline(2,ls='--',color='gray');axs[2].set(title='Rectangular barrier',xlabel='Incident energy',ylabel='Transmission');axs[2].legend()
fig.savefig(out/'benchmark.png',dpi=180)
x,v,e,p=solve(potential=potential_for('harmonic')); exact=np.arange(4)+.5
np.savetxt(out/'harmonic.csv',np.c_[np.arange(4),e,exact,abs(e-exact)],delimiter=',',header='state,numerical,exact,absolute_error',comments='')
print(e,abs(e-exact))
