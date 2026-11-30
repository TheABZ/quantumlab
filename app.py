import streamlit as st
import matplotlib.pyplot as plt
import numpy as np
from quantumlab import solve,potential_for,transmission
st.title('QuantumLab | 1D quantum mechanics')
name=st.selectbox('Potential',['box','harmonic','double well'])
length=st.slider('Domain length',6.,20.,10.)
x,v,e,p=solve(length=length,potential=potential_for(name))
fig,ax=plt.subplots();ax.plot(x,v,color='black');ax.set_ylim(min(v)-.2,max(e)+1.5)
for i,en in enumerate(e): ax.plot(x,en+.7*p[:,i],label=f'E{i}={en:.4f}')
ax.legend();st.pyplot(fig);plt.close(fig)
st.write('Wavefunctions are offset by energy and scaled for display.')
V=st.slider('Barrier height',.1,5.,2.);a=st.slider('Barrier width',.1,4.,1.)
E=np.linspace(.01,8,300);fig,ax=plt.subplots();ax.plot(E,[transmission(t,V,a) for t in E]);ax.set(xlabel='Energy',ylabel='Transmission',ylim=(0,1.05));st.pyplot(fig);plt.close(fig)
