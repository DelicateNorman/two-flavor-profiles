"""Illustrative plot. Use band.py and taylor.py for certified bounds."""
import numpy as np
import matplotlib.pyplot as plt
from flint import arb,ctx
from band import read,amplitude
ctx.prec=290
p,q=read('pair.txt')
tau=np.linspace(1,2,501)
gap=[float((amplitude(p,arb(float(t)))**2-amplitude(q,arb(float(t)))**2)*10**44)for t in tau]
fig=plt.figure(figsize=(12,5.5),facecolor='white')
ink='#163350'
teal='#007467'
orange='#b53e11'
fig.text(.065,.905,'Different matter profiles, nearly identical flavor probabilities',color=ink,weight='bold',fontsize=19)
fig.text(.065,.825,'Both profiles are symmetric under reversal. Each has 80 equal cells along one baseline.',color=ink,fontsize=12)
l=fig.add_axes([.082,.225,.39,.47])
r=fig.add_axes([.59,.225,.365,.47])
for ax in (l,r):
    ax.set_facecolor('#f0f4f8')
    ax.grid(color='white',linewidth=1.2)
    for s in ax.spines.values():s.set_visible(False)
    ax.tick_params(colors=ink,length=0,pad=6)
x=np.linspace(0,1,81)
for a,c,z in [(p,teal,'V'),(q,orange,'W')]:
    y=[float(i) for i in a[::-1]+a]
    l.step(x,y+[y[-1]],where='post',color=c,lw=1.5,label=z)
l.set(xlim=(0,1),xticks=np.linspace(0,1,5))
l.legend(ncol=2,loc='upper center',fontsize=9,framealpha=1)
l.set_ylim(1.482,1.526)
l.set_title('Scaled matter potential',color=ink,loc='left',weight='bold',pad=12,fontsize=13)
l.set_xlabel('Fraction of baseline',labelpad=8,color=ink)
r.set_title(r'Signed difference  $10^{44}(P_V-P_W)$',color=ink,loc='left',weight='bold',pad=12,fontsize=13)
r.plot(tau,gap,color=teal,lw=1.7)
r.axhline(0,color=ink,linewidth=.7)
r.set(xlim=(1,2),xticks=np.linspace(1,2,5),ylim=(-2,2))
r.set_xlabel('Dimensionless inverse energy  t',labelpad=8,color=ink)
fig.text(.06,.047,'The integrated absolute profile difference exceeds 0.0035. The probability difference stays below 1.77 × 10⁻⁴⁴ in magnitude.',fontsize=11,color=ink)
fig.savefig('matter.png',dpi=175)
