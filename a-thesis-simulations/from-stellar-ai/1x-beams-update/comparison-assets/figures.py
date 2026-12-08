from compare import *
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'figure.constrained_layout.use':True})
df=pd.read_csv(out/'metrics.csv')
def save(fig,name):
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight')
    plt.close(fig)
def data(d,q):
    x=pg.GData(str(d/('zzim-'+q+'.gkyl')))
    return x.get_grid()[0],x.get_values()
def phase(ax):
    for i,j in [(5,10),(15,20),(25,30),(35,40),(45,75)]:
        ax.axvspan(i,j,color='#d1e5df',alpha=.45,zorder=0)
    ax.axvline(47,color='.5',ls=':',lw=.8)
fig,axes=plt.subplots(2,1,figsize=(7,4.8),sharex=True)
for ax,qs in zip(axes,[['ion','elc','field'],['ion_M0','ion_M2','ion_M1','ion_M3par']]):
    phase(ax)
    for q in qs:
        v=df[df.quantity==q].sort_values('frame')
        ax.semilogy(v.frame,v.rel2.where(v.rel2>0),'.-',ms=3,lw=1,label=q.replace('ion_','ion '))
    ax.set_ylabel('Relative $L_2$ difference')
    ax.legend(ncol=len(qs),fontsize=8)
axes[-1].set_xlabel('Saved frame')
save(fig,'frames')
fig,axs=plt.subplots(2,2,figsize=(7,4.5),sharex='col')
for i,q in enumerate(['field','ion_M0']):
    for d,style,lbl in [(perm,'-','Perlmutter'),(stellar,'--','Stellar')]:
        edges,v=data(d,q+'_18')
        z=(edges[1:]+edges[:-1])/2
        vals=v[:,0]/np.sqrt(2)
        axs[0,i].plot(z,vals,style,label=lbl,lw=1.4)
        if d==perm: ref=vals
    axs[1,i].plot(z,vals-ref,color='#9b4236',lw=1)
    axs[1,i].set_xlabel('Computational $z$')
    axs[0,i].set_title(['Electrostatic potential (V)','Ion $M_0$ (stored moment)'][i])
    axs[1,i].set_title('Stellar minus Perlmutter',fontsize=9)
    for ax in axs[:,i]:
        ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,3),useOffset=False)
axs[0,0].legend(fontsize=8)
save(fig,'profiles')
fig,axs=plt.subplots(2,2,figsize=(7,4.4),sharex=True)
for i,(q,j,title) in enumerate([('ion_integrated_HamiltonianMoments',0,'Integrated ion number'),('ion_integrated_HamiltonianMoments',2,'Integrated ion Hamiltonian')]):
    t,a=data(perm,q)
    u,b=data(stellar,q)
    tx=np.interp(t,df[df.quantity=='field'].sort_values('frame').tP,np.arange(76))
    axs[0,i].plot(tx,a[:,j],label='Perlmutter')
    axs[0,i].plot(np.interp(u,df[df.quantity=='field'].sort_values('frame').tP,np.arange(76)),b[:,j],'--',label='Stellar',lw=1)
    axs[0,i].set_title(title)
    B=np.interp(t,u,b[:,j])
    axs[1,i].plot(tx,(B-a[:,j])/np.max(abs(a[:,j])),lw=.8,color='#9b4236')
    axs[1,i].set_xlabel('Frame-equivalent time')
    for ax in axs[:,i]:
        phase(ax)
        ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,3),useOffset=False)
axs[0,0].legend(fontsize=8)
axs[1,0].set_ylabel('Difference / peak')
save(fig,'histories')
fig,axs=plt.subplots(2,1,figsize=(7,4.5),sharex=True)
for ax,q,title in zip(axs,['ion_cflrate','ion_fdot_multiplier'],['Ion CFL frequency','Ion time-derivative multiplier']):
    _,a=data(perm,q+'_75')
    _,b=data(stellar,q+'_75')
    diff=(b-a).reshape(400,-1)
    amp=np.max(abs(diff),axis=1)/np.max(abs(a))
    ax.plot(np.arange(400),100*amp,lw=1,color='#8b342c')
    for cut in range(25,400,25):
        ax.axvline(cut-.5,color='#2b6881',alpha=.5,ls=':',lw=.9)
    ax.set_title(title)
    ax.set_ylabel('Peak gap (%)')
    mask=np.isin(np.arange(400)%25,[0,24])
    print(q,'interface fraction',np.sum(diff[mask]**2)/np.sum(diff**2),'off/on maxima',amp[~mask].max(),amp[mask].max(),'global rates',a.max(),b.max(),'hot rows',np.flatnonzero(amp>.01))
axs[-1].set_xlabel('Configuration cell index (zero-based)')
save(fig,'interfaces')
