from pathlib import Path
import pandas as pd
out=Path(__file__).resolve().parent
df=pd.read_csv(out/'metrics.csv')
def fmt(v):
    return f'{v:.2e}' if v<0.01 else f'{v:.3f}'
def row(*values):
    return ' & '.join(map(str,values))+r'\\'+'\n'
state=''
for q,label in [('ion','Ion distribution'),('elc','Electron distribution'),('field','Potential'),('ion_M0','Ion density'),('ion_M1','Ion first moment'),('ion_M2','Ion second moment'),('ion_M3perp','Ion perpendicular third moment')]:
    a=df[df.quantity==q].set_index('frame')
    state+=row(label,fmt(a.rel2[0]),fmt(a.rel2.max()),a.rel2.idxmax(),fmt(a.rel2[75]),fmt(a.relinf[75]))
(out/'state-rows.tex').write_text(state+r'\bottomrule')
hist=''
for q,j,label in [('ion_integrated_HamiltonianMoments',0,'Ion number'),('ion_integrated_HamiltonianMoments',1,'Ion parallel momentum'),('ion_integrated_HamiltonianMoments',2,'Ion Hamiltonian'),('elc_integrated_M0M1M2parM2perp',1,'Electron first moment'),('field_energy',0,'Field energy'),('field_energy_dot',0,'Field energy derivative'),('dt',0,'Sampled time step')]:
    a=df[(df.quantity==q)&(df.channel==j)].iloc[0]
    hist+=row(label,a.n,fmt(a.rel2),fmt(a.relinf))
(out/'history-rows.tex').write_text(hist+r'\bottomrule')
