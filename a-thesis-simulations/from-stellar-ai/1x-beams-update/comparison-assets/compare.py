"""Run with the pgkyl Python environment. Input paths are relative to this file."""
from pathlib import Path
import csv
import re
import numpy as np
import postgkyl as pg

out = Path(__file__).resolve().parent
stellar = out.parent
perm = stellar.parents[1] / "1x-beams"

def names(d):
    return {p.name for p in d.glob('*.gkyl')}

def ratio(num, den):
    return num/den if den else (0 if num == 0 else np.inf)

def metrics(a,b):
    # Scale before squaring to preserve small coefficients.
    scale=max(np.max(np.abs(a)),np.max(np.abs(b)))
    if scale == 0:
        return 0.,0.,0.,0.
    delta=(b-a)/scale
    p=a/scale
    absmax=np.max(np.abs(delta))*scale
    return ratio(np.linalg.norm(delta.ravel()),np.linalg.norm(p.ravel())), ratio(absmax,np.max(np.abs(a))),absmax,np.max(np.abs(a))

def main():
    p,s=names(perm),names(stellar)
    (out/'unpaired.txt').write_text('\n'.join(sorted('P '+i for i in p-s)+sorted('S '+i for i in s-p))+'\n')
    with (out/'metrics.csv').open('w',buffering=1) as stream:
        w=csv.writer(stream)
        w.writerow('quantity frame channel tP tS n rel2 relinf absinf p_peak max_time_offset nonfinite_P nonfinite_S'.split())
        for name in sorted(p&s):
            stem=name[5:-5]
            m=re.fullmatch(r'(.+)_(\d+)',stem)
            q,frame=(m[1],int(m[2])) if m else (stem,-1)
            x,y=[pg.GData(str(d/name)) for d in (perm,stellar)]
            a,b=x.get_values(),y.get_values()
            for k in ['basis_type','poly_order','num_comps','value_form']:
                assert x.ctx.get(k)==y.ctx.get(k),(name,k)
            if q=='dt' or 'integrated' in q or q.startswith('field_energy'):
                t,u=x.get_grid()[0],y.get_grid()[0]
                assert np.all(np.diff(t)>0) and np.all(np.diff(u)>0),(name,t,u)
                # Compare at Perlmutter sample times inside common support.
                keep=(t>=u[0])&(t<=u[-1])
                for j in range(a.shape[1]):
                    A=a[keep,j]
                    B=np.interp(t[keep],u,b[:,j])
                    w.writerow([q,-1,j,t[keep][0],t[keep][-1],len(A),*metrics(A,B),max(abs(t-u)) if len(t)==len(u) else np.nan, sum(~np.isfinite(A)),sum(~np.isfinite(B))])
            else:
                assert a.shape==b.shape and all(np.array_equal(i,j) for i,j in zip(x.get_grid(),y.get_grid())),name
                if m:
                    assert x.ctx['frame']==y.ctx['frame']==frame,name
                w.writerow([q,frame,-1,x.ctx.get('time'),y.ctx.get('time'),a.size,*metrics(a,b),abs(x.ctx.get('time',0)-y.ctx.get('time',0)),np.sum(~np.isfinite(a)),np.sum(~np.isfinite(b))])
if __name__=='__main__':
    main()
