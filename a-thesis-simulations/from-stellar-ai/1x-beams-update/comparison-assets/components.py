"""Separate the physical channels of multi-component 1-D moment snapshots."""
from compare import *
with (out/'moment_components.csv').open('w') as stream:
    w=csv.writer(stream)
    w.writerow(['quantity','frame','component','rel2','relinf','absinf','p_peak'])
    for path in sorted(stellar.glob('zzim-*.gkyl')):
        m=re.fullmatch(r'zzim-(.+)_(\d+)\.gkyl',path.name)
        if not m or not ('Moments' in m[1] or 'prim_moms' in m[1]):
            continue
        a,b=[pg.GData(str(d/path.name)).get_values() for d in [perm,stellar]]
        modes=1 if m[1].startswith('ion_fdot') else 2
        assert a.ndim==2 and a.shape[-1]%modes==0
        for j in range(a.shape[-1]//modes):
            c=slice(j*modes,(j+1)*modes)
            w.writerow([m[1],int(m[2]),j,*metrics(a[:,c],b[:,c])])
