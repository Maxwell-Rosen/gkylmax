from compare import *
writer=csv.writer((out/'interface_metrics.csv').open('w'))
writer.writerow(['frame','quantity','peak_fraction','interior_peak_fraction','interface_squared_fraction','cells_above_1pct','ion_squared_fraction_in_cells','max_ion_mode_fraction_in_cells','max_index_z_v_mu'])
for frame in [0,1,5,10,15,17,18,45,47,48,50,75]:
    f=pg.GData(str(perm/f'zzim-ion_{frame}.gkyl')).get_values()
    f2=np.sum(f**2,axis=-1)
    for q in ['ion_cflrate','ion_fdot_multiplier']:
        a,b=[pg.GData(str(d/f'zzim-{q}_{frame}.gkyl')).get_values()[...,0] for d in [perm,stellar]]
        diff=abs(b-a)
        interface=np.isin(np.arange(400)%25,[0,24])
        selected=diff>.01*np.max(abs(a))
        peak=np.max(abs(a))
        writer.writerow([frame,q,ratio(diff.max(),peak),ratio(diff[~interface].max(),peak),ratio(np.sum(diff[interface]**2),np.sum(diff**2)),selected.sum(),np.sum(f2[selected])/np.sum(f2),abs(f[selected]).max()/abs(f).max() if selected.any() else 0,tuple(map(int,np.unravel_index(diff.argmax(),diff.shape)))])
