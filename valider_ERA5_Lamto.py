"""QA/QC ERA5 Lamto 2002-2007. Lecture seule des archives; rapports CSV."""
import argparse
import calendar
import tempfile
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr

GROUPS = {'instant': 't2m d2m sp zust src skt lai_hv lai_lv cvh cvl'.split(),
          'accum': 'sshf ssrd fdir tp'.split()}
UNITS = dict(zip(sum(GROUPS.values(), []), ['K','K','Pa','m s**-1','m of water equivalent','K','m**2 m**-2','m**2 m**-2','(0 - 1)','(0 - 1)','J m**-2','J m**-2','J m**-2','m']))
# Seuils de depistage larges, non des criteres de suppression.
BOUNDS = {'t2m':(250,330),'d2m':(230,320),'skt':(240,350),'sp':(85000,110000),'zust':(0,5),'src':(0,0.1),'lai_hv':(0,15),'lai_lv':(0,15),'cvh':(0,1),'cvl':(0,1),'sshf':(-5e6,5e6),'ssrd':(0,5e6),'fdir':(0,5e6),'tp':(0,0.2)}

def audit(path, year, month, stats, issues):
    key=f'{year}-{month:02d}'
    expected=pd.date_range(key+'-01', periods=calendar.monthrange(year,month)[1]*24,freq='h')
    row=dict(mois=key, annee=year, heures_attendues=len(expected), heures_communes=0, heures_completes=0, statut='MANQUANT', archive=str(path), erreurs=0, alertes=0)
    def flag(level, test, detail):
        issues.append(dict(mois=key,niveau=level,controle=test,detail=str(detail)))
        row['erreurs' if level=='ERREUR' else 'alertes']+=1
    if not path.exists(): return row
    row['statut']='ERREUR'
    before=path.stat()
    data={}; times={}; good={}
    try:
        with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(path) as z:
            bad=z.testzip()
            if bad: raise ValueError('CRC invalide: '+bad)
            for group, variables in GROUPS.items():
                names=[n for n in z.namelist() if n.endswith('.nc') and f'stepType-{group}' in n]
                if len(names)!=1:
                    flag('ERREUR','structure',f'{group}: {len(names)} fichiers'); continue
                target=Path(tmp)/f'{group}.nc'
                target.write_bytes(z.read(names[0]))
                with xr.open_dataset(target) as ds:
                    t=pd.DatetimeIndex(ds.valid_time.values)
                    times[group]=t
                    missing=expected.difference(t); extra=t.difference(expected)
                    if not t.equals(expected): flag('ERREUR','temps',f'{group}: lacunes={len(missing)}, hors periode={len(extra)}, doublons={t.duplicated().sum()}, ordre={t.is_monotonic_increasing}')
                    for coord, val in [('latitude',6.25),('longitude',-5.)]:
                        x=ds[coord].values
                        if x.size!=1 or not np.allclose(x,val,atol=1e-6,rtol=0): flag('ERREUR','coordonnees',f'{group}: {coord}={x}')
                    valid=np.ones(len(t),dtype=bool)
                    for v in variables:
                        if v not in ds.data_vars:
                            flag('ERREUR','variable absente',v); valid[:]=False; continue
                        a=ds[v]
                        if set(a.dims)!={'valid_time','latitude','longitude'} or a.size!=len(t):
                            flag('ERREUR','dimensions',v); valid[:]=False; continue
                        x=np.asarray(a.transpose('valid_time','latitude','longitude').values,dtype=float).reshape(-1)
                        data[v]=pd.Series(x,index=t)
                        finite=np.isfinite(x); valid &= finite
                        unit=a.attrs.get('units','')
                        if unit!=UNITS[v]: flag('ERREUR','unite',f'{v}: {unit!r}, attendu {UNITS[v]!r}')
                        if not finite.all(): flag('ERREUR','non fini',f'{v}: {(~finite).sum()}')
                        lo,hi=BOUNDS[v]; n=int(((x<lo-1e-8)|(x>hi+1e-8)).sum())
                        if n: flag('ALERTE','plage physique',f'{v}: {n} hors [{lo},{hi}]')
                        f=x[finite]; s=dict(mois=key,variable=v,unite=unit,n=len(x),non_finis=int((~finite).sum()),hors_plage=n)
                        s.update({k:float(fn(f)) if len(f) else np.nan for k,fn in [('minimum',np.min),('maximum',np.max),('moyenne',np.mean),('ecart_type_population',np.std)]})
                        if v=='tp': s['cumul_mm']=float(f.sum()*1000) if len(f)==len(x) and t.equals(expected) and unit=='m' else np.nan
                        stats.append(s)
                    good[group]=pd.DatetimeIndex(t[valid & ~t.duplicated(keep=False)])
            if len(times)==2:
                row['heures_communes']=len(expected.intersection(times['instant']).intersection(times['accum']))
                row['heures_completes']=len(expected.intersection(good['instant']).intersection(good['accum']))
                if not times['instant'].equals(times['accum']): flag('ERREUR','alignement','axes temporels differents')
            for a,b,tol,op in [('d2m','t2m',0.1,'difference'),('fdir','ssrd',1.,'difference'),('cvh','cvl',1.000001,'somme')]:
                if a in data and b in data and data[a].index.is_unique and data[b].index.is_unique:
                    x,y=data[a].align(data[b],join='inner'); n=int(((x-y if op=='difference' else x+y)>tol).sum())
                    if n: flag('ALERTE','coherence croisee',f'{a}/{b}: {n} heures')
    except Exception as exc:
        flag('ERREUR','lecture ZIP/NetCDF',f'{type(exc).__name__}: {exc}')
    try:
        after=path.stat()
        if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):
            flag('ERREUR','archive en cours de modification','Relancer le controle apres le telechargement')
    except OSError as exc: flag('ERREUR','archive inaccessible',exc)
    row['statut']='ERREUR' if row['erreurs'] else ('ALERTE' if row['alertes'] else 'VALIDE')
    return row

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--dossier',type=Path,default=Path(__file__).resolve().parent/'ERA5_Lamto')
    p.add_argument('--sortie',type=Path,default=None)
    p.add_argument('--debut',type=int,default=2002); p.add_argument('--fin',type=int,default=2007)
    args=p.parse_args()
    if args.debut>args.fin: p.error('debut > fin')
    if not args.dossier.is_dir(): p.error(f'Dossier introuvable: {args.dossier}')
    out=args.sortie or args.dossier/'QA_QC'; out.mkdir(parents=True,exist_ok=True)
    rows=[]; stats=[]; issues=[]
    for y in range(args.debut,args.fin+1):
        for m in range(1,13):
            r=audit(args.dossier/f'Lamto_{y}_{m:02d}.zip',y,m,stats,issues); rows.append(r)
            print(f"{r['mois']} {r['statut']:9} {r['heures_completes']}/{r['heures_attendues']} heures completes")
    df=pd.DataFrame(rows)
    def summary(d):
        s={f'mois_{k.lower()}':int((d.statut==k).sum()) for k in ['MANQUANT','ERREUR','ALERTE','VALIDE']}
        s.update(mois_attendus=len(d),heures_attendues=int(d.heures_attendues.sum()),heures_communes=int(d.heures_communes.sum()),heures_completes=int(d.heures_completes.sum()),heures_validees=int(d.loc[d.statut=='VALIDE','heures_completes'].sum()))
        s['completude_pct']=100*s['heures_completes']/s['heures_attendues']; return s
    annual=pd.DataFrame([dict(annee=y,**summary(d)) for y,d in df.groupby('annee')]); total=pd.DataFrame([summary(df)])
    reports={'inventaire_mensuel':df,'statistiques_mensuelles':pd.DataFrame(stats,columns=['mois','variable','unite','n','non_finis','hors_plage','minimum','maximum','moyenne','ecart_type_population','cumul_mm']),'anomalies':pd.DataFrame(issues,columns=['mois','niveau','controle','detail']),'bilan_annuel':annual,'bilan_global':total}
    for name,table in reports.items():
        dest=out/f'{name}.csv'; temp=out/f'{name}.csv.tmp'; table.to_csv(temp,index=False,sep=';',decimal=',',encoding='utf-8-sig'); temp.replace(dest)
    print('\nBilan global:\n'+total.to_string(index=False)); print(f'\nRapports: {out}')
    return 2 if (df.statut=='ERREUR').any() else 0

if __name__=='__main__': raise SystemExit(main())
