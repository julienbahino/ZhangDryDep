import sys,json,hashlib
from pathlib import Path
import numpy as np,pandas as pd
from run import load
from beta import simulate,legacy
from ammonia import exchange
from core import deposition,mosaic
root=Path(__file__).resolve().parent
# Only the requested year; loader retains original archive conventions.
d,p,manifest=load(sys.argv[1],6.25,-5); d=d.loc['2002']; assert d.index.equals(pd.date_range('2002-01-01',periods=8760,freq='h')); assert p==(6.25,-5.)
report={}; rows=[]; monthly=[]
for name,id in [('ZDD-PHYS','F-U10-AD-B30-M000-C10-W1'),('ZDD-STAT','F-U15-AD-B40-M000-C10-W1'),('ZDD-REF','ZDD-REF'),('ZDD-NIT','F-U15-AD-B30-M000-C10-W1')]:
 c=json.loads((root/'configs'/f'{name}.json').read_text()); a=simulate(d,p,c); maxerr=0
 for g in legacy.GASES:
  v=a['Vd_'+g]; np.testing.assert_allclose(v,deposition(a.Ra,a['Rb_'+g],a['Rc_'+g]),rtol=1e-12); assert (v>0).all(); assert (v<=100/(a.Ra+a['Rb_'+g])+1e-12).all(); np.testing.assert_allclose(sum(a[f'fraction_{k}_{g}'] for k in ['st','cut','ground']),1,atol=1e-12)
  ref=pd.read_csv(root/'evidence/annual.csv'); rr=ref[(ref.config==id)&(ref.gas==g)]; err=abs(v.mean()-rr.vd.iloc[0]) if len(rr) else None
  assert err is not None
  if err is not None: assert err<1e-10; maxerr=max(maxerr,err)
  rows.append(dict(config=name,gas=g,vd=v.mean(),annual_reference_error=err)); m=v.groupby(v.index.month).mean(); refm=pd.read_csv(root/'evidence/monthly.csv'); refm=refm[(refm.config==id)&(refm.gas==g)].sort_values('month');
  assert len(refm)==12
  if len(refm): np.testing.assert_allclose(m,refm.vd,atol=1e-10,rtol=0)
  monthly.extend(dict(config=name,gas=g,month=int(k),vd=float(x)) for k,x in m.items())
 e=exchange(a,d,5,0,0); np.testing.assert_allclose(e.flux,a.Vd_NH3/100*5,atol=1e-10); e2=exchange(a,d,0,500,1000); assert (e2.flux<=0).all()
 report[name]=dict(hours=len(a),annual_max_error=maxerr,friction_clipped=float(a.ustar_floored.mean()),stability_clipped=float(a.stability_clipped.mean()),NH3_zero_compensation=True,NH3_emission=True)
 if name=='ZDD-PHYS': a.to_csv(root/'evidence/hourly_PHYS.csv.gz',compression='gzip')
np.testing.assert_allclose(mosaic([1,3],[.25,.75]),2.5)
pd.DataFrame(rows).to_csv(root/'evidence/reproduced_annual.csv',index=False); pd.DataFrame(monthly).to_csv(root/'evidence/reproduced_monthly.csv',index=False)
(root/'evidence/tests.json').write_text(json.dumps(dict(status='PASS',point=p,inputs=[m for m in manifest if '2002' in m['file']],tests=report,mosaic_algebra=True),indent=2)); print(json.dumps(report,indent=2))
