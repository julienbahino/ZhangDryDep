import argparse,json,zipfile,tempfile,re,hashlib
from pathlib import Path
import pandas as pd
from beta import simulate,legacy
from ammonia import exchange

def load(root,lat,lon):
 frames=[]; point=None; manifest=[]
 for f in sorted(Path(root).glob('Lamto_????_??.zip')):
  with tempfile.TemporaryDirectory() as tmp:
   paths=[]
   with zipfile.ZipFile(f) as z:
    for i,n in enumerate(z.namelist()):
     if n.endswith('.nc'):
      p=Path(tmp)/f'{i}.nc'; p.write_bytes(z.read(n)); paths.append(p)
   d,p=legacy.load(paths,lat,lon)
  if point is not None and point!=p: raise ValueError('Grid mismatch')
  point=p; frames.append(d); manifest.append(dict(file=f.name,sha256=hashlib.sha256(f.read_bytes()).hexdigest(),hours=len(d)))
 if not frames: raise ValueError('No Lamto_YYYY_MM.zip files')
 d=pd.concat(frames).sort_index()
 if d.index.has_duplicates: raise ValueError('Duplicate hours')
 return d,point,manifest

def segments(d,monthly=False):
 split=d.index.to_series().diff().ne(pd.Timedelta(hours=1))
 if monthly: split |= d.index.to_series().dt.to_period('M').ne(d.index.to_series().shift().dt.to_period('M'))
 return [v for _,v in d.groupby(split.cumsum())]

def main():
 p=argparse.ArgumentParser(); p.add_argument('data'); p.add_argument('--config',default='configs/ZDD-REF.json'); p.add_argument('--out',default='output'); p.add_argument('--lat',type=float,default=6.25); p.add_argument('--lon',type=float,default=-5); p.add_argument('--monthly-reset',action='store_true'); p.add_argument('--nh3',type=float); p.add_argument('--gamma-s',type=float); p.add_argument('--gamma-g',type=float); args=p.parse_args()
 c=json.loads(Path(args.config).read_text()); d,point,manifest=load(args.data,args.lat,args.lon); out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
 a=pd.concat([simulate(x,point,c) for x in segments(d,args.monthly_reset)]); cols=a.filter(regex='^Vd_').columns
 if any(v is not None for v in [args.nh3,args.gamma_s,args.gamma_g]):
  if any(v is None for v in [args.nh3,args.gamma_s,args.gamma_g]): p.error('Specify all NH3 inputs')
  a=a.join(exchange(a,d,args.nh3,args.gamma_s,args.gamma_g))
 a.to_csv(out/'hourly.csv.gz',compression='gzip'); m=a[cols].resample('MS').mean(); m['hours']=a[cols[0]].resample('MS').count(); m['coverage']=m.hours/(m.index.days_in_month*24); m.to_csv(out/'monthly.csv'); a[cols].groupby(a.index.hour).mean().to_csv(out/'diurnal.csv'); a[cols].mean().to_csv(out/'global.csv'); (out/'run.json').write_text(json.dumps(dict(config=c,point=point,hours=len(a),monthly_reset=args.monthly_reset,inputs=manifest),indent=2)); print(a[cols].mean())
if __name__=='__main__': main()
