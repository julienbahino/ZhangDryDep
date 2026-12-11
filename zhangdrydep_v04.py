"""ZhangDryDep V0.4 candidate: EXP07d + optional EXP08. Not validated.
Dependencies: numpy pandas h5py. Input: hourly ERA5 CDS NetCDF4/HDF5.
All resistances s/m, Vd cm/s, concentrations ug NH3/m3, flux ug NH3/m2/s.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
import h5py
GASES={'NO2':(1.5e-5,0,.8,100),'O3':(1.5e-5,0,1,0),'SO2':(1.2e-5,1,0,0),'NH3':(2.3e-5,1,0,0),'HNO3':(1.1e-5,10,10,0)}
REQUIRED='t2m d2m sp zust sshf ssrd fdir tp src skt lai_hv lai_lv cvh cvl'.split()
def load(paths,lat,lon):
    chunks={}; point=None
    for path in paths:
        with h5py.File(path) as f:
            i=np.argmin(abs(f['latitude'][:]-lat)); j=np.argmin(abs(f['longitude'][:]-lon)); p=(float(f['latitude'][i]),float(f['longitude'][j]))
            if point is not None and p!=point: raise ValueError('Inconsistent grid points')
            point=p; time=pd.to_datetime(f['valid_time'][:],unit='s')
            for k in REQUIRED:
                if k not in f: continue
                v=f[k]; a=v[:,i,j].astype(float); a=a*float(v.attrs.get('scale_factor',1))+float(v.attrs.get('add_offset',0)); chunks.setdefault(k,[]).append(pd.Series(a,index=time))
    if set(REQUIRED)-chunks.keys(): raise ValueError(f'Missing variables: {set(REQUIRED)-chunks.keys()}')
    series={k:pd.concat(v).sort_index() for k,v in chunks.items()}
    if any(v.index.has_duplicates for v in series.values()): raise ValueError('Duplicate timestamps within variable')
    d=pd.DataFrame(series).sort_index()
    if not np.isfinite(d).all().all() or not (d.index.to_series().diff().dropna()==pd.Timedelta(hours=1)).all(): raise ValueError('Missing/nonfinite data or non-hourly timestamps')
    if not len(d) or (d.sp<=0).any() or (d.t2m<=0).any(): raise ValueError('Invalid meteorology')
    return d,point

def simulate(d,point,pr=.72,wet_threshold=.05,ustar_min=.01,par_fraction=1.,neutral=False):
    # Exact experimental choices retained; not independently validated.
    t=d.t2m-273.15; td=d.d2m-273.15; es=lambda x:.6108*np.exp(17.27*x/(x+237.3))
    rh=(100*es(td)/es(t)).clip(0,100); vpd=(es(t)-es(td)).clip(lower=0)
    lai=(d.lai_hv*d.cvh+d.lai_lv*d.cvl).clip(2,4); z0=.13+.07*(lai-2)/2; us=d.zust.clip(lower=ustar_min)
    H=-d.sshf/3600; rho=d.sp/(287.05*d.t2m); q=(-.4*9.81*H/(rho*1004*d.t2m*us**3)).clip(-2,2)
    if neutral: q=q*0
    def psi(z):
        x=(1-16*z.clip(upper=0))**.25; return np.where(z>=0,-5*z,2*np.log((1+x*x)/2))
    ra=(np.log(2/z0)-psi(2*q)+psi(z0*q))/(.4*us)
    rad=(d.ssrd/3600).clip(lower=0); rain=d.tp>.0001; storage=d.src.clip(lower=0)*1000; recent=rain.rolling(6,min_periods=1).max().astype(bool)
    dew=(~rain)&(~recent)&(storage>=wet_threshold)&(d.skt<=d.d2m+.5)&(rad<20); wet=rain|(storage>=wet_threshold); rain_wet=rain|(wet&recent)
    w=np.where(wet,((rad-200)/800).clip(0,.5),0); rac=(10+30*(lai-2)/2)*lai**.25/us**2
    co=np.where(wet,200/(lai**.5*us),4000/(np.exp(.03*rh)*lai**.25*us)); cs=np.where(wet,np.maximum(20,np.where(rain_wet,50,100)/(lai**.5*us)),np.maximum(100,1000/(np.exp(.03*rh)*lai**.25*us)))
    soil=np.where(rain,50,np.where(dew,100,200))
    # EXP04 solar geometry and two-leaf radiation partition.
    time=d.index; hour=time.hour+time.minute/60-.5; dec=.409*np.sin(2*np.pi*time.dayofyear/365-1.39); lat=np.deg2rad(point[0]); angle=np.pi/12*(hour+point[1]/15-12); mu=np.clip(np.sin(lat)*np.sin(dec)+np.cos(lat)*np.cos(dec)*np.cos(angle),0,1)
    direct=np.clip(d.fdir.to_numpy()/3600,0,rad.to_numpy()); diffuse=rad-direct; kb=.5/np.maximum(mu,.05); kd=.7; sun=np.where(mu>0,-np.expm1(-kb*lai)/kb,0); shade=lai-sun; total_d=diffuse*(-np.expm1(-kd*lai)); sun_d=np.where(mu>0,diffuse*kd*(-np.expm1(-(kd+kb)*lai))/(kd+kb),0); Is=np.where(sun>0,(direct*(-np.expm1(-kb*lai))+sun_d)/np.maximum(sun,1e-12),0); Ih=(total_d-sun_d)/np.maximum(shade,1e-12)
    ft=np.where((t>0)&(t<50),np.maximum(t/31.5,0)*np.maximum((50-t)/18.5,0)**(18.5/31.5),0); fd=(1-.3*vpd).clip(0,1); fw=((- .72-.0013*rad+2.4)/.8).clip(0,1); b=32/par_fraction; gs=(sun*Is/(Is+b)+shade*Ih/(Ih+b))/160*ft*fd*fw
    out=pd.DataFrame(dict(latitude=point[0],longitude=point[1],Ra=ra,Rac=rac,ustar=us,RH=rh,LAI=lai,z0=z0,wet=wet.astype(int),dew=dew.astype(int),rain=rain.astype(int),radiation=rad,storage_mm=storage,VPD_kPa=vpd,fT_savanna=ft,fD_savanna=fd,fpsi_savanna=fw,Gs=gs,Wst=w,ustar_floored=d.zust<ustar_min,LAI_clipped=(d.lai_hv*d.cvh+d.lai_lv*d.cvl)!=lai),index=time)
    for g,(D,a,b,rm) in GASES.items():
        rb=2/(.4*us)*(1.5e-5/D/pr)**(2/3); rst=1/np.maximum(gs*D/2.5e-5,1e-25); rg=1/(a/soil+b/200); cut=1/(a/cs+b/co); rc=1/((1-w)/(rst+rm)+1/(rac+rg)+1/cut)
        for k,v in dict(Rb=rb,Rst=rst,Rg=rg,Rcut=cut,Rc=rc,Vd=100/(ra+rb+rc)).items(): out[k+'_'+g]=v
    if not np.isfinite(out).all().all() or not (out.filter(regex='^R(a$|ac$|b_|st_|g_|cut_|c_)')>0).all().all(): raise ValueError('Invalid resistances')
    return out

def ammonia(out,d,ca,gamma_s,gamma_g):
    if np.any(np.asarray(ca)<=0) or gamma_s<0 or gamma_g<0: raise ValueError('Invalid NH3 inputs')
    cp=lambda T,g:2.75e15/T*np.exp(-10400/T)*g
    cs=cp(d.t2m,gamma_s); cg=cp(d.skt,gamma_g); gs=(1-out.Wst)/out.Rst_NH3; gg=1/(out.Rac+out.Rg_NH3); gc=1/out.Rcut_NH3; ga=1/(out.Ra+out.Rb_NH3); G=gs+gg+gc
    ce=(gs*cs+gg*cg)/G; cn=(ga*ca+gs*cs+gg*cg)/(ga+G); flux=ga*(ca-cn)
    np.testing.assert_allclose(flux,gs*(cn-cs)+gg*(cn-cg)+gc*cn,atol=1e-12); np.testing.assert_allclose(flux,out.Vd_NH3/100*(ca-ce),atol=1e-12)
    return out.assign(C_air=ca,C_stomatal=cs,C_ground=cg,C_comp=ce,C_node=cn,flux_ug_m2_s=flux,Vnet_cm_s=100*flux/ca,N_mg_m2_hour=flux*3600/1000*14.007/17.031)

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--local',nargs='+',required=True); p.add_argument('--lat',type=float,default=6.2167); p.add_argument('--lon',type=float,default=-5.0333); p.add_argument('--root',default='lamto_v04'); p.add_argument('--pr',type=float,default=.72); p.add_argument('--wet-threshold',type=float,default=.05); p.add_argument('--ustar-min',type=float,default=.01); p.add_argument('--par-fraction',type=float,default=1); p.add_argument('--neutral',action='store_true'); p.add_argument('--nh3',type=float); p.add_argument('--gamma-s',type=float); p.add_argument('--gamma-g',type=float); a=p.parse_args()
    if not (a.pr>0 and a.wet_threshold>0 and a.ustar_min>0 and 0<a.par_fraction<=1): p.error('Invalid parameters')
    if any(x is not None for x in [a.nh3,a.gamma_s,a.gamma_g]) and any(x is None for x in [a.nh3,a.gamma_s,a.gamma_g]): p.error('Specify all three NH3 parameters')
    d,point=load(a.local,a.lat,a.lon); out=simulate(d,point,a.pr,a.wet_threshold,a.ustar_min,a.par_fraction,a.neutral)
    if a.nh3 is not None: out=ammonia(out,d,a.nh3,a.gamma_s,a.gamma_g)
    root=Path(a.root); root.mkdir(parents=True,exist_ok=True); out.index.name='time'; out.to_csv(root/'hourly.csv'); cols=list(out.filter(regex='^Vd_').columns); monthly=out[cols].resample('MS').mean(); monthly['hours']=out[cols[0]].resample('MS').count(); monthly['coverage']=monthly.hours/(monthly.index.days_in_month*24); monthly.to_csv(root/'monthly.csv'); out[cols].groupby(out.index.hour).mean().to_csv(root/'diurnal.csv'); (root/'run.json').write_text(json.dumps(dict(vars(a),grid=point,hours=len(out),start=str(out.index.min()),end=str(out.index.max()),ustar_floored=int(out.ustar_floored.sum()),lai_clipped=int(out.LAI_clipped.sum())),indent=2)); print(out[cols].mean().to_string())
if __name__=='__main__': main()
