"""ZhangDryDep 0.5.0-beta.1: configurable Lamto candidate, not urban validated."""
import numpy as np
import pandas as pd
import model
import zhangdrydep_v04 as legacy
DEFAULT=dict(floor=.01,pr=1.,radiation='WN-ST',rstmin=150.,bvpd=.1,rmno=0.,aero='legacy',height=2.,hno3_floor=0.,cutfactor=1.,dew=True)
def simulate(d,p,config=None):
 c=DEFAULT| (config or {})
 if set(c)!=set(DEFAULT): raise ValueError('Unknown configuration key')
 if not all(np.isfinite(c[k]) for k in ['floor','pr','rstmin','bvpd','rmno','height','hno3_floor','cutfactor']): raise ValueError('Nonfinite parameter')
 if min(c[k] for k in ['floor','pr','rstmin','cutfactor'])<=0 or min(c[k] for k in ['bvpd','rmno','hno3_floor'])<0 or c['height']<=.2: raise ValueError('Invalid parameter')
 if c['radiation'] not in ['legacy','WN-ST'] or c['aero'] not in ['legacy','Dclip']: raise ValueError('Unknown mode')
 if not d.index.is_monotonic_increasing or d.index.has_duplicates or not (d.index.to_series().diff().dropna()==pd.Timedelta(hours=1)).all(): raise ValueError('Require contiguous hourly segment')
 if not np.isfinite(d[legacy.REQUIRED]).all().all() or (d[['t2m','d2m','skt','sp']]<=0).any().any(): raise ValueError('Invalid meteorology')
 a=legacy.simulate(d,p,ustar_min=c['floor'],pr=c['pr'])
 if c['radiation']=='WN-ST':
  # Reuse exact alpha radiation calculation at arbitrary floor: Gs independent of floor.
  # Recompute light term if original stress zero by recovering it from explicit radiation code.
  rad=a.radiation.to_numpy(); lai=a.LAI.to_numpy(); time=d.index
  hour=time.hour+time.minute/60-.5; dec=.409*np.sin(2*np.pi*time.dayofyear/365-1.39); lat=np.deg2rad(p[0]); angle=np.pi/12*(hour+p[1]/15-12); mu=np.clip(np.sin(lat)*np.sin(dec)+np.cos(lat)*np.cos(dec)*np.cos(angle),0,1).to_numpy(); muc=np.maximum(mu,.05); air=1/muc; pressure=d.sp.to_numpy()/101325
  vb=600*np.exp(-.185*pressure*air)/air; vd=.4*(600/air-vb); w=1320*10**(-1.195+.4459*np.log10(air)-.0345*np.log10(air)**2); nb=(720*np.exp(-.06*pressure*air)-w)/air; nd=.6*((720-w)/air-nb); pot=vb+vd+nb+nd; par=rad*(vb+vd)/pot; ratio=np.clip(rad/pot,.2,.9); beam=np.clip(vb/(vb+vd)*(1-((.9-ratio)/.7)**(2/3)),0,1); B=np.where(mu>=.05,par*beam,0); F=par-B
  sun=np.where(mu>0,2*muc*(-np.expm1(-.5*lai/muc)),0); shade=lai-sun; ih=F*np.exp(-.5*lai**np.where(rad<200,.7,.8))+.07*B*(1.1-.1*lai)*np.exp(-mu); Is=ih+B*np.where(rad<200,1,.8)*.5/muc
  gs=(sun*Is/(Is+32)+shade*ih/(ih+32))/c['rstmin']*a.fT_savanna*a.fpsi_savanna*np.clip(1-c['bvpd']*a.VPD_kPa,0,1)
  a['PAR']=par
 else:
  if c['bvpd']!=.3: raise ValueError('Legacy radiation requires historical bvpd=.3')
  gs=a.Gs*160/c['rstmin']
 a['Gs']=gs; a['fD_savanna']=np.clip(1-c['bvpd']*a.VPD_kPa,0,1)
 u=a.ustar; z=c['height']; q=-.4*9.81*(-d.sshf/3600)/(d.sp/(287.05*d.t2m)*1004*d.t2m*u**3)
 a['stability_raw']=z*q
 if c['aero']=='Dclip':
  x=(z*q).clip(-1,1); psi=np.where(x>=0,-4.7*x,1.48*np.log((1+np.sqrt(1-9*x.clip(upper=0)))/2)); a['Ra']=(.74*np.log(z/a.z0)-psi)/(.4*u); a['stability_clipped']=abs(z*q)>1
 else:
  qc=q.clip(-2,2); psi=lambda x:np.where(x>=0,-5*x,2*np.log((1+np.sqrt(1-16*x.clip(upper=0)))/2)); a['Ra']=(np.log(z/a.z0)-psi(z*qc)+psi(a.z0*qc))/(.4*u); a['stability_clipped']=abs(q)>2
 if not c['dew']:
  # Suppress diagnosed dew wetness only; other storage wetness retained.
  wet=a.wet.astype(bool)&~a.dew.astype(bool); rain=a.rain.astype(bool); recent=rain.rolling(6,min_periods=1).max().astype(bool); rw=rain|(wet&recent); lai=a.LAI; rh=a.RH
  a['wet']=wet.astype(int); a['dew']=0; a['Wst']=np.where(wet,((a.radiation-200)/800).clip(0,.5),0)
  co=np.where(wet,200/(lai**.5*u),4000/(np.exp(.03*rh)*lai**.25*u)); cs=np.where(wet,np.maximum(20,np.where(rw,50,100)/(lai**.5*u)),np.maximum(100,1000/(np.exp(.03*rh)*lai**.25*u))); soil=np.where(rain,50,200)
 for g,(D,al,be,rm) in legacy.GASES.items():
  if g=='NO2': rm=c['rmno']
  if not c['dew']: a['Rcut_'+g]=1/(al/cs+be/co); a['Rg_'+g]=1/(al/soil+be/200)
  a['Rcut_'+g]*=c['cutfactor']; rst=1/np.maximum(gs*D/2.5e-5,1e-25); st=(1-a.Wst)/(rst+rm); cut=1/a['Rcut_'+g]; ground=1/(a.Rac+a['Rg_'+g]); G=st+cut+ground; rc=1/G
  if g=='HNO3': rc=rc.clip(lower=c['hno3_floor'])
  a['Rst_'+g]=rst; a['Rc_'+g]=rc; a['Vd_'+g]=100/(a.Ra+a['Rb_'+g]+rc); a['fraction_st_'+g]=st/G; a['fraction_cut_'+g]=cut/G; a['fraction_ground_'+g]=ground/G
 if not np.isfinite(a).all().all() or not (a.filter(regex='^R(a$|ac$|b_|st_|g_|cut_|c_)')>0).all().all(): raise ValueError('Invalid model output')
 return a
