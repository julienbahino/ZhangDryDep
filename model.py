"""Candidate consolidation; historical surface model retained."""
import numpy as np
import pandas as pd
import zhangdrydep_v04 as legacy
CONFIGS={'V04-REF':(.01,.72,False,100),'V05-A':(.01,1.,True,0),'V05-B':(.1,1.,True,0)}
def simulate(d,p,config='V05-A'):
    floor,pr,wn,rmno=CONFIGS[config]
    a=legacy.simulate(d,p,ustar_min=floor,pr=pr)
    if not wn: return a
    rad=a.radiation.to_numpy(); lai=a.LAI.to_numpy(); time=d.index
    hour=time.hour+time.minute/60-.5; dec=.409*np.sin(2*np.pi*time.dayofyear/365-1.39); lat=np.deg2rad(p[0]); angle=np.pi/12*(hour+p[1]/15-12); mu=np.clip(np.sin(lat)*np.sin(dec)+np.cos(lat)*np.cos(dec)*np.cos(angle),0,1).to_numpy(); muc=np.maximum(mu,.05); air=1/muc; pressure=d.sp.to_numpy()/101325
    vb=600*np.exp(-.185*pressure*air)/air; vd=.4*(600/air-vb); w=1320*10**(-1.195+.4459*np.log10(air)-.0345*np.log10(air)**2); nb=(720*np.exp(-.06*pressure*air)-w)/air; nd=.6*((720-w)/air-nb); pot=vb+vd+nb+nd; par=rad*(vb+vd)/pot; ratio=np.clip(rad/pot,.2,.9); beam=np.clip(vb/(vb+vd)*(1-((.9-ratio)/.7)**(2/3)),0,1); B=np.where(mu>=.05,par*beam,0); F=par-B
    sun=np.where(mu>0,2*muc*(-np.expm1(-.5*lai/muc)),0); shade=lai-sun; ih=F*np.exp(-.5*lai**np.where(rad<200,.7,.8))+.07*B*(1.1-.1*lai)*np.exp(-mu); Is=ih+B*np.where(rad<200,1,.8)*.5/muc
    gs=(sun*Is/(Is+32)+shade*ih/(ih+32))/150*a.fT_savanna.to_numpy()*a.fpsi_savanna.to_numpy()*np.clip(1-.1*a.VPD_kPa.to_numpy(),0,1)
    a['Gs']=gs; a['fD_savanna']=np.clip(1-.1*a.VPD_kPa,0,1)
    for g,(D,al,be,rm) in legacy.GASES.items():
        if g=='NO2': rm=rmno
        rst=1/np.maximum(gs*D/2.5e-5,1e-25); rc=1/((1-a.Wst)/(rst+rm)+1/a['Rcut_'+g]+1/(a.Rac+a['Rg_'+g])); a['Rst_'+g]=rst; a['Rc_'+g]=rc; a['Vd_'+g]=100/(a.Ra+a['Rb_'+g]+rc)
    if not np.isfinite(a).all().all() or not (a.filter(regex='^Vd_')>0).all().all(): raise ValueError('Invalid simulation')
    return a
