import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pathlib import Path
p=Path(__file__).parent
m=pd.read_csv(p/'EXP23c_GLOBSENS_2002/annual_results/monthly.csv')
r=pd.read_csv(p/'EXP23d_bis_MODREV/revised_references.csv')
ids={'ZDD-REF':'ZDD-REF','ZDD-PHYS':'F-U10-AD-B30-M000-C10-W1','ZDD-STAT':'F-U15-AD-B40-M000-C10-W1','ZDD-NIT':'F-U15-AD-B30-M000-C10-W1'}
styles=[('#777777',':',1.7),('#1764B0','-',2.6),('#D47817','--',1.8),('#23834A','-.',1.8)]
gases=['NO2','O3','SO2','NH3','HNO3']; labels=['NO₂','O₃','SO₂','NH₃','HNO₃']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
f,axs=plt.subplots(3,2,figsize=(9,9.1)); rows=[]; handles=[]
for i,(g,lab,ax) in enumerate(zip(gases,labels,axs.flat)):
 for (name,cfg),(color,ls,lw) in zip(ids.items(),styles):
  d=m[(m.config==cfg)&(m.gas==g)].sort_values('month'); assert d.month.tolist()==list(range(1,13))
  h,=ax.plot(d.month,d.vd,color=color,ls=ls,lw=lw,label=name,zorder=3 if name=='ZDD-PHYS' else 2)
  if i==0: handles.append(h)
  rows.extend(dict(series=name,config=cfg,gas=g,month=int(x.month),vd_cm_s=x.vd,period='2002',status='simulated') for x in d.itertuples())
 for source,color,marker,period in [('Adon','#222222','o','2002–2007'),('Donnou','#9C3899','s','2001–2020')]:
  d=r[(r.source==source)&(r.gas==g)].sort_values('month')
  if d.empty: continue
  assert d.month.tolist()==list(range(1,13)) and (d.approved==0).all()
  ax.plot(d.month,d.vd,ls='none',marker=marker,ms=4.6,mfc='white',mec=color,mew=1.2,zorder=4)
  rows.extend(dict(series=source,config='',gas=g,month=int(x.month),vd_cm_s=x.vd,period=period,status='digitized_provisional') for x in d.itertuples())
 ax.set_title(f'({chr(97+i)}) {lab}',loc='left',fontweight='bold'); ax.set_ylabel(r'$V_d$ (cm s$^{-1}$)'); ax.set_xticks(range(1,13),list('JFMAMJJASOND')); ax.set_xlim(.7,12.3); ax.set_ylim(bottom=0); ax.grid(axis='y',alpha=.2); ax.set_axisbelow(True)
ax=axs.flat[5]; ax.axis('off')
handles.extend([Line2D([],[],ls='none',marker='o',mfc='white',mec='#222222',label='Adon et al. (2013)'),Line2D([],[],ls='none',marker='s',mfc='white',mec='#9C3899',label='Donnou et al. (2026)')]); ax.legend(handles=handles,loc='center left',frameon=False,fontsize=11,labelspacing=1.05,handlelength=3)
f.subplots_adjust(left=.11,right=.97,top=.92,bottom=.10,hspace=.40,wspace=.30)
f.suptitle('Monthly dry deposition velocities at Lamto, 2002',fontsize=15,fontweight='bold',y=.975)
f.text(.5,.045,'Published climatologies: Adon (2002–2007); Donnou (2001–2020, O₃ only).\nDigitized reference means are provisional; dispersion bars are not available.',ha='center',fontsize=9,color='#555555')
assert len(rows)==312
pd.DataFrame(rows).to_csv(p/'Lamto_2002_figure_data.csv',index=False)
f.savefig(p/'Lamto_2002_ZDD_comparison.png',dpi=200)
f.savefig(p/'Lamto_2002_ZDD_comparison.tiff',dpi=600,pil_kwargs={'compression':'tiff_lzw'})
f.savefig(p/'Lamto_2002_ZDD_comparison.pdf')
print(pd.DataFrame(rows).groupby(['series','gas']).size()); print('312 values verified')
