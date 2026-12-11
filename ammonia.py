"""NH3 exchange; positive flux downward. Revised thermodynamic approximation."""
import numpy as np
import pandas as pd
def compensation(T,gamma):
    T=np.asarray(T,float); gamma=np.asarray(gamma,float)
    if not np.isfinite(T).all() or not np.isfinite(gamma).all() or np.any(T<=0) or np.any(gamma<0): raise ValueError('Invalid temperature or emission potential')
    return 2.7457e15/T*np.exp(-10378/T)*gamma

def exchange(a,d,ca,gamma_s,gamma_g):
    if not a.index.equals(d.index): raise ValueError('Time mismatch')
    def aligned(x):
        if isinstance(x,pd.Series) and not x.index.equals(a.index): raise ValueError('Time mismatch')
        x=np.broadcast_to(np.asarray(x,float),(len(a),))
        if not np.isfinite(x).all() or (x<0).any(): raise ValueError('Invalid concentration or gamma')
        return x
    ca=aligned(ca); cs=compensation(d.t2m,aligned(gamma_s)); cg=compensation(d.skt,aligned(gamma_g))
    gs=(1-a.Wst)/a.Rst_NH3; gg=1/(a.Rac+a.Rg_NH3); gc=1/a.Rcut_NH3; ga=1/(a.Ra+a.Rb_NH3); G=gs+gg+gc
    ce=(gs*cs+gg*cg)/G; cn=(ga*ca+gs*cs+gg*cg)/(ga+G); f=ga*(ca-cn); fs=gs*(cn-cs); fg=gg*(cn-cg); fc=gc*cn
    np.testing.assert_allclose(f,fs+fg+fc,atol=1e-10); np.testing.assert_allclose(f,a.Vd_NH3/100*(ca-ce),atol=1e-10)
    return pd.DataFrame(dict(C_air=ca,C_stomatal=cs,C_ground=cg,C_comp=ce,C_node=cn,flux=f,flux_st=fs,flux_ground=fg,flux_cut=fc,potential_flux=a.Vd_NH3/100*ca,N_kg_ha_hour=f*.036*14.007/17.031),index=a.index)
