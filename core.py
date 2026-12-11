"""Surface-independent resistance and mosaic operators; SI except Vd in cm/s."""
import numpy as np

def deposition(ra,rb,rc):
    a,b,c=np.broadcast_arrays(*[np.asarray(x,float) for x in (ra,rb,rc)])
    if any(not np.isfinite(x).all() or (x<0).any() for x in (a,b,c)) or ((a+b+c)<=0).any(): raise ValueError('Invalid resistances')
    return 100/(a+b+c)

def mosaic(vd,fractions):
    """Last axis is surface class. Common reference height and concentration required."""
    v,f=np.broadcast_arrays(np.asarray(vd,float),np.asarray(fractions,float))
    if not np.isfinite(v).all() or not np.isfinite(f).all() or (v<0).any() or (f<0).any() or not np.allclose(f.sum(axis=-1),1,rtol=0,atol=1e-10): raise ValueError('Invalid mosaic')
    return (v*f).sum(axis=-1)
