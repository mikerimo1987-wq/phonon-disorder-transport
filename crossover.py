"""Reweight common spectra over temperature and quantify uncertainty in a root."""
import sys
from pathlib import Path
import numpy as np
from study import save, DELTA, BINS, SAMPLES
from chain.transport import midpoint, masses, log_transmission, thermal_weight


def first_upward(t, curves):
    """Linear interpolation at first sampled negative-to-positive crossing."""
    mask = (curves[:,:-1] < 0) & (curves[:,1:] >= 0)
    i = mask.argmax(axis=1)
    j = np.arange(len(i))
    a,b = curves[j,i],curves[j,i+1]
    fraction = np.divide(-a,b-a,out=np.zeros_like(a),where=b!=a)
    return np.where(mask.any(axis=1),t[i]+fraction*(t[i+1]-t[i]),np.nan)


def analyze(root):
    w = midpoint(BINS)
    temps = np.linspace(.10,.70,301)
    weights = np.stack([thermal_weight(w,t) for t in temps])
    weights /= weights.sum(axis=1,keepdims=True)
    response = []
    for seed in range(100,100+SAMPLES):
        a,b = [np.exp(log_transmission(masses(256,DELTA,order,seed),w))
               for order in ['dimer','random']]
        response.append(a-b)
    response = np.asarray(response)
    curves = response @ weights.T
    rng = np.random.default_rng(3107)
    counts = rng.multinomial(SAMPLES,np.full(SAMPLES,1/SAMPLES),size=4000)
    boot = counts @ curves / SAMPLES
    roots = first_upward(temps,boot)
    center = first_upward(temps,curves.mean(0,keepdims=True))[0]
    lo,hi = np.nanquantile(roots,[.025,.975])
    save(root,'threshold',[dict(estimate=center, lower=lo, upper=hi,
                                missing=int(np.isnan(roots).sum()),draws=len(roots))])
    low,high = np.quantile(boot,[.025,.975],axis=0)
    bands = [response[:,mask].mean(0) @ weights[:,mask].T for mask in
             [w<1.,(w>=1.)&(w<1.5),w>=1.5]]
    save(root,'bands',[dict(theta=t,average=curves[:,i].mean(),lower=low[i],
                            upper=high[i],low=bands[0][i],middle=bands[1][i],high=bands[2][i])
                       for i,t in enumerate(temps)])


if __name__=='__main__':
    analyze(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
