"""Window sensitivity, length regression and paired defect contrasts."""
from pathlib import Path
import sys
import numpy as np
from chain.transport import midpoint, log_transmission, masses
from study import save
from crossover import first_upward
from advanced.experiments import SEEDS, weights, TEMPS


def read(out, name):
    return np.atleast_1d(np.genfromtxt(out/(name+'.csv'),names=True,delimiter=',',
                                     dtype=None,encoding='utf8'))


def edge(out):
    # Reuse identical realization indices and resampling weights across both grids.
    boot = np.random.default_rng(872).multinomial(24,np.full(24,1/24),size=1500)/24
    temps = np.r_[TEMPS,np.geomspace(1.24,100,220)[1:]]
    summary,points = [],[]
    for bins in [2048,8192]:
        w = midpoint(bins)
        heat = weights(w,temps)
        diff = []
        for seed in SEEDS:
            d,r = [np.exp(log_transmission(masses(256,.44,o,seed),w))
                   for o in ['dimer','random']]
            diff.append(d-r)
        tail = np.asarray(diff).mean(axis=1)
        curves = np.array(diff) @ heat.T
        response = boot @ curves
        limit = boot @ tail
        for upper in [1.24,100.]:
            k = np.searchsorted(temps,upper,side='right')
            roots = first_upward(temps[:k],response[:,:k])
            miss = np.isnan(roots)
            center = first_upward(temps[:k],curves.mean(0,keepdims=True)[:,:k])[0]
            summary.append(dict(bins=bins,upper=upper,root=center,missing=miss.sum(),
                                draws=len(miss),limit_mean=tail.mean(),
                                nonpositive_limit=(limit<=0).sum(),
                                missing_positive_limit=(miss & (limit>0)).sum()))
        lo,hi = np.quantile(response,[.025,.975],axis=0)
        for t,m,a,b in zip(temps,curves.mean(0),lo,hi):
            points.append(dict(bins=bins,theta=t,mean=m,lower=a,upper=b))
    save(out,'edge',summary)
    save(out,'edge_curves',points)


def regression(out):
    data = read(out,'attenuation')
    draws = np.random.default_rng(913).multinomial(32,np.full(32,1/32),size=3000)/32
    rows = []
    for order in ['random','dimer']:
        for w in np.unique(data['omega']):
            sub = data[(data['omega']==w)&(data['order']==order)]
            x = np.unique(sub['n'])
            ys = -np.array([sub['log_tau'][sub['n']==n] for n in x])/2
            for start in [0,2]:
                z = x[start:]-x[start:].mean()
                slopes = z @ ys[start:]/(z@z)
                lo,hi = np.quantile(draws@slopes,[.025,.975])
                rows.append(dict(order=order,omega=w,n_min=x[start],slope=slopes.mean(),
                                 lower=lo,upper=hi,intercept=ys[start:].mean()-x[start:].mean()*slopes.mean()))
    save(out,'slopes',rows)


def paired(out):
    data = read(out,'defects')
    rng = np.random.default_rng(8872)
    weights = rng.multinomial(48,np.full(48,1/48),size=4000)/48
    rows = []
    for b in np.unique(data['broken']):
        for key in ['resonance','cold','mid','warm','correlation']:
            vals = data[key][data['broken']==b]
            delta = vals-data[key][data['broken']==0]
            lo,hi = np.quantile(weights@delta,[.025,.975])
            rows.append(dict(broken=b,metric=key,mean=vals.mean(),difference=delta.mean(),
                             lower=lo,upper=hi))
    save(out,'defect_changes',rows)


if __name__=='__main__':
    root = Path(sys.argv[1] if len(sys.argv)>1 else 'results')/'extended'
    for task in [edge,regression,paired]:
        task(root)
