"""Independent ensembles for the extended phonon study."""
from pathlib import Path
import sys
import numpy as np
from chain.transport import masses, log_transmission, midpoint, thermal_weight
from chain.disorder import disrupt, modes
from study import save
from crossover import first_upward

CONTRASTS = [.10,.20,.25,.30,.32,.34,.38,.44]
LENGTHS = [16,32,64,128,256]
SEEDS = range(400,424)
TEMPS = np.linspace(.04,1.24,241)


def weights(w, temps):
    a = np.array([thermal_weight(w,t) for t in temps])
    return a/a.sum(axis=1,keepdims=True)


def sweep(out):
    w = midpoint(2048)
    heat = weights(w,TEMPS)
    rows, detail = [], []
    rng = np.random.default_rng(872)
    draws = rng.multinomial(len(SEEDS),np.full(len(SEEDS),1/len(SEEDS)),size=1500)
    curves = []
    for d in CONTRASTS:
        print('Contrast',d,flush=True)
        for n in LENGTHS:
            differences = []
            for seed in SEEDS:
                t,r = [np.exp(log_transmission(masses(n,d,k,seed),w)) for k in ('dimer','random')]
                differences.append(t-r)
            values = np.asarray(differences) @ heat.T
            curves.append(values)
            avg = values.mean(0)
            boot = draws @ values / len(SEEDS)
            roots = first_upward(TEMPS,boot)
            center = first_upward(TEMPS,avg[None,:])[0]
            bounds = np.nanquantile(roots,[.025,.975]) if np.isfinite(roots).any() else ('','')
            rows.append(dict(delta=d,n=n,root=center if np.isfinite(center) else '',
                             lower=bounds[0],upper=bounds[1],found=int(np.isfinite(roots).sum()),
                             draws=len(roots),upcrossings=np.count_nonzero((avg[:-1]<0)&(avg[1:]>=0))))
            for i,t in enumerate(TEMPS):
                detail.append(dict(delta=d,n=n,theta=t,difference=avg[i],
                                   sem=values[:,i].std(ddof=1)/np.sqrt(len(SEEDS))))
    save(out,'map',rows)
    save(out,'thermal_curves',detail)
    np.savez_compressed(out/'paired_curves.npz',values=np.array(curves).reshape(
        len(CONTRASTS),len(LENGTHS),len(SEEDS),-1),delta=CONTRASTS,n=LENGTHS,
                        seeds=list(SEEDS),theta=TEMPS)


def damage(out):
    rows = []
    w = midpoint(4096)
    heat = weights(w,[.1,.4,.8])
    for seed in range(600,648):
        for broken in (0,2,4,8,16,32,48,64):
            m = disrupt(128,.3,broken,seed)
            tau = np.exp(log_transmission(m,w))
            g = heat @ tau
            peak = np.exp(log_transmission(m,np.sqrt(2/1.3)))
            rows.append(dict(seed=seed,broken=broken,fraction=broken/64,
                             resonance=float(peak),cold=g[0],mid=g[1],warm=g[2],
                             correlation=np.mean((m[:-1]-1)*(m[1:]-1))/.09))
    save(out,'defects',rows)


def localization(out):
    rows, modes_rows, traces = [], [], {}
    ref = np.sqrt(2/1.3)
    frequencies = np.array([.20,.6,1.,ref-.04,ref,ref+.04,1.6,np.sqrt(2/.7),1.85])
    for order in ['random','dimer']:
        for n in [32,64,128,256,512,1024]:
            for seed in range(700,732):
                z = log_transmission(masses(n,.3,order,seed),frequencies)
                for w,l in zip(frequencies,z):
                    rows.append(dict(order=order,n=n,seed=seed,omega=w,log_tau=l,
                                     attenuation=-l/(2*n)))
    for order in ['clean','alternating','random','dimer']:
        for seed in ([0] if order in ['clean','alternating'] else range(700,716)):
            m = masses(128,.3,order,seed)
            freq,v,pr = modes(m)
            if seed in [0,700]:
                traces[order+'_mass'] = m
                traces[order+'_vectors'] = v
            for j,f in enumerate(freq):
                modes_rows.append(dict(order=order,seed=seed,index=j,omega=f,pr=pr[j]))
    save(out,'attenuation',rows)
    save(out,'modes',modes_rows)
    np.savez_compressed(out/'eigenvectors.npz',**traces)


def grid_check(out):
    rows = []
    for bins in [2048,4096,8192,16384]:
        w = midpoint(bins)
        heat = weights(w,np.linspace(.1,.7,301))
        pairs = []
        for seed in range(100,132):
            a,b = [np.exp(log_transmission(masses(256,.3,k,seed),w)) for k in ['dimer','random']]
            pairs.append(a-b)
        results = np.array(pairs) @ heat.T
        t = np.linspace(.1,.7,301)
        for stride in (1,2,5,10):
            vals = results[:,::stride].mean(0)
            root = first_upward(t[::stride],vals[None,:])[0]
            rows.append(dict(bins=bins,step=.002*stride,root=root))
    save(out,'root_grid',rows)


if __name__=='__main__':
    root = Path(sys.argv[1] if len(sys.argv)>1 else 'results')/'extended'
    root.mkdir(exist_ok=True,parents=True)
    for task in [damage,localization,sweep,grid_check]:
        print(task.__name__,flush=True)
        task(root)
