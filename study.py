"""Generate simulated spectra and conductance statistics."""
from pathlib import Path
import csv
import json
import sys
import numpy as np
from chain.transport import masses, midpoint, log_transmission, conductance

ORDERS = ['alternating','random','dimer']
LENGTHS = [16,32,64,128,256]
TEMPS = [.05,.1,.2,.4,.8,1.6,4.]
DELTA = .30
SAMPLES = 32
BINS = 4096


def save(root, name, rows):
    with (root/(name+'.csv')).open('w',newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run(root):
    root.mkdir(exist_ok=True,parents=True)
    w = midpoint(BINS)
    rng = np.random.default_rng(221)
    values, summary, checks, resonances, contrasts = [], [], [], [], []
    spectra = dict(omega=w)
    resonance = np.sqrt(2/(1+DELTA))
    for n in LENGTHS:
        print('Computing length', n,flush=True)
        dist = {}
        for order in ORDERS:
            seeds = [0] if order=='alternating' else list(range(100,100+SAMPLES))
            chains = [masses(n,DELTA,order,s) for s in seeds]
            logs = np.stack([log_transmission(m,w) for m in chains])
            tau = np.exp(logs)
            spectra[f'{order}_{n}'] = tau.mean(0)
            spectra[f'{order}_{n}_typical'] = np.exp(logs.mean(0))
            for s,m in zip(seeds,chains):
                resonances.append(dict(n=n, order=order, seed=s,
                    frequency=resonance, transmission=float(np.exp(log_transmission(m,resonance)))))
            for theta in TEMPS:
                clean = conductance(np.ones_like(w),theta)
                g = conductance(tau,theta)
                ratio = g/clean
                dist[order,theta] = ratio
                for seed,v,r in zip(seeds,g,ratio):
                    values.append(dict(n=n,order=order,seed=seed,theta=theta,
                                       conductance=v,clean=clean,ratio=r))
                if order=='alternating':
                    lo = hi = ratio[0]
                else:
                    draws = rng.choice(ratio,(4000,len(seeds))).mean(1)
                    lo,hi = np.quantile(draws,[.025,.975])
                summary.append(dict(n=n,order=order,theta=theta,count=len(seeds),
                                    mean=ratio.mean(),lower=lo,upper=hi))
            if n==256:
                for bins in [512,1024,2048,4096,8192,16384]:
                    grid = midpoint(bins)
                    avg = np.mean([np.exp(log_transmission(m,grid)) for m in chains[:4]],axis=0)
                    for theta in [.05,.4,4.]:
                        checks.append(dict(order=order,bins=bins,theta=theta,
                            ratio=conductance(avg,theta)/conductance(np.ones(bins),theta)))
        for theta in TEMPS:
            # Paired contrast under a shared seed design, resampling whole seed pairs.
            diff = dist['dimer',theta]-dist['random',theta]
            lo,hi = np.quantile(rng.choice(diff,(4000,SAMPLES)).mean(1),[.025,.975])
            contrasts.append(dict(n=n,theta=theta,difference=diff.mean(),lower=lo,upper=hi))
    for name,rows in [('samples',values),('summary',summary),('quadrature',checks),
                      ('resonance',resonances),('contrasts',contrasts)]:
        save(root,name,rows)
    np.savez_compressed(root/'spectra.npz',**spectra)
    config = dict(lengths=LENGTHS,temperatures=TEMPS,contrast=DELTA,bins=BINS,
                  random_seeds=[100,131],bootstrap_seed=221,bootstrap_draws=4000,
                  numpy=np.__version__,python=sys.version.split()[0])
    (root/'config.json').write_text(json.dumps(config,indent=2))


if __name__=='__main__':
    run(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
