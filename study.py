"""Generate reference ensemble, paired contrasts and numerical verification."""
import argparse
import csv
import json
import platform
from pathlib import Path
import numpy as np
import scipy
from scipy.fft import rfft2
from scipy.stats import t
from spinodal.model import Material, Grid, initial, integrate

CASES = dict(isotropic=Material(), transport=Material(my=4),
             interface=Material(ky=4), competing=Material(my=4, ky=4))
L = 48.


def write(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def ensemble(out, seeds):
    history, images = [], {}
    for seed in seeds:
        c = initial(96, L, seed)
        for label, p in CASES.items():
            g = Grid(96, L, p)
            _, rows, frames = integrate(g, c, .04, 900, 25,
                                        [100, 300, 900] if seed == seeds[0] else [])
            history.extend(dict(case=label, seed=seed, **r) for r in rows)
            for k, frame in frames.items():
                images[f'{label}_{k//25}'] = frame
        print("Completed seed", seed, flush=True)
    write(out/'history.csv', history)
    np.savez_compressed(out/'fields.npz', **images)
    contrasts = []
    for time in [4, 12, 36]:
        for key in ['alignment', 'sd', 'scale']:
            values = {label: np.array([r[key] for r in history
                      if r['time'] == time and r['case'] == label]) for label in CASES}
            for label, vec in values.items():
                delta = vec-values['isotropic']
                half = t.ppf(.975, len(seeds)-1)*delta.std(ddof=1)/np.sqrt(len(seeds))
                contrasts.append(dict(time=time, metric=key, case=label, mean=vec.mean(),
                                      paired=delta.mean(), lower=delta.mean()-half,
                                      upper=delta.mean()+half))
    write(out/'contrasts.csv', contrasts)


def refinement(out):
    # Same continuous field and same terminal time across all resolutions.
    def solve(n, dt, end):
        g = Grid(n, L, CASES['competing'])
        count = round(end/dt)
        return integrate(g, initial(n, L, 101), dt, count, count)[0]

    rows = []
    for axis in ['time', 'space']:
        sizes = [.08, .04, .02, .01, .005] if axis == 'time' else [48, 64, 96, 128, 192]
        ref = solve(96, .00125, 8) if axis == 'time' else solve(384, .04, 24)
        prior = None
        for size in sizes:
            cur = solve(96, size, 8) if axis == 'time' else solve(size, .04, 24)
            stride = len(ref)//len(cur)
            err = np.sqrt(np.mean((cur-ref[::stride, ::stride])**2))
            h = size if axis == 'time' else L/size
            order = np.log(prior[1]/err)/np.log(prior[0]/h) if prior else ''
            rows.append(dict(axis=axis, size=size, spacing=h, rms=err, order=order))
            prior = h, err
    write(out/'refinement.csv', rows)


def dispersion(out):
    rows = []
    n, dt = 96, .002
    for label, p in CASES.items():
        grid = Grid(n, L, p)
        for axis in ['x','y']:
            for mode in range(1, 10):
                q = 2*np.pi*mode/L
                base = np.tile(np.cos(q*L*np.arange(n)/n), (n, 1))
                if axis == 'y':
                    base = base.T
                c = .5 + 1e-6*base
                h = rfft2(c)
                idx = (0, mode) if axis == 'x' else (mode, 0)
                exact = p.rate(q, 0) if axis == 'x' else p.rate(0, q)
                den = 1 + dt*grid.mob[idx]*(grid.cost[idx]+1)
                predicted = np.log1p(dt*exact/den)/dt
                c1, _ = grid.step(c, h, dt)
                measured = np.log(np.sum((c1-.5)*base)/np.sum((c-.5)*base))/dt
                rows.append(dict(case=label, axis=axis, mode=mode, q=q,
                                 exact=exact, discrete=predicted, measured=measured))
    write(out/'dispersion.csv', rows)


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--out', type=Path, default=Path('results'))
    parser.add_argument('--seeds', type=int, default=8)
    args = parser.parse_args()
    if args.seeds < 2:
        parser.error('Use two or more seeds')
    args.out.mkdir(parents=True, exist_ok=True)
    seeds = list(range(101, 101+args.seeds))
    meta = dict(seeds=seeds, n=96, length=L, dt=.04, steps=900, initial_sd=.005,
                cases={k:vars(v) for k,v in CASES.items()},
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__)
    (args.out/'settings.json').write_text(json.dumps(meta, indent=2))
    ensemble(args.out, seeds)
    dispersion(args.out)
    refinement(args.out)
