"""Compare nonlinear simulations to finite-lattice linear response."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.fft import rfft2
from study import Grid, initial, CASES, L, write


def predict(g, seed, time):
    h = rfft2(initial(g.n,L,seed))
    h[0,0] = 0
    sigma = -g.mob*(g.p.curvature(.5)+g.cost)
    amp = 1+.04*sigma/(1+.04*g.mob*(g.cost+1))
    power = abs(h*amp**round(time/.04))**2*g.weights
    return (g.angular*power).sum()/power.sum(), np.sqrt(power.sum())/g.n**2


if __name__=='__main__':
    root = Path(sys.argv[1] if len(sys.argv)>1 else 'results')
    with (root/'history.csv').open() as f:
        data = list(csv.DictReader(f))
    rows = []
    for name, material in CASES.items():
        grid = Grid(96,L,material)
        for seed in json.loads((root/'settings.json').read_text())['seeds']:
            for time in (1,2,4,8,12):
                a,sd = predict(grid,seed,time)
                row = next(r for r in data if r['case']==name and
                           int(r['seed'])==seed and float(r['time'])==time)
                rows.append(dict(case=name,seed=seed,time=time,linear=a,actual=row['alignment'],
                                 linear_sd=sd,actual_sd=row['sd']))
    write(root/'linear_response.csv',rows)
