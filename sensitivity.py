"""Rerun paired cases with half the step. Also double grid resolution for one seed."""
import csv
import json
import sys
from pathlib import Path
from study import CASES, L, Grid, initial, integrate, write

if __name__ == '__main__':
    root = Path(sys.argv[1] if len(sys.argv)>1 else 'results')
    seeds = json.loads((root/'settings.json').read_text())['seeds']
    with (root/'history.csv').open() as f:
        reference = {(r['case'], int(r['seed'])): r for r in csv.DictReader(f)
                     if float(r['time']) == 36}
    rows = []
    for n, dt, subset in [(96,.02,seeds), (192,.04,seeds[:1])]:
        for seed in subset:
            c = initial(n,L,seed)
            for name, p in CASES.items():
                count = round(36/dt)
                _, record, _ = integrate(Grid(n,L,p),c,dt,count,count)
                for key in ['alignment','scale','sd']:
                    value = record[-1][key]
                    baseline = float(reference[name,seed][key])
                    rows.append(dict(n=n, dt=dt, case=name, seed=seed, metric=key,
                                     baseline=baseline, refined=value, change=value-baseline))
    write(root/'sensitivity.csv', rows)
