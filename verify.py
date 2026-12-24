"""Audit reference or regenerated outputs without re-running the ensemble."""
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.fft import rfft2
from study import CASES, Grid, L

root = Path(sys.argv[1] if len(sys.argv)>1 else 'results')
settings = json.loads((root/'settings.json').read_text())


def rows(file):
    with (root/(file+'.csv')).open() as f:
        return list(csv.DictReader(f))


history = rows('history')
for name, p in CASES.items():
    for seed in settings['seeds']:
        run = [r for r in history if r['case']==name and int(r['seed'])==seed]
        assert [float(r['time']) for r in run]==list(range(37))
        assert all(0<float(r['low'])<=float(r['high'])<1 for r in run)
        assert max(abs(float(r['mean'])-.5) for r in run)<1e-12
        assert max(float(r[k]) for r in run for k in ('max_drift','max_rise'))<1e-12
        assert np.all(np.diff([float(r['energy']) for r in run])<1e-12)
        if seed==settings['seeds'][0]:
            with np.load(root/'fields.npz') as file:
                for t in [4,12,36]:
                    c = file[f'{name}_{t}']
                    for key,val in Grid(96,L,p).diagnostics(c,rfft2(c)).items():
                        assert abs(float(run[t][key])-val)<1e-10
rates = rows('dispersion')
assert len(rates)==72
assert max(abs(float(r['measured'])-float(r['discrete'])) for r in rates)<1e-6
assert len(rows('sensitivity'))==12*(1+len(settings['seeds']))
assert len(rows('contrasts'))==36
assert len(rows('refinement'))==10
assert len(rows('linear_response'))==20*len(settings['seeds'])
print('All saved-data checks passed.')
