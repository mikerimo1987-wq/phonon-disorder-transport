"""Checks cross-file identities and regression targets for the published experiment."""
from pathlib import Path
import sys
import numpy as np
from chain.transport import conductance
from crossover import first_upward

root = Path(sys.argv[1] if len(sys.argv)>1 else 'results')


def data(name):
    return np.atleast_1d(np.genfromtxt(root/(name+'.csv'),names=True,delimiter=',',
                                      dtype=None,encoding='utf8'))


samples,summary = data('samples'),data('summary')
spec = np.load(root/'spectra.npz')
assert len(samples)==2275 and len(summary)==105
assert np.all((samples['ratio']>=0)&(samples['ratio']<=1+1e-10))
for row in summary:
    selection = np.ones(len(samples),dtype=bool)
    for key in ['n','order','theta']:
        selection &= samples[key]==row[key]
    assert selection.sum()==row['count']
    np.testing.assert_allclose(samples['ratio'][selection].mean(),row['mean'])
    name = f"{row['order']}_{row['n']}"
    tau = spec[name]
    assert np.all(spec[name+'_typical']<=tau+1e-12)
    g = conductance(tau,row['theta'])/conductance(np.ones_like(tau),row['theta'])
    assert abs(g-row['mean']) < 1e-12
bands = data('bands')
np.testing.assert_allclose(bands['low']+bands['middle']+bands['high'],bands['average'],atol=1e-12)
root_est = first_upward(bands['theta'],bands['average'][None,:])[0]
assert .34<root_est<.36 and abs(root_est-data('threshold')['estimate'][0])<1e-12
assert data('threshold')['missing'][0]==0
res = data('resonance')
for n in np.unique(res['n']):
    z = res[(res['n']==n)&(res['order']=='dimer')]
    assert np.ptp(z['transmission'])<1e-10
q = data('quadrature')
assert max(abs(q['ratio'][q['bins']==4096]-q['ratio'][q['bins']==16384])) < .001
print('Verified 2,275 sample records, 105 averages, resonance invariance, band sums and crossover.')
