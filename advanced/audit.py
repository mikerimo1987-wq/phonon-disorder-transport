"""Consistency checks on the released ensemble data and uncertainty estimates."""
import sys
from pathlib import Path
import numpy as np
from advanced.inference import read
from crossover import first_upward


def audit(root):
    out = root/'extended'
    def check(ok, message):
        if not ok:
            raise ValueError(message)
    z = np.load(out/'paired_curves.npz')
    curves = z['values'].reshape(40,24,241)
    table = read(out,'map')
    means = read(out,'thermal_curves')
    np.testing.assert_allclose(curves.mean(1).ravel(),means['difference'],atol=1e-12)
    np.testing.assert_allclose(curves.std(1,ddof=1).ravel()/np.sqrt(24),means['sem'],atol=1e-12)
    np.testing.assert_allclose(first_upward(z['theta'],curves.mean(1)),table['root'])
    edge = read(out,'edge')
    check(edge[0]['missing']==1500-table[-1]['found'],'Inconsistent censor counts')
    check(np.all(edge['missing']>=edge['missing_positive_limit']),'Invalid tail')
    for name,key in [('defect_changes','difference'),('slopes','slope')]:
        rows = read(out,name)
        check(np.all(rows['lower']-1e-12 <= rows[key]) and
              np.all(rows[key] <= rows['upper']+1e-12),'Reference interval check: '+name)
    raw = read(out,'defects')
    for row in read(out,'defect_changes'):
        actual = raw[row['metric']][raw['broken']==row['broken']]
        np.testing.assert_allclose(row['mean'],actual.mean())
    check(len(read(out,'attenuation'))==3456,'Missing length data')
    modes = read(out,'modes')
    check(len(modes)==4352,'Missing mode data')
    check(np.all((modes['pr']>=1/128)&(modes['pr']<=1)),'Invalid participation')
    rg = read(out,'root_grid')
    baseline = rg[(rg['bins']==4096)&(rg['step']==.002)]
    np.testing.assert_allclose(baseline['root'],read(root,'threshold')['estimate'])
    print('Extended data checks passed.')


if __name__=='__main__':
    audit(Path(sys.argv[1] if len(sys.argv)>1 else 'results'))
