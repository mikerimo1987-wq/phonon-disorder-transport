"""From a clean checkout, run the full workflow without overwriting reference data."""
from pathlib import Path
from subprocess import run
import sys

if __name__ == '__main__':
    out = Path('reproduced')
    if out.exists() and any(out.iterdir()):
        raise SystemExit('Move the previous reproduced directory before running again.')
    run([sys.executable,'-m','unittest','discover','-v'],check=True)
    for stage in ['study','crossover','verify','figures']:
        run([sys.executable,stage+'.py',str(out)],check=True)
    for stage in ['experiments','inference','audit','charts','report']:
        run([sys.executable,'-m','advanced.'+stage,str(out)],check=True)
