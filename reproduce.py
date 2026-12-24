"""Rebuild in a separate directory, then audit."""
import sys
import subprocess
from pathlib import Path

if __name__ == '__main__':
    target = Path('reproduced')
    if target.exists() and any(target.iterdir()):
        raise SystemExit('Move the existing reproduced directory before starting a new run.')
    for program in ['study','sensitivity','angular','publish','explorer','verify']:
        args = ['--out'] if program=='study' else []
        subprocess.run([sys.executable,program+'.py',*args,str(target)],check=True)
