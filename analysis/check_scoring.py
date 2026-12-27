"""Regression test of the unchanged scorer on four historical inputs only."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

from challenge import MONTHS, CONTROLS, ROOT, read, verify_files


def test(root):
    for name in ('december/score.py','analysis/analysis.py','data/2026-11.npz',
                 'data/SHA256SUMS','results/bands.csv'):
        (root/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/name,root/name)
    errors = read('results/baseline_check.csv')
    slopes = read('results/ending_slopes.csv')
    for month in MONTHS[:-1]:
        target = ROOT/'data'/f'{month}.npz'
        subprocess.run([sys.executable,'-B',str(root/'december/score.py'),month,str(target)],
                       cwd=root,stdout=subprocess.PIPE,check=True)
        result = json.loads((root/'build'/f'score-{month}'/'score.json').read_text())
        if (result['month']!=month or
                result['input_sha256']!=hashlib.sha256(target.read_bytes()).hexdigest() or
                [r['control'] for r in result['controls']]!=CONTROLS):
            raise ValueError('Unexpected scope')
        for row in result['controls']:
            c = row['control']
            ref = next(r for r in slopes if r['month']==month and r['ending']=='board' and r['control']==c)
            cells = [r for r in errors if r['month']==month and r['control']==c]
            n = sum(int(r['n']) for r in cells)
            if n!=row['games'] or len(cells)!=row['bins'] or abs(float(ref['slope'])-row['upset_slope'])>1e-10:
                raise ValueError('Historical support or slope mismatch')
            for col,key in [('jointS','joint_mae'),('flatS','pooled_mae')]:
                expected = sum(float(r[col])*int(r['n']) for r in cells)/n
                if not abs(expected-row[key])<=1e-10:
                    raise ValueError('Historical error mismatch')
        print(month,'All six controls match historical support, slopes and dispersion errors.')


if __name__=='__main__':
    verify_files()
    with tempfile.TemporaryDirectory() as folder:
        test(Path(folder))
