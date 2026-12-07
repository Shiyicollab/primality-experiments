"""Run generation and timing sequentially; all completed cases are resumable."""
import json
from pathlib import Path
import subprocess
import sys
from time import perf_counter
import environment
from run_experiments import DATA, read_jsonl

ROOT = Path(__file__).resolve().parent


def main():
    phase_file=ROOT/'data'/'pipeline_phases.json'
    phases = json.loads(phase_file.read_text()) if phase_file.exists() else []
    for suite in ('large', 'scale'):
        for action in ('generate', 'run'):
            expected={'large':30,'scale':10080}[suite]
            target=DATA/(f'{suite}_inputs.jsonl' if action=='generate' else f'{suite}_gmp_results.jsonl')
            existing=read_jsonl(target)
            if len(existing)==expected and len({r['id'] for r in existing})==expected:
                print(f'SKIP completed phase {suite}/{action}',flush=True)
                continue
            command = [sys.executable, '-B', str(ROOT/'run_experiments.py'),
                       action, '--suite', suite, '--repeats', '3']
            print(f'PHASE {suite}/{action}', flush=True)
            started = perf_counter()
            subprocess.run(command, cwd=ROOT, check=True)
            phases.append({'suite':suite,'action':action,'elapsed_seconds':perf_counter()-started})
            (ROOT/'data'/'pipeline_phases.json').write_text(json.dumps(phases,indent=2))
    print('ALL GENERATION AND TIMING PHASES COMPLETE', flush=True)


if __name__ == '__main__':
    main()
