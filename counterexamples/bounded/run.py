"""Run each enlarged range independently, with the same decision flow."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parent
CASES=('rectangle','all_k','number_bound')


def write(path,value):
    path.write_text(json.dumps(value,indent=2),encoding='utf-8')


def worker(args):
    from classify import classify
    start=time.perf_counter()
    scan_dir=args.output/'scan'
    scan_dir.mkdir()
    command=[args.pwsh,'-NoProfile','-File',str(ROOT/'scan.ps1'),'-Case',args.case,
             '-OutputDirectory',str(scan_dir),'-Threads',str(args.workers)]
    if args.small_check:command.append('-SmallCheck')
    subprocess.run(command,check=True,cwd=ROOT)
    classification=classify(scan_dir,args.workers)
    scan=json.loads((scan_dir/'scan_summary.json').read_text())
    counts=classification['counts']
    assert scan['previous_zero']==classification['classified']
    assert scan['trace_zero']==scan['direct_certificates']+classification['classified']
    result={'case':args.case,'workers':args.workers,'small_check':args.small_check,
            'independent_from_scratch':True,'reused_results':[],
            'scan':scan,'classification':classification,
            'counterexamples':counts.get('COMPOSITE',0),'conditional_outputs':counts.get('COMPOSITE_ERH',0),
            'worker_seconds':time.perf_counter()-start}
    write(args.output/'case_summary.json',result)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case',choices=(*CASES,'all'),default='all')
    parser.add_argument('--workers',type=int,default=12)
    parser.add_argument('--output',type=Path,default=ROOT/'results/main')
    parser.add_argument('--pwsh',default=shutil.which('pwsh'))
    parser.add_argument('--small-check',action='store_true')
    parser.add_argument('--worker',action='store_true',help=argparse.SUPPRESS)
    args=parser.parse_args()
    if not args.pwsh:parser.error('PowerShell 7.4+ is required')
    if not 1<=args.workers<=64:parser.error('workers must be between 1 and 64')
    args.output=args.output.resolve()
    if args.worker:
        worker(args)
        return
    args.output.mkdir(parents=True,exist_ok=False)
    source_names=('ParallelScanner.cs','TraceArithmetic.cs','scan.ps1','primality.py','classify.py','run.py')
    processor=platform.processor()
    try:
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as key:
            processor=winreg.QueryValueEx(key,'ProcessorNameString')[0].strip()
    except (ImportError,OSError):pass
    metadata={'date':'2026-12-03','python':sys.version,'platform':platform.platform(),
              'processor':processor,'logical_processors':os.cpu_count(),'workers_per_case':args.workers,
              'cases_run_sequentially':True,'random_seed':20261130,
              'source_sha256':{n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in source_names},
              'timing_includes':'fresh worker and PowerShell startup, compilation, all scanning and classification, result file writing',
              'timing_excludes':'code development, independent post-run verification, reporting and packaging'}
    write(args.output/'session.json',metadata)
    records=[]
    for name in (CASES if args.case=='all' else (args.case,)):
        directory=args.output/name
        directory.mkdir()
        command=[sys.executable,str(Path(__file__).resolve()),'--worker','--case',name,
                 '--output',str(directory),'--workers',str(args.workers),'--pwsh',args.pwsh]
        if args.small_check:command.append('--small-check')
        started=datetime.now(timezone.utc).isoformat()
        print(json.dumps({'started':name,'utc':started,'workers':args.workers}),flush=True)
        with (directory/'runtime.log').open('w',encoding='utf-8') as log:
            start=time.perf_counter()
            subprocess.run(command,stdout=log,stderr=subprocess.STDOUT,check=True,cwd=ROOT)
            elapsed=time.perf_counter()-start
        timing={'case':name,'started_utc':started,'ended_utc':datetime.now(timezone.utc).isoformat(),
                'end_to_end_seconds':elapsed,'independent_run':True,'workers':args.workers}
        write(directory/'timing.json',timing)
        summary=json.loads((directory/'case_summary.json').read_text())
        records.append({'timing':timing,'summary':summary})
        write(args.output/'experiment_results.json',{'session':metadata,'cases':records})
        print(json.dumps({'finished':name,'seconds':elapsed,'admissible':summary['scan']['admissible'],
                          'terminal_zero':summary['scan']['trace_zero'],'both_zero':summary['scan']['previous_zero'],
                          'counterexamples':summary['counterexamples']}),flush=True)


if __name__=='__main__':main()
