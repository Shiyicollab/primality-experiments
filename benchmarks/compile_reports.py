"""Compile all figure PDFs and both reports with installed TeX tools."""
from pathlib import Path
import subprocess

ROOT=Path(__file__).resolve().parent
REPORT=ROOT/'report'


def latex(engine,name):
    result=subprocess.run([engine,'-interaction=nonstopmode','-halt-on-error',name+'.tex'],
                          cwd=REPORT,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,
                          encoding='utf-8',errors='replace')
    if result.returncode:
        print(result.stdout[-8000:])
        raise SystemExit(result.returncode)
    print('Compiled '+name,flush=True)


def main():
    for name in ['balanced_small_p','balanced_large_p','cohort_uniform','cohort_boundary',
                 'prime_pairs','large_small_p','large_middle','large_large_p','large_all']:
        latex('pdflatex',name)
    for _ in range(2):
        latex('xelatex','experiment_report_zh')
        latex('pdflatex','experimental_section_standalone')


if __name__=='__main__':
    main()
