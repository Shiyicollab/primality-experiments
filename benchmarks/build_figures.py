"""Write vector PGFPlots figures directly from raw benchmark records."""
from collections import Counter
from pathlib import Path
from statistics import median
from math import floor,ceil,log10
import environment
from run_experiments import DATA, read_jsonl

ROOT=Path(__file__).resolve().parent
REPORT=ROOT/'report'
TARGETS=(128,256,512,1024,2048,4096)
PREAMBLE=r'''\documentclass[tikz,border=5pt]{standalone}
\usepackage{pgfplots}
\usepgfplotslibrary{groupplots}
\pgfplotsset{compat=1.18}
\begin{document}\begin{tikzpicture}
'''


def save(name,body):
    (REPORT/(name+'.tex')).write_text(PREAMBLE+body+'\n\\end{tikzpicture}\\end{document}\n',encoding='utf-8')


def coords(pairs):
    return ' '.join(f'({a},{b:.9g})' for a,b in pairs)


def make_scale(scale):
    styles=[('PRIME','det_ms','blue,thick,mark=*','D / prime'),
            ('PRIME','random_ms','teal,thick,mark=square*','R6 / prime'),
            ('COMPOSITE','det_ms','orange,thick,dashed,mark=triangle*','D / composite'),
            ('COMPOSITE','random_ms','red,thick,dashed,mark=diamond*','R6 / composite')]
    for regime,title in [('small_p','Small p, larger n'),('large_p','Large p, n = 1 or 2')]:
        body=r'''\begin{loglogaxis}[width=13cm,height=7.8cm,xlabel={Nominal bit length},
ylabel={Median time (ms)},log basis x=2,xtick={128,256,512,1024,2048,4096},
xticklabels={128,256,512,1024,2048,4096},grid=both,
legend style={at={(0.02,0.98)},anchor=north west,font=\small},legend cell align=left,
title={'''+title+'}]\n'
        for truth,key,style,label in styles:
            points=[]
            for target in TARGETS:
                rows=[r for r in scale if r['regime']==regime and r['target_bits']==target
                      and r['cohort'].startswith('balanced') and r['truth']==truth]
                points.append((target,median(r[key] for r in rows)))
            body+='\\addplot['+style+'] coordinates {'+coords(points)+'};\n\\addlegendentry{'+label+'}\n'
        save('balanced_'+regime,body+'\\end{loglogaxis}')
    for cohort in ('uniform','boundary'):
        body=r'''\begin{loglogaxis}[width=13cm,height=7.8cm,xlabel={Nominal bit length},
ylabel={Time over all inputs (ms)},log basis x=2,xtick={128,256,512,1024,2048,4096},
xticklabels={128,256,512,1024,2048,4096},grid=both,
legend style={at={(0.02,0.98)},anchor=north west,font=\small},legend cell align=left]
'''
        for regime,method,color,mark,label in [
            ('small_p','det_ms','blue','*','D / small p'),
            ('small_p','random_ms','teal','square*','R6 / small p'),
            ('large_p','det_ms','orange','triangle*','D / large p'),
            ('large_p','random_ms','red','diamond*','R6 / large p')]:
            points=[]
            p90=[]
            for target in TARGETS:
                values=sorted(r[method] for r in scale if r['cohort']==cohort
                              and r['regime']==regime and r['target_bits']==target)
                points.append((target,median(values)))
                pos=(len(values)-1)*.9; low=int(pos); high=min(low+1,len(values)-1)
                p90.append((target,values[low]+(pos-low)*(values[high]-values[low])))
            body+=f'\\addplot[{color},thick,mark={mark}] coordinates '+'{'+coords(points)+'};\n'
            body+='\\addlegendentry{'+label+' median}\n'
            body+=f'\\addplot[{color},thin,dotted,forget plot] coordinates '+'{'+coords(p90)+'};\n'
        save('cohort_'+cohort,body+'\\end{loglogaxis}')


def make_pairs(scale):
    max_pairs=max(r['deterministic']['pairs'] for r in scale if r['truth']=='PRIME')
    xmax=max(4,max_pairs)
    body=r'''\begin{axis}[ybar,bar width=9pt,width=13cm,height=7cm,
xlabel={Candidates examined before the prime certificate},ylabel={Prime inputs (percent)},
xtick={'''+','.join(str(i) for i in range(1,xmax+1))+r'''},ymin=0,ymax=105,
legend style={at={(0.98,0.98)},anchor=north east},grid=major]
'''
    for regime,color,label in [('small_p','blue','Small p'),('large_p','orange','Large p')]:
        values=[r['deterministic']['pairs'] for r in scale if r['truth']=='PRIME' and r['regime']==regime]
        counts=Counter(values)
        body+='\\addplot[fill='+color+'!65,draw='+color+'] coordinates {'+coords([(i,100*counts[i]/len(values)) for i in range(1,xmax+1)])+'};\n'
        body+='\\addlegendentry{'+label+'}\n'
    save('prime_pairs',body+'\\end{axis}')


def short_id(r):
    return {'small_p':'S','middle':'M','large_p':'L'}[r['regime']]+str(r['profile'])+('P' if r['truth']=='PRIME' else 'C')


def make_large(large):
    all_times=[t['wall_ns']/1e9 for r in large for ts in r['timings'].values() for t in ts]
    xmin=10**floor(log10(min(all_times))); xmax=10**ceil(log10(max(all_times)))
    combined=(r'\begin{groupplot}[group style={group size=3 by 1,horizontal sep=1.0cm},'
              r'width=6.1cm,height=8.8cm,xmode=log,xlabel={Time (s)},'
              f'xmin={xmin},xmax={xmax},'+r'ymin=0.4,ymax=10.6,grid=both,'
              r'tick label style={font=\small},legend style={at={(0.02,0.02)},anchor=south west,font=\scriptsize},'
              r'legend cell align=left]'+ '\n')
    for regime in ('small_p','middle','large_p'):
        rows=[r for r in large if r['regime']==regime]
        positions=list(range(len(rows),0,-1))
        labels=[short_id(r) for r in rows]
        body=r'''\begin{semilogxaxis}[width=13cm,height=9cm,xlabel={Wall time (s)},
ytick={'''+','.join(map(str,positions))+'},yticklabels={'+','.join(labels)+r'''},
ymin=0.4,ymax=10.6,grid=both,legend style={at={(0.02,0.02)},anchor=south west,font=\small},
legend cell align=left]
'''
        lines=large_plot_lines(rows,positions)
        body+=lines
        save('large_'+regime,body+'\\end{semilogxaxis}')
        title={'small_p':'Small p','middle':'Intermediate','large_p':'Large p'}[regime]
        combined+='\\nextgroupplot[title={'+title+'},ytick={'+','.join(map(str,positions))+'},yticklabels={'+','.join(labels)+'}]\n'+lines
    save('large_all',combined+'\\end{groupplot}')


def large_plot_lines(rows,positions):
    lines=''
    for method,color,offset in [('deterministic','blue',.12),('randomized','red',-.12)]:
        for r,y in zip(rows,positions):
            values=[t['wall_ns']/1e9 for t in r['timings'][method]]
            lines+=f'\\addplot[{color},thick,forget plot] coordinates '+'{'+coords([(min(values),y+offset),(max(values),y+offset)])+'};\n'
    for key,color,offset,mark,label,predicate in [
        ('det_ms','blue',.12,'*','D',lambda r:True),
        ('random_ms','red',-.12,'square*','R6: decided',lambda r:r['randomized']['status']!='INCONCLUSIVE'),
        ('random_ms','red',-.12,'square','R6: undecided',lambda r:r['randomized']['status']=='INCONCLUSIVE')]:
        points=[(r[key]/1000,y+offset) for r,y in zip(rows,positions) if predicate(r)]
        if points:
            lines+=f'\\addplot[{color},only marks,mark={mark}] coordinates '+'{'+coords(points)+'};\n'
        else:
            lines+=f'\\addlegendimage{{{color},only marks,mark={mark}}}\n'
        lines+='\\addlegendentry{'+label+'}\n'
    return lines


def main():
    REPORT.mkdir(exist_ok=True)
    scale=read_jsonl(DATA/'scale_gmp_results.jsonl')
    large=read_jsonl(DATA/'large_gmp_results.jsonl')
    assert len(scale)==10080 and len(large)==30
    make_scale(scale); make_pairs(scale); make_large(large)
    print('Wrote 9 vector figure sources')


if __name__=='__main__':
    main()
