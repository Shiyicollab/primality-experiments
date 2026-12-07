"""Build detailed Chinese documentation and an insertable English section.

Every reported count and timing is read from the saved measurements.  This
script creates TeX, not measurements.  See compile_reports.py for compilation.
"""
from collections import Counter
import csv
import json
from pathlib import Path
from statistics import mean, median
import environment
from run_experiments import DATA, read_jsonl
from build_figures import short_id

ROOT=Path(__file__).resolve().parent
REPORT=ROOT/'report'
TABLES=ROOT/'tables'
TARGETS=(128,256,512,1024,2048,4096)
REGIMES=('small_p','middle','large_p')
ZH={'small_p':'小 $p$、大 $n$','middle':'中间型','large_p':'大 $p$、小 $n$'}
EN={'small_p':'Small $p$, large $n$','middle':'Intermediate','large_p':'Large $p$, small $n$'}


def esc(s):
    return str(s).replace('_',r'\_').replace('%',r'\%')


def num(v,places=3):
    return '--' if v is None or v=='' else f'{float(v):,.{places}f}'


def table(headers,rows,caption,align=None):
    align=align or 'r'*len(headers)
    return ('\\begin{table}[htbp]\\centering\\small\n'
            '\\setlength{\\tabcolsep}{5pt}\n\\begin{tabular}{'+align+'}\\toprule\n'
            +' & '.join(headers)+r' \\\midrule'+'\n'
            +'\n'.join(' & '.join(str(v) for v in row)+r' \\' for row in rows)
            +'\n\\bottomrule\\end{tabular}\n\\caption{'+caption+'}\n\\end{table}\n')


def figure(name,caption,width='.91'):
    return ('\\begin{figure}[htbp]\\centering\n\\includegraphics[width='+width
            +'\\textwidth]{'+name+'.pdf}\n\\caption{'+caption+'}\n\\end{figure}\n')


def load_csv(name):
    with (TABLES/name).open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def composite_search_sections(suites):
    """Explain saved candidate counts; do not execute either tested algorithm."""
    stats=[]
    labels={'small':('小参数穷举','Small exhaustive'),
            'scale':('规模与分层','Scale'), 'large':('大整数','Large')}
    for suite,rows in suites.items():
        group=[r for r in rows if r['truth']=='COMPOSITE']
        values=[r['deterministic']['pairs'] for r in group]
        positive=[k for k in values if k>0]
        hist=Counter(values)
        assert all(r['deterministic']['status']=='COMPOSITE' for r in group)
        assert hist[0]==sum(r['deterministic']['branch'] in ('D03_FACTOR_3','D06_SCALAR')
                            for r in group)
        stats.append({'suite':suite,'count':len(values),'zero':hist[0],'one':hist[1],
                      'more':sum(k>1 for k in values),'max':max(values),
                      'entered':len(positive),'all_mean':mean(values),
                      'entered_mean':mean(positive),'hist':hist})
    assert [(r['count'],r['zero'],r['one'],r['more'],r['max']) for r in stats]==[
        (17725,11099,6615,11,194),(8414,4460,3954,0,1),(15,3,12,0,1)]
    count_rows=lambda language: [
        [labels[r['suite']][language],*[f"{r[k]:,}" for k in ('count','zero','one','more','max')]]
        for r in stats]
    count_zh=table(['样本','合数实例数','0 对','1 对','$>1$ 对','最多对数'],
        count_rows(0),'确定性算法判出合数前访问的候选对数。每个 $(N,p)$ 参数实例只计一次；0 对、1 对和超过 1 对三列之和等于合数实例数。','lrrrrr')
    means_zh=table(['样本','全部合数均值','进入搜索数','搜索内均值'],
        [[labels[r['suite']][0],num(r['all_mean'],5),f"{r['entered']:,}",num(r['entered_mean'],5)] for r in stats],
        '两种平均搜索对数的分母不同：全部合数均值包含 0 对实例；搜索内均值仅对实际进入候选循环的合数取平均。均值单位为对，进入搜索数的单位为实例。','lrrr')
    small=stats[0]
    longer=', '.join(str(k) for k in sorted(small['hist']) if k>2)
    longer_zh='、'.join(str(k) for k in sorted(small['hist']) if k>2)
    assert all(small['hist'][k]==1 for k in small['hist'] if k>2)
    counts_zh=r'''\FloatBarrier
\subsection{合数输入的搜索对数}\label{sec:composite-search}
令 $K$ 表示确定性算法在返回合数前实际访问的候选 $(a,b)$ 对数。
这一计数包含被后续检查跳过的候选；它与执行候选筛选模幂的次数不同。
三次计时重放相同路径，每个参数实例只统计一次 $K$，不把三遍的对数相加。
\begin{itemize}
\item \textbf{0 对（$K=0$）}：尚未进入候选循环，就通过 $3\mid N$ 的检查
或 $s=2$ 时的标量同余检查判出合数。0 对不表示耗时为零，预检查仍然需要计算。
\item \textbf{1 对（$K=1$）}：处理第一对候选时，通过非平凡范数 gcd
或构造后的证书验证失败判出合数；这一对本身计入 $K$。
\item \textbf{超过 1 对（$K>1$）}：前面的候选被跳过，继续搜索后才得到合数结论。
这表示实际访问了多对候选，不表示每一对都进入最终证书验证，也不表示搜索已经耗尽。
\end{itemize}
'''+count_zh+means_zh+f'''
小参数穷举中，只有 {small['more']} 个合数实例访问超过一对候选：
搜索 2 对的有 {small['hist'][2]} 例；其余各例分别搜索 {longer_zh} 对。
规模与分层样本中，全部 {stats[1]['entered']:,} 个进入搜索的合数都在第一对退出；
大整数中，{stats[2]['zero']} 例在搜索前退出，另 {stats[2]['one']} 例均在第一对退出。
三套样本的搜索耗尽出口均为 0 次。这是所测样本的观察结果，不是对一般合数搜索长度的保证。
'''+r'''
逐例数据的 \texttt{pairs} 列保存 $K$，\texttt{power\_tests} 列保存候选筛选模幂次数，
\texttt{det\_branch} 列保存最终出口。下面的出口表与候选对数表统计同一批合数，不能将两表的实例数相加。
\FloatBarrier
'''
    worst=max((r for r in suites['small'] if r['truth']=='COMPOSITE'),
              key=lambda r:r['deterministic']['pairs'])
    assert (worst['N'],worst['p'],worst['n'],worst['s'],worst['R'])==(1693999,11,2,4,875)
    det=worst['deterministic']
    assert (det['pairs'],det['power_tests'],det['H'],det['a'],det['b'],det['factor'])==(194,193,470,-470,-277,251)
    example_zh=r'''\clearpage
\subsection{为什么一个合数需要搜索 194 对}
小参数穷举中搜索最多的合数为
\[
N=1693999=17\cdot251\cdot397,\qquad (p,n,s,R)=(11,2,4,875).
\]
此时 $F=1936$、$B(F)=11615$，满足 $0<R<B(F)$ 及互素条件。
确定性搜索上界为 $H=470$；枚举顺序是先固定 $a=-H$，再令 $b$ 从 $-H$ 开始递增。
因此，前 193 对依次为
\[
(-470,-470),\ (-470,-469),\ \ldots,\ (-470,-278),
\]
第 194 对恰好是 $(-470,-277)$。

保存的记录显示 \texttt{pairs}=194、\texttt{power\_tests}=193。
结合算法的控制流程，前 193 对的范数均与 $N$ 互素，且全部在
\[
\xi^E=1,\qquad \xi=a+b\sqrt3,\qquad
E=(N^2-1)/p=260875692000
\]
这一候选筛选处被跳过，没有进入最终证书验证。
这里连续跳过候选有具体的代数原因：模 17 时，3 为非平方，局部二次代数是
$\mathbb F_{17^2}$，其单位群阶为 $17^2-1=288$；模 251 和模 397 时，3 为平方，
局部代数分别分裂为两个相应素域的直积，其单位群指数分别为 250 和 396。
由于 $288\mid E$、$250\mid E$、$396\mid E$，再由中国剩余定理，
所有范数与 $N$ 互素的 $\xi$ 都满足 $\xi^E=1$。
所以在这一输入上，可逆候选会持续被该筛选跳过。

处理第 194 对时，先算范数就得到
\[
a^2-3b^2=(-470)^2-3(-277)^2=-9287=-37\cdot251,
\qquad \gcd(-9287,1693999)=251.
\]
这给出了真因子，算法在第 15 行返回合数，不再对这一候选执行筛选模幂。
该输入的完整候选方框共有 $(2H+1)^2=885481$ 对，而实际只访问 194 对，
所以它是通过非平凡 gcd 提前退出，并未穷尽搜索。
这个例子说明：素数往往很快取得证书，并不能据此断言每个合数也只需检查一两对。
\FloatBarrier
'''
    count_en=table(['Corpus','Composites','$K=0$','$K=1$','$K>1$','Max. $K$'],
        count_rows(1),'Candidate pairs visited by Algorithm 2 before declaring a composite. '
        'The three count columns partition the composite instances; each parameter instance is counted once.','lrrrrr')
    counts_en=r'''\FloatBarrier
\subsection{Search lengths on composite inputs}
Let $K$ count every candidate pair $(a,b)$ visited before the deterministic
composite decision, including candidates subsequently skipped.
The repeated timings use the same path and do not multiply this count.
For $K=0$, the decision occurs before the pair loop, through $3\mid N$ or
the scalar check for $s=2$; these checks still incur computational cost.
For $K=1$, the first pair gives a proper norm gcd or fails the final certificate
verification. For $K>1$, earlier candidates are skipped before a later pair
provides a composite decision; this does not mean the search is exhausted.
'''+count_en+f'''
The mean values of $K$ over all composites are
{num(stats[0]['all_mean'],5)}, {num(stats[1]['all_mean'],5)} and {num(stats[2]['all_mean'],5)}
for the small, scale and large corpora, respectively.
Conditioning on actual entry into the loop gives {stats[0]['entered']:,},
{stats[1]['entered']:,} and {stats[2]['entered']:,} instances, with means
{num(stats[0]['entered_mean'],5)}, {num(stats[1]['entered_mean'],5)} and {num(stats[2]['entered_mean'],5)}.
Only {small['more']} small-corpus composites need more than one pair:
{small['hist'][2]} need two pairs, and one each needs ${longer}$ pairs.
Every scale or large composite entering the loop exits on its first pair.
None exhausts the candidate range. These are observations on the specified
corpora, not a constant-search guarantee for general composites.
'''+r'''
The per-input columns \texttt{pairs}, \texttt{power\_tests} and
\texttt{det\_branch} retain the candidate count, candidate-screening power
count and final exit, respectively.

The largest composite search occurs at
\[
N=1693999=17\cdot251\cdot397,\qquad (p,n,s,R)=(11,2,4,875),\quad H=470.
\]
The first 193 pairs have $a=-470$ and $b=-470,\ldots,-278$.
All have invertible norm and are skipped because $\xi^E=1$, where
$\xi=a+b\sqrt3$ and $E=(N^2-1)/11=260875692000$.
Indeed, the local quadratic-algebra unit groups at 17, 251 and 397 have
exponents 288, 250 and 396, respectively, all dividing $E$.
The algebra at 17 is a quadratic field, whereas at 251 and 397 it splits
as a product of two prime fields. The Chinese remainder theorem therefore
gives $\xi^E=1$ for every candidate with invertible norm.
At the 194th pair $(-470,-277)$,
\[
a^2-3b^2=-9287=-37\cdot251,\qquad \gcd(a^2-3b^2,N)=251,
\]
so line 15 returns COMPOSITE before another screening power is performed.
The record has 194 visited pairs and 193 screening powers, out of a full
box of $(2H+1)^2=885481$ pairs. This is an early proper-factor exit,
not search exhaustion.
\FloatBarrier
'''
    return counts_zh,example_zh,counts_en


def main():
    suites={s:read_jsonl(DATA/f'{s}_gmp_results.jsonl') for s in ('small','scale','large')}
    assert [len(suites[s]) for s in suites]==[20129,10080,30]
    assert json.loads((DATA/'verification.json').read_text())['status']=='PASS'
    composite_counts_zh,composite_example_zh,composite_en=composite_search_sections(suites)
    summary=json.loads((TABLES/'summary.json').read_text())
    env=json.loads((DATA/'environment.json').read_text())
    followup=json.loads((DATA/'timing_followup.json').read_text())
    assert followup['outputs_identical']
    detailed=load_csv('scale_cohorts_detailed.csv')
    families=load_csv('scale_families.csv')
    large_summary=load_csv('large_regime_summary.csv')
    composite_comparison=load_csv('large_composite_comparison.csv')
    small_families=load_csv('small_families.csv')
    small_by_p=load_csv('small_summary_by_p.csv')
    scale,large=suites['scale'],suites['large']
    assert all(r['reference_evidence']['method']=='strong_MR_witness'
               and r['sampling_method']=='uniform_R_conditioned_on_compositeness'
               for r in large if r['truth']=='COMPOSITE')
    scale_by_id={r['id']:r for r in scale}
    for r in followup['records']:
        assert r['original_det_ms']==scale_by_id[r['id']]['det_ms']
        assert r['original_random_ms']==scale_by_id[r['id']]['random_ms']
    example=next(r for r in scale if r['p']==5 and r['s']==2 and r['target_bits']==128)
    edge=sorted([r for r in scale if r['family_id']==example['family_id'] and r['cohort']=='boundary'],key=lambda r:r['B']-r['R'])
    all_rows=sum(suites.values(),[])
    all_primes=[r for r in all_rows if r['truth']=='PRIME']
    scale_primes=[r for r in scale if r['truth']=='PRIME']
    d_total=sum(r['det_ms'] for r in large)/1000
    r_total=sum(r['random_ms'] for r in large)/1000
    actual=sum(t['wall_ns'] for r in large for ts in r['timings'].values() for t in ts)/1e9
    c_all=next(r for r in composite_comparison if r['regime']=='all')
    composite_time_table=table(['合数类型','例数',r'$\sum D_i$/秒',r'$\sum R_i$/秒','D 较快例数','随机未定数'],
        [[ZH.get(r['regime'],'合计'),r['inputs'],num(r['det_total_median_seconds']),
          num(r['random_total_median_seconds']),r['det_faster_inputs'],r['random_undecided']]
         for r in composite_comparison],
        '十五个大合数单独比较。时间为逐例三遍中位数之和；D 较快例数比较同一输入的两个中位时间。随机未定是输出状态，不能当作已完成合数判定。','lrrrrr')
    random_faster_primes=sum(r['random_ms']<r['det_ms'] for r in large if r['truth']=='PRIME')
    spreads=[]
    for r in large:
        for method in ('deterministic','randomized'):
            values=[t['wall_ns']/1e9 for t in r['timings'][method]]
            spreads.append((max(values)/min(values),r,method,min(values),max(values)))
    spread=max(spreads,key=lambda item:item[0])
    recommendation_zh=r'''\subsection{大整数的算法选择}
'''+composite_time_table+f'''
按逐例中位时间比较，确定性算法在 {c_all['det_faster_inputs']} 个大合数上耗时更短，
随机六次在 {c_all['random_faster_inputs']} 个上耗时更短。
但两者的完成状态不同：确定性算法在 {c_all['det_composite_outputs']} 例上明确判出合数，
随机算法有 {c_all['random_undecided']} 例在六次后仍未定。
因此，较短的未定运行时间不能解释成较快地完成了合数判定。
这批大合数中，{sum(r['truth']=='COMPOSITE' and r['deterministic']['pairs']==0 for r in large)} 例在进入数对搜索前退出，
{sum(r['truth']=='COMPOSITE' and r['deterministic']['pairs']==1 for r in large)} 例处理第一对候选就得到合数结论；
这有助于解释确定性算法在多数实例上的时间表现，但不意味着一次候选处理与一次随机尝试具有相同成本。
十五个大素数中，随机算法在 {random_faster_primes} 例上的时间短于确定性算法，
这也说明素数与合数应分开讨论。
'''+r'''
对于本文参数族中\textbf{要求明确判定结果}的大整数，在论文的 ERH 假设及适用条件下，
在所比较的两种程序中可以优先考虑确定性算法作为最终判定程序。
该建议结合了本批大合数的判定结果和算法的完整性保证；
它不是“所有大整数上确定性算法都更快”的结论。
若关注素数输入上快速获得证书，随机算法在本批数据中仍有时间优势。
处理器核心与频率未固定，图中给出的三遍最小至最大时间也显示实际运行波动，
所以不据这些有限样本给出普遍的固定加速倍数。
'''+f'''例如，输入 {short_id(spread[1])} 的
{'确定性' if spread[2]=='deterministic' else '随机'}算法三遍时间从 {num(spread[3])} 秒到 {num(spread[4])} 秒，
最大值与最小值之比为 {num(spread[0],2)}；这三遍使用相同输入和相同的算法路径。
因此，时间上的差异不能全部归因于参数结构或算术工作量。
'''
    eq=r'''\[
N=FR-1,\qquad F=2^sp^n,\qquad
B(F)=\begin{cases}6F-1,&F\equiv1\pmod3,\\6F-5,&F\equiv2\pmod3.\end{cases}
\]
'''
    design_counts=table(['目标位数 $t$','小 $p$ 家族','大 $p$ 家族','家族合计','普通抽样','分层平衡','边界','总输入'],
        [[b,20,10,30,900,540,240,1680] for b in TARGETS]+[['合计',120,60,180,5400,3240,1440,10080]],
        '规模实验的设计数量。每个家族固定 $(p,n,s)$，改变 $R$ 得到 56 个输入。','rrrrrrrr')
    design_types=table(['参数类型','家族数','普通随机','分层平衡','边界','总输入'],
        [[r'小 $p$',120,3600,2160,960,6720],[r'大 $p$、小 $n$',60,1800,1080,480,3360]],
        '参数类型与选样方式是两个层次：每一种参数类型都包含普通随机、分层平衡和边界三部分。','lrrrrr')
    profile_rows=[[1,8192,2,r'$[F/4,F/2)$','P+C',5,1],
                  [2,8192,3,r'$[F,2F)$','P+C',17,2],
                  [3,16384,4,r'$[F/4,F/2)$','P+C',101,1],
                  [4,16384,8,r'$[5F,B)$','P+C',7,2],
                  [5,16384,3,r'$[F,2F)$','P',31,3],
                  [6,32768,3,r'$[5F,B)$','C',13,2]]
    profiles=table(['配置','目标位数',' $s$',' $R$ 区间','实例','小 $p$ 组的 $p$','大 $p$ 组的 $n$'],profile_rows,
                   '每一类大整数使用相同的六种配置。P+C 表示同一家族各选一个素数和一个合数，故每类有 $2+2+2+2+1+1=10$ 个输入。','rrrlcrr')
    def interval(values):
        return str(min(values))+'--'+str(max(values))
    ranges=table(['大整数类型',r'$\ell_p$ 范围',r'$n$ 范围',r'$\ell_N$ 范围'],
        [[ZH[regime],interval([r['p'].bit_length() for r in large if r['regime']==regime]),
          interval([r['n'] for r in large if r['regime']==regime]),
          interval([r['bits'] for r in large if r['regime']==regime])] for regime in REGIMES],
        '本次实际选到的参数范围。中间型同时在 $p$ 的大小和指数 $n$ 上位于另外两类之间。','lrrr')
    overview_rows=[]
    for key,name in [('small','小参数穷举'),('scale','规模与分层'),('large','大整数')]:
        item=summary[key]
        overview_rows.append([name,f'{item["inputs"]:,}',f'{item["prime_inputs"]:,}',f'{item["composite_inputs"]:,}',
            f'{item["bit_range"][0]}--{item["bit_range"][1]}',num(item['prime_pairs_mean']),item['prime_pairs_max']])
    overview=table(['样本','输入数','素数','合数','实际二进制位','素数平均对数','素数最多'],overview_rows,
                   '三套数据概览。三部分分别统计，计数单位均为 $(N,p)$ 参数实例。','lrrrrrr')
    branch_keys=[('D03_FACTOR_3',3,r'$3\mid N$'),('D06_SCALAR',6,'标量同余失败'),
                 ('D15_NORM_GCD',15,'范数 gcd 给出真因子'),('D25_VERIFY_FAIL',25,'构造后的证书验证失败'),
                 ('D30_EXHAUSTED',30,'穷搜耗尽')]
    branch_rows=[]
    for key,line,label in branch_keys:
        counts=[summary[s]['deterministic_branches'].get(key,0) for s in suites]
        branch_rows.append([line,label,*[f'{x:,}' for x in counts],f'{sum(counts):,}'])
    branches=table(['行号','合数出口','小参数','规模','大整数','合计'],branch_rows,
                   '确定性算法的合数出口。一个实例只进入其中一个最终出口，五行之和等于合数实例数。','rlrrrr')
    scale_branches=table(['行号','合数出口','普通随机','分层平衡','边界'],
        [[line,label,*[sum(r['cohort'].startswith(cohort) and r['deterministic']['branch']==key for r in scale)
                       for cohort in ('uniform','balanced','boundary')]] for key,line,label in branch_keys],
        '规模实验按选样方式分开的合数出口。每列只数该组中的合数；逐列求和应等于对应耗时表中的合数总数。','rlrrr')
    pair_rows=[]
    for regime in ('small_p','large_p'):
        values=[r['deterministic']['pairs'] for r in scale_primes if r['regime']==regime]
        pair_rows.append([ZH[regime],len(values),num(mean(values)),num(median(values),0),max(values),
                          values.count(1),num(100*values.count(1)/len(values),2)+r'\%'])
    pairs_table=table(['规模家族类型','素数数','平均对数','中位数','最多','第一对成功数','第一对成功比例'],pair_rows,
                     '规模实验中的素数搜索量。候选对数包含所有访问过的 $(a,b)$，不是只数通过初筛的候选。','lrrrrrr')
    def cohort_table(cohort,language='zh',regime='all'):
        rows=[r for r in detailed if r['cohort']==cohort and r['regime']==regime]
        values=[[r['target_bits'],r['primes'],r['composites'],num(r['prime_det_median_ms']),
                 num(r['prime_random_median_ms']),num(r['composite_det_median_ms']),
                 num(r['composite_random_median_ms']),r['prime_random_undecided'],r['composite_random_undecided']] for r in rows]
        names={'uniform':'普通随机输入','balanced':'分层平衡输入','boundary':'边界输入'}
        cap=(names[cohort]+'的判定结果与耗时，时间单位毫秒。$U_P$、$U_C$ 已包含在 $m_P$、$m_C$ 中。'
             if language=='zh' else cohort.capitalize()+' corpus: counts and median times in milliseconds. '
             '$U_P,U_C$ are subsets of $m_P,m_C$, not additional inputs.')
        return table([r'$t$',r'$m_P$',r'$m_C$',r'$D_P$',r'$R_P$',r'$D_C$',r'$R_C$',r'$U_P$',r'$U_C$'],values,cap)
    actual_ranges=[]
    for target in TARGETS:
        row=[target]
        for cohort in ('uniform','balanced','boundary'):
            item=next(r for r in detailed if r['regime']=='all' and r['cohort']==cohort and int(r['target_bits'])==target)
            row.append(item['bits_min']+'--'+item['bits_max'])
        actual_ranges.append(row)
    bit_ranges=table(['目标 $t$','普通组实际位数','平衡组实际位数','边界组实际位数'],actual_ranges,
        '每一目标规模下实际输入的二进制位数范围。目标规模定位与实际位数分别记录。')
    def large_table(regime,language='zh'):
        rows=[]
        for r in large:
            if r['regime']!=regime:
                continue
            out={'PRIME':'P','COMPOSITE':'C','INCONCLUSIVE':'U'}[r['randomized']['status']]
            rows.append([short_id(r),r['bits'],r['p'].bit_length(),r['n'],r['s'],
                         'P' if r['truth']=='PRIME' else 'C',r['deterministic']['pairs'],
                         int(r['deterministic']['branch'][1:3]),
                         num(r['det_ms']/1000),num(r['random_ms']/1000),str(r['randomized']['trials'])+'/'+out])
        cap=(ZH[regime]+r'的十个大整数：$\ell_N,\ell_p$ 是 $N,p$ 的二进制位数；耗时单位秒。末列为随机尝试数/输出，U 表示六次后仍未定。'
             if language=='zh' else EN[regime]+': ten large inputs. Times are in seconds; the last column gives trials/output. U means inconclusive.')
        return table(['ID',r'$\ell_N$',r'$\ell_p$',r'$n$',r'$s$','真值' if language=='zh' else 'Truth',
                      '对数' if language=='zh' else 'Pairs','出口' if language=='zh' else 'Line',
                      'D/s','R6/s','次数/输出' if language=='zh' else 'Trials/out'],rows,cap,'lrrrrcrrrrc')
    totals_rows=[]
    for regime in REGIMES:
        row=next(r for r in large_summary if r['regime']==regime and r['target_bits']=='0')
        totals_rows.append([ZH[regime],10,num(row['det_total_median_seconds']),num(row['random_total_median_seconds']),
                            row['prime_random_undecided'],row['composite_random_undecided']])
    totals=table(['大整数类型','输入数',r'$\sum D_i$/秒',r'$\sum R_i$/秒','素数未定','合数未定'],totals_rows,
                 '每个输入取三次耗时中位数，再在十个输入上求和。这里的和代表逐例中位时间总和，不是另做一次整批运行的中位数。','lrrrrr')
    prob=load_csv('random_probability_by_regime.csv')
    probability=table(['样本','素数数','六次未定','理论期望未定数','平均尝试数','理论截断均值'],
        [[('小参数' if r['suite']=='small' else ('规模/' if r['suite']=='scale' else '大整数/')+ZH[r['regime']]),
          r['prime_inputs'],r['undecided'],num(r['expected_undecided']),num(r['mean_capped_trials']),num(r['expected_mean_capped_trials'])] for r in prob],
        '随机算法在素数输入上的结果。三遍计时重放同一随机路径，成功率统计中每个输入只算一次。','lrrrrr')
    scale_worst=max(scale,key=lambda r:r['deterministic']['pairs'])
    old_worst=max(suites['small'],key=lambda r:r['deterministic']['pairs'])
    assert old_worst['N']==1693999 and old_worst['deterministic']['pairs']==194
    max_p=max(large,key=lambda r:r['p'])
    max_n=max(large,key=lambda r:r['n'])
    followup_table=table(['输入标签','原 D/ms','重测 D/ms','原 R6/ms','重测 R6/ms'],
        [[label,num(r['original_det_ms']),num(r['repeat_det_ms']),
          num(r['original_random_ms']),num(r['repeat_random_ms'])]
         for label,r in zip(('A','B','C'),followup['records'])],
        '三例重复性复测。每个数仍是三遍的中位数；原始主实验数据保持不变。这三例不是额外增加的输入。','lrrrr')
    small_family_table=table([r'$p$',r'$n$',r'$s$',r'$F$',r'$B(F)$','输入数','素数','合数'],
        [[r[k] for k in ('p','n','s','F','B','inputs','primes','composites')] for r in small_families]
        +[['合计','--','--','--','--',summary['small']['inputs'],summary['small']['prime_inputs'],summary['small']['composite_inputs']]],
        '小参数穷举的全部 24 个家族。输入数是该家族严格上界内所有满足互素条件的 $R$ 的个数，没有再按素合性或小因子筛选。','rrrrrrrr')
    small_timing_table=table([r'$p$',r'$m_P$',r'$m_C$',r'$D_P$',r'$R_P$',r'$D_C$',r'$R_C$',r'$U_P$',r'$U_C$'],
        [[r['p'] if r['p']!='0' else '合计',r['primes'],r['composites'],
          *[num(r[k],4) for k in ('prime_det_median_ms','prime_random_median_ms','composite_det_median_ms','composite_random_median_ms')],
          r['prime_random_undecided'],r['composite_random_undecided']]
         for r in sorted(small_by_p,key=lambda r:(r['p']=='0',int(r['p'])))],
        '小参数按 $p$ 汇总的时间与随机未定数。时间单位毫秒；合计行的时间在全体相应输入上重新取中位数，并非四行中位数的平均。','rrrrrrrrr')
    small_stat=summary['small']
    small_hist=small_stat['prime_pair_histogram']
    small_pairs_table=table(['候选对数','素数实例数','占素数实例比例'],
        [[k,v,num(100*v/small_stat['prime_inputs'],2)+r'\%'] for k,v in small_hist.items()],
        '小参数素数输入的搜索对数。一个素数实例仅计入一行。','rrr')
    small_section=r'''\section{小参数穷举：20,129 个实例}
这里的“穷举”有明确的有限范围：
\[p\in\{5,7,11,13\},\qquad n\in\{1,2\},\qquad s\in\{2,3,4\}.\]
先取全部 $4\times2\times3=24$ 个参数家族；对每个家族的 $F=2^sp^n$ 和 $B(F)$，
完整遍历所有满足 $1\le R<B(F)$、$\gcd(R,6p)=1$ 的整数 $R$，测试 $N=FR-1$。
这里没有随机抽样、素合配额或去小因子条件；符合这些参数条件的输入全部保留。
复核程序将逐例参数与这个完整有限集合比较，以检查没有遗漏或重复。
'''+small_family_table+f'''
由此得到 {small_stat['inputs']:,} 个 $(N,p)$ 实例，其中素数实例 {small_stat['prime_inputs']:,} 个，
合数实例 {small_stat['composite_inputs']:,} 个；对应 {small_stat['distinct_N']:,} 个不同的 $N$，
其中不同素数 {small_stat['distinct_prime_N']:,} 个、不同合数 {small_stat['distinct_composite_N']:,} 个。
同一个 $N$ 可以对应不同的参数素数 $p$，所以参数实例数与不同整数数不能混用。
实际输入均为 {small_stat['bit_range'][0]}--{small_stat['bit_range'][1]} 二进制位，且小于 $10^8$。
参考素合性由精确试除确定；在该范围内，试除不超过 10,000 的素数足以覆盖 $\\sqrt N$。

确定性算法的全部输出与参考真值一致。随机算法判出
{small_stat['randomized_prime_outcomes'].get('PRIME',0):,} 个素数和
{small_stat['randomized_composite_outcomes'].get('COMPOSITE',0):,} 个合数；
分别有 {small_stat['randomized_prime_outcomes'].get('INCONCLUSIVE',0):,} 个素数、
{small_stat['randomized_composite_outcomes'].get('INCONCLUSIVE',0):,} 个合数在六次后未定。
这些未定数包含在原有素合计数中，不增加输入数量。
\\FloatBarrier
'''+r'''
下表中 $m_P,m_C$ 为素数、合数实例数，$D_P,R_P,D_C,R_C$ 是对应的两种算法耗时中位数；
$U_P,U_C$ 是其中随机六次后仍未定的数目。每个实例的时间先取三遍中位数，再在指定组内汇总。
'''+small_timing_table+small_pairs_table+f'''
素数实例平均访问 {num(small_stat['prime_pairs_mean'])} 对 $(a,b)$，最多 {small_stat['prime_pairs_max']} 对；
第一对即成功的比例为 {100*small_hist['1']/small_stat['prime_inputs']:.2f}\\%。
合数在第 3、6、15、25、30 行退出的数量依次为
{small_stat['deterministic_branches'].get('D03_FACTOR_3',0):,}、
{small_stat['deterministic_branches'].get('D06_SCALAR',0):,}、
{small_stat['deterministic_branches'].get('D15_NORM_GCD',0):,}、
{small_stat['deterministic_branches'].get('D25_VERIFY_FAIL',0):,}、
{small_stat['deterministic_branches'].get('D30_EXHAUSTED',0):,}。
合数 $N=1693999$ 达到小参数实例的最大搜索量 {small_stat['all_pairs_max']} 对，详见后文；
这与“素数最多四对”是不同统计量。
\\par 完整逐例记录见 \\texttt{{tables/small\\_inputs.csv}}。
\\par 24 个家族的汇总见 \\texttt{{small\\_families.csv}}。
\\par 按 $p$ 的汇总见 \\texttt{{small\\_summary\\_by\\_p.csv}}。
\\FloatBarrier
'''
    zh=r'''\documentclass[UTF8,11pt,a4paper]{ctexart}
\usepackage[margin=21mm]{geometry}
\usepackage{amsmath,amssymb,booktabs,graphicx,longtable,array,placeins}
\usepackage[hidelinks]{hyperref}
\renewcommand{\topfraction}{0.95}\renewcommand{\bottomfraction}{0.9}
\renewcommand{\textfraction}{0.05}\renewcommand{\floatpagefraction}{0.8}
\setcounter{topnumber}{5}\setcounter{bottomnumber}{5}\setcounter{totalnumber}{10}
\setlength{\emergencystretch}{2em}
\title{$R<B(F)$ 素性判定实验：样本、参数与运行效率}
\author{可复现代码、完整结果、逐表解释与大整数计时}
\date{2026 年 12 月 1 日}
\begin{document}\maketitle
\section{实验设计与样本概览}
实验包含小参数穷举、规模与分层样本、大整数三部分。
规模实验有 180 个家族、10,080 个输入；其中大 $p$、小 $n$ 家族恰占三分之一。
每个家族有 56 个输入。大整数使用三类参数各十个输入，共 30 个：每类五个素数、五个合数。
小参数穷举包含 20,129 个参数实例，因此三部分合计 30,239 个参数实例。
'''+overview+f'''
本次 30 个大整数的确定性逐例中位时间之和为 {num(d_total)} 秒，随机算法为 {num(r_total)} 秒。
两种算法各重复三遍的累计计时时间为 {num(actual)} 秒。
随机算法在 {sum(r['truth']=='COMPOSITE' and r['randomized']['status']=='INCONCLUSIVE' for r in large)} 个合数上六次后仍未定，
这些时间均已保留在表中。三十例的最大实际规模为 {max(r['bits'] for r in large):,} 二进制位，
相应最大十进制长度为 {max(r['digits'] for r in large):,} 位。
规模样本的素数平均搜索 {num(mean(r['deterministic']['pairs'] for r in scale_primes))} 对，
最多 {max(r['deterministic']['pairs'] for r in scale_primes)} 对；详细分组和全部合数出口列于后文。
计数单位为 $(N,p)$。小参数集合有 {summary['small']['distinct_N']:,} 个不同的 $N$，
部分 $N$ 对应多个 $p$；整包共有 {summary['all']['distinct_N']:,} 个不同的 $N$。
'''+r'''
同一个输入同时交给两种算法，不能将两个算法的输入数相加。
同样，三遍重复计时也没有将样本数扩大三倍。跨参数类型的耗时图使用相同统计口径。
合数的 0 对、1 对和超过 1 对搜索频数，以及包含和排除搜索前退出实例的两种均值，见第~\ref{sec:composite-search}~节。

\section{从参数家族到待测整数：两层选样}
'''+eq+r'''
所有输入要求 $p\ge5$ 为素数、$n\ge1$、$s\ge2$、$0<R<B(F)$、$\gcd(R,6p)=1$。
这保证 $s=v_2(N+1)$、$n=v_p(N+1)$，且 $3\nmid N+1$。
先固定 $(p,n,s)$，就固定了 $F$ 和 $B(F)$，这称为一个\textbf{参数家族}。
随后改变 $R$，才得到同一家族中的不同整数 $N=FR-1$。
$p,n,s$ 的个数、家族数、$N$ 的个数是三种不同计数。

\subsection{第一层：180 个家族如何确定}
目标二进制位数为
\[t\in\{128,256,512,1024,2048,4096\}.\]
每个目标位数均有 30 个家族，构成完全相同：
\begin{enumerate}
\item 小 $p$ 的 20 个家族：取 $p\in\{5,17,101,1009\}$、
$s\in\{2,3,4,8,16\}$ 的全部 $4\times5$ 种组合，再令
\[n=\max\left(1,\operatorname{round}\frac{t/2-s-1}{\log_2p}\right).\]
这里 round 是最近整数取整，与代码的 Python round 一致。
\item 大 $p$、小 $n$ 的十个家族：取 $n\in\{1,2\}$、
$s\in\{2,3,4,8,16\}$ 的全部 $2\times5$ 种组合，再在
$p\approx2^{(t/2-s-1)/n}$ 附近选一个有精确素性证书的 $p$。
\end{enumerate}
因此总家族数为 $6(20+10)=180$，大 $p$ 家族为 $6\times10=60$，
占比 $60/180=1/3$。每家族均有 56 个输入，所以它们的输入占比也是三分之一。

上述公式来自 $R$ 与 $F$ 同量级时 $N\approx F^2$、
$\log_2F=s+n\log_2p$。式中的常数 1 是预先固定的规模定位偏移。
这给出的是\textbf{目标规模，不保证每个 $N$ 恰好有 $t$ 位}：
整数取整、不同 $R/F$、普通抽样可能取到较小 $R$，都会改变实际位数。
全部实际位数都单独保存，结果表同时给出范围。
规模定位使用浮点近似；最终的 $F,B(F),R,N$ 以及所有参数条件均用精确整数计算和检查。

大 $p$ 的选择规则也可精确复现。令 $a=(t/2-s-1)/n$、$k=\lfloor a\rfloor$，
用 40 位定点尾数定义
\[
u=\lfloor 2^{a-k}2^{40}\rfloor,\quad
P_0=\left\lfloor\frac{2^ku}{2^{40}}\right\rfloor,\quad
P_1=P_0+\max\left(100,\left\lfloor\frac{P_0}{128n}\right\rfloor\right).
\]
在 $[P_0,P_1)$ 内，以固定种子生成带递归 Pocklington 证书的素数 $p$。
若固定辅助素数对应的有限候选集已全部试过且没有找到素数，就更换辅助素数继续，
保持 $p$ 的目标区间不变；这一窄区间情形有单独的回归检查。
这是确定规模的可复现构造，不声称在所有同位数素数中均匀抽样；
也没有依据待测算法的耗时或 witness 搜索长度挑选 $p$。
完整的 180 组 $(p,n,s,F,B)$ 及其逐家族结果见
\texttt{tables/scale\_families.csv}。
'''+design_counts+design_types+r'''
\subsection{第二层：每个家族的 56 个输入如何选择}
\paragraph{30 个普通随机输入。}
在整数区间 $[1,B(F))$ 均匀抽取 $R$，若 $\gcd(R,6p)\ne1$ 或已经选过该 $R$，就重抽。
接受 30 个不同的 $R$。不预先按素合性配额，也不排除小素因子。
因此这组保留了算法实际遇到 $3\mid N$ 等快速出口的机会。
素合标签在选定输入后单独确定，不改变这些输入。

\paragraph{18 个分层平衡输入。}
分别在
\[I_1=[F/4,F/2),\qquad I_2=[F,2F),\qquad I_3=[5F,B(F))\]
内均匀抽取整数 $R$。每段都按以下流程收集三个素数和三个合数：
\begin{enumerate}
\item 检查 $\gcd(R,6p)=1$，且与本家族此前已选的 $R$ 不重复。
\item 计算 $N=FR-1$，若 $N$ 有不超过 10,000 的素因子则丢弃。
\item 根据 $N$ 的素合性，放进该段的素数箱或合数箱；某箱已满三个时，不再接收该类。
\item 两箱都达到三个才结束该段，随后处理下一段。
\end{enumerate}
被分类的是 $N$，不是 $R$。素数候选先经 GMP 可能素数筛选，最终必须取得本算法的精确证书，
再由独立标量 Dickson 递推复核；未通过复核会中止实验，不会悄悄换一个更快的输入。
合数参考标签有真因子或明确的 Miller--Rabin 合数见证。
这里没有预设哪个具体素数或合数入选，也没有用运行时间、对数、witness 是否容易找到来选样。
它是\textbf{带筛选条件和素合配额的随机选样}，不代表所有 admissible 输入的自然素合比例。
三段也不是整个 $[1,B(F))$ 的完整划分：它们分别观察较低、中间和接近上界的位置，
未覆盖的间隙仍属于普通随机输入的抽样范围。
由于 $N/F^2=R/F-1/F^2$，低段满足 $F^2>N$，而中、高段的 admissible 输入满足 $N>F^2$；
因此这些段同时考察了已知因子 $F$ 相对 $N$ 大小不同的情形。

\paragraph{8 个边界输入。}
从 $B(F)-1$ 向下逐个检查整数，取最先遇到的八个满足 $\gcd(R,6p)=1$ 的 $R$。
它们是严格小于上界、距离上界最近的八个 admissible 值，没有随机抽样，也没有素合配额。
不排除小素因子；具体差值 $B(F)-R$ 均保存在数据中。
数据列 \texttt{R\_over\_F} 仅为显示用的浮点近似，边界值可能舍入成 $6.0$；
严格上界以精确整数 $B(F)-R>0$ 核验，不用该近似列判断。
数据复核检查同一家族及全部规模样本没有重复的 $N$。

每家族合计 $30+3(3+3)+8=56$。全体普通、平衡、边界输入分别为
$180\times30=5400$、$180\times18=3240$、$180\times8=1440$，总计 10,080。
'''
    zh+=f'''\n\\subsection{{一个具体家族的计算示范}}
取目标 $t=128$、$p=5$、$s=2$。按上述公式得到 $n={example['n']}$，于是
\\[
F={example['F']},\\qquad B(F)={example['B']}.
\\]
普通组从 $1\\le R<B(F)$ 且 $\\gcd(R,30)=1$ 的整数中抽 30 个；
平衡组分别从三个已给定区间取满足配额的六个；边界组的八个 $B(F)-R$ 为
\\[{', '.join(str(r['B']-r['R']) for r in edge)}.\\]
例如第一个边界输入取 $R={edge[0]['R']}$，得到
\\[N={edge[0]['N']},\\]
其实际位数为 {edge[0]['bits']}。这只是解释规则的一个例子，其他 179 个家族用相同流程。
\\FloatBarrier
'''
    zh+=r'''\section{三类大整数：各十个输入}
这部分的“30 组”指 30 个不同的 $N$，每个同时测试两种算法。
三类使用相同的规模、$s$、$R/F$ 分段和素合配额，尽量使比较口径一致。
'''+profiles+r'''
\begin{itemize}
\item 小 $p$、大 $n$：六个配置的 $p$ 如表所列，按规模公式反算 $n$。
\item 大 $p$、小 $n$：六个配置的 $n$ 为 $1,2,1,2,3,2$，再按上一节的窄区间规则构造 $p$。
\item 中间型：令 $n=\operatorname{round}\sqrt{t/2-s-1}$，再按同一规则构造 $p$。
这样 $n$ 与 $\log_2p$ 大致相当；$p$ 大于第一类、小于第三类，$n$ 则介于两类之间。
\end{itemize}
每类前四个配置各有一素一合，第五个只有一个素数，第六个只有一个合数。
因此每类五素五合，全部共十五素十五合；约 32,768 位的三例都是合数，
没有把这些结果写成对同位数素数的性能结论。

素数和合数均在指定 $R$ 区间内均匀随机抽取整数，检查 $0<R<B(F)$、$\gcd(R,6p)=1$，
排除重复的 $N=FR-1$，并排除含有不超过 10,000 的素因子的 $N$。
素数按筛选结果收集候选，最终必须取得精确素性证书。每个合数配置则收集首个具有独立合数见证的候选：
先用 GMP 筛选，再按 $2,3,5,7,11,13,17,19,23,29$ 的顺序寻找一个强 Miller--Rabin 合数见证。
若 $N-1=2^ud$，$d$ 为奇数，某底数 $1<a<N-1$ 满足
\[a^d\not\equiv1\pmod N,\qquad
a^{2^jd}\not\equiv-1\pmod N\quad(0\le j<u),\]
则它给出严格的合数证据，无需求出 $N$ 的因子分解。全部见证另经 GMP 的强可能素数检验接口复核。
选样和见证复核都在算法计时之外，见证不传入被测算法。
整个过程没有根据被测算法的耗时、搜索对数或退出位置接受或拒绝输入。
因此，十五个合数是\textbf{给定参数家族、区间、去小因子条件和合数配额下的随机样本}。
去掉不超过 10,000 的素因子并不保证剩余因子都与 $N$ 同量级，也不能将这种条件抽样解释成对所有大合数的均匀抽样。
'''+ranges+r'''
\section{实现、素性证明与计时口径}
两种算法中的二次代数元素用两个整数表示，采用二进制模幂。
确定性搜索严格按 $a=-H,\ldots,H$ 外层、$b=-H,\ldots,H$ 内层的顺序，
$H=20\lceil\log_2N\rceil+50$。每访问一个候选就增加对数，包括随后跳过的候选；
真正执行候选模幂的次数另存为 \texttt{power\_tests}。
随机算法每次均匀选择非零模 $N$ 数对，只有输出未定时才重抽，最多六次。
准确地说，抽样空间为 $(\mathbb Z/N\mathbb Z)^2\setminus\{(0,0)\}$，允许单个坐标为零。
六次都未定就原样返回未定，没有确定性后备。
原稿正文规定的 $3\mid N$ 预检在两个入口都执行。
若该预检直接判合数，随机尝试数记为 0。
本实现先从 $(N,p)$ 提取并检查参数，确定性入口还统一准备 $H$ 和 $E$；
这些准备成本也包含在早期退出的计时中。

原稿式 (5.5) 的两个下标应为：
$P_{L/(4p)}(x)=2z_0$、$P_{L/4}(x)=2v_0$；接受条件按主定理和正文取
$v_0=0$、$z_0\ne0$。

小参数 $p$ 用精确试除认证。大 $p$ 的递归证书使用如下充分条件：
$p=2rq+1$，$q$ 已证为素数且 $q^2>p$，存在 $a$ 使
\[a^{p-1}\equiv1\pmod p,\qquad \gcd(a^{(p-1)/q}-1,p)=1.\]
任一素因子 $d\mid p$ 下的阶都含因子 $q$，故 $q\mid d-1$，从而 $d>\sqrt p$，证明 $p$ 为素数。
全部参数证书均保存并用精确整数运算复核。参数认证在计时之外，符合算法把素数 $p$ 作为输入条件的设定。
所有输出 PRIME 的证书另由标量 Dickson 递推复核；合数参考证明和算法给出的因子也逐例检查。
这些有限检查验证实现和本批输出，不替代论文定理的数学证明。

实验环境为 Intel Core i7-14700、Windows 11、Python 3.12.14、gmpy2 2.3.2、GMP 6.3.0。
单进程顺序运行，没有同时运行两个计时任务，没有锁定 CPU 频率或核心。
先用样本之外的输入预热，然后每个输入对每种算法计时三遍，记录墙钟和进程 CPU 时间。
墙钟采用 \texttt{perf\_counter\_ns}，计时期间临时关闭 Python 垃圾回收；算法执行顺序在重复间交替。
每一遍随机算法重置为同一输入种子，所以三遍重放同一条最多六次的随机路径。
这用于降低计时噪声，\textbf{并不等于进行了十八次独立随机尝试}。
随机数发生器按保存种子初始化的工作在计时前完成，算法内实际抽取数对的工作包含在计时内。

计时包括参数提取、算法自身预检、搜索、随机抽样和算法内证书检查；
不包括输入生成、素数 $p$ 的认证、独立复核、结果写盘、解释器启动和报告生成。
本次规模与大整数的种子由主种子 20261201 与输入 ID 的 SHA-256 摘要导出；
小参数数据使用主种子 20261130。大合数的选样种子由输入 ID 后加
\texttt{/composite-selection} 后单独导出，与算法试验种子分开。每个输入的实际种子都已保存。
每个输入先取三遍墙钟时间的中位数；表中一批输入的时间再取这些逐例中位数的中位数。
原始三遍时间、逐例最小/最大时间、CPU 时间均可查，不用一个汇总值替代原始记录。
在观察到相邻规模输入的耗时差异后，我们另外选了三例重测，交错执行并保持随机路径不变。
三例均来自目标 4096 位的高区间素数：A、B 分别为 $p=1009,s=3,4$ 家族的第 3 个素数；
C 为大 $p$、$n=1,s=3$ 家族的第 3 个素数。它们的完整 ID 和原始复测记录保存在
\texttt{data/timing\_followup.json}。所有算法输出和搜索次数均未改变。
'''+followup_table+r'''
B 的原始时间明显高于这次复测，而 A、C 相对接近。这里没有确定造成波动的具体原因。
该结果说明同一台桌面计算机上的运行状态也会影响时间；主表和图仍使用首次完整实验的三遍记录，
没有用较快的复测值替换原值。复测仅说明重复性限制，不参与样本数和主统计量的计算。
\FloatBarrier
'''+small_section+r'''
\section{规模实验的结果：分别看三种选样}
下面三张表使用完全相同的列定义：$m_P,m_C$ 为素数、合数输入数；
$D_P,R_P$ 为这些素数上确定性、随机算法的耗时中位数；
$D_C,R_C$ 是这些合数上的对应时间。单位均为毫秒。
$U_P,U_C$ 分别是其中随机六次后仍未定的素数、合数数目。
一行的输入总数只有 $m_P+m_C$；$U_P,U_C$ 已包含在前两列，不能再加。
随机算法已经判出的素数、合数数目分别为 $m_P-U_P$、$m_C-U_C$。
确定性算法的逐例输出均与参考真值一致。
'''+bit_ranges+r'''
\subsection{5,400 个普通随机输入}
每个目标位数有 $30\times30=900$ 个输入。这里不预先删去易判合数，因此时间反映这套明确抽样规则下
快速预检与完整计算共同形成的分布，而不是只测复杂分支。
'''+cohort_table('uniform')+figure('cohort_uniform',
        '普通随机输入的耗时。实线为所有输入的中位数，点线为第 90 百分位；按两类参数分别统计。这里混合了素数和合数，早期合数出口会拉低中位数，因此仍需结合表中的素合分列结果阅读。')+r'''
\FloatBarrier
\subsection{3,240 个分层平衡输入}
每个目标位数有 $30\times18=540$ 个输入，其中 270 个素数、270 个合数。
它们来自三段各三素三合，三段合并后的数据见下表；每段的单独统计仍保存在 CSV 中。
例如 128 位这一行的输入数是 $270+270=540$，不是再加上“未定数”。
$D_P$ 与 $R_P$ 使用完全相同的 270 个素数，$D_C$ 与 $R_C$ 使用完全相同的 270 个合数。
'''+cohort_table('balanced')+figure('balanced_small_p',
        '平衡样本中小 $p$ 参数家族的规模曲线。每个目标位数有 180 个素数、180 个合数，覆盖三段 $R/F$；每点为对应输入的逐例中位时间再取中位数。随机曲线包含未定输出所用的全部尝试时间。')+figure('balanced_large_p',
        '平衡样本中大 $p$、$n=1,2$ 家族的规模曲线。每个目标位数有 90 个素数、90 个合数。与上一图具有相同的位数档、$s$ 取值和 $R/F$ 分层，但每档样本量不同。')+r'''
\FloatBarrier
\subsection{1,440 个边界输入}
每个目标位数有 $30\times8=240$ 个输入。由于是确定地取最接近上界的 admissible $R$，
这组没有“均匀随机输入”的解释。它用于观察接近 $R<B(F)$ 严格边界时的实际分支和耗时。
'''+cohort_table('boundary')+figure('cohort_boundary',
        '边界输入的耗时分布摘要：实线为中位数，点线为第 90 百分位。全部八个近界 $R$ 都保留，包括有小素因子的输入。')+r'''
\FloatBarrier
\section{确定性算法到底搜索了多少对}
\subsection{素数输入的搜索对数}
'''+pairs_table+figure('prime_pairs',
        '规模实验中素数输入的候选对数分布。纵轴是各类内部的比例；大 $p$ 类和小 $p$ 类分别归一化，不能把两类百分比相加。')
    zh+=f'''\\FloatBarrier
本次规模实验中的最大搜索量为 {scale_worst['deterministic']['pairs']} 对，
对应输入 ID 为\\par\\noindent
\\texttt{{{esc(scale_worst['id'])}}}，真值为 {scale_worst['truth']}。\\par
规模素数输入平均搜索 {num(mean(r['deterministic']['pairs'] for r in scale_primes))} 对。
全体三套样本中穷搜耗尽出口共出现 {summary['all']['deterministic_branches'].get('D30_EXHAUSTED',0)} 次。
这个频数描述本批数据，不证明该分支永不发生，也不改变论文中的最坏复杂度或 ERH 适用范围。
比较参数类型时应分别查看同一规模下的分组结果，避免不同类型的样本权重影响解释。
'''+composite_counts_zh+branches+scale_branches+composite_example_zh+f'''
\\FloatBarrier
\\section{{30 个大整数的逐例时间}}
下面三张表列出全部 30 例，没有只挑快的实例。ID 首字母 S、M、L 分别指小 $p$、中间型、大 $p$；
数字对应前述配置号；末字母 P/C 表示实际素合性。
“出口”列是确定性算法最终返回所在的行号；第 23 行为素数证书，其余合数行号与前表一致。
$\\ell_N$ 与 $\\ell_p$ 是二进制位数，特别地，$\\ell_p$ 不是素数 $p$ 的数值。
精确的 $p,R,N$ 在逐例数据中完整保存。
本批最大的 $p$ 有 {max_p['p'].bit_length()} 位，最大的指数 $n$ 为 {max_n['n']}。
'''
    for regime in REGIMES:
        zh+='\\clearpage\n\\subsection{\\texorpdfstring{'+ZH[regime]+'}{'+ZH[regime].replace('$','')+'}}\n'+large_table(regime)+figure('large_'+regime,
            '同一个输入上两种算法的墙钟耗时。点表示三遍中位数，短横线表示三遍最小值至最大值；横轴为对数秒刻度。蓝色圆点为确定性结果，红色实心方块为随机已判定结果，红色空心方块为六次后未定。')+'\\FloatBarrier\n'
    zh+=totals+f'''三十例逐例中位时间之和：确定性算法 {num(d_total)} 秒，随机算法 {num(r_total)} 秒，
两者合计 {num(d_total+r_total)} 秒。真正执行的三遍计时累计墙钟为 {num(actual)} 秒，
另有计时外认证、复核、日志等开销。
这里累计的是所列三十个输入保存的算法时间，不包含选样、参数认证和独立复核的开销。
'''+r'''
每个类型内部混合两种素合性和三档规模，十例总时间会受到最大合数的明显影响。
比较参数类型时应先比较相同配置号、相近实际位数、相同素合性，
再结合候选对数、随机尝试数及退出分支。
参数结构也会改变各次模幂的指数长度：确定性候选筛选使用
$E=(N^2-1)/p$，其位数约为 $2\ell_N-\ell_p$，所以在 $N$ 位数相近时增大 $p$
会缩短这一项计算。随机算法的两段指数 $L/(4p)$ 与 $p$ 则一短一长，
其位数之和仍约为 $\ell_N$。这只是对运算组成的解释，不能直接换算成整段程序的固定加速倍数；
实际次数、指数的二进制展开和提前退出也会影响时间。
随机程序六次后未定与确定性程序成功输出合数不是同等的完成状态，
因此不能只用这两个耗时的比值就宣布某算法整体更快。
\FloatBarrier
'''+recommendation_zh+r'''
\FloatBarrier
\section{随机六次的结果怎样解释}
'''+probability+r'''
对 admissible 素数，论文给出单次成功概率 $q_p=(p-1)/(2p)$，
故六次均未定的概率为 $f_p=((p+1)/(2p))^6$。
一组不同 $p$ 的输入，其理论期望未定数应计算为 $\sum_i f_{p_i}$，不能只代入平均的 $p$。
因为最多六次，记录的尝试数为 $\min(T,6)$，应与
\[\mathbb E[\min(T,6)]=\frac{1-((p+1)/(2p))^6}{(p-1)/(2p)}\]
比较，不能直接与未截断的 $2p/(p-1)$ 比较。
这些是素数输入的概率，不能用于保证合数也会在六次内判出。
普通、边界和平衡样本的合数分布不同，尤其平衡样本和大合数都去掉了小素因子，
随机算法依靠非平凡 gcd 的合数出口可能较少触发。
所有未定结果均单独保留，没有把未定自动计为合数或错误。

\section[复现与适用范围]{复现、完整文件和结论的适用范围}
\begin{itemize}
\item \texttt{design.py} 与 \texttt{data/design.json}：参数与配额规则。
\item \texttt{algorithms.py}：两种被测算法及独立标量验证器。
\item \texttt{prime\_certificates.py}：大参数素数的生成与证书检查。
\item \texttt{run\_experiments.py}、\texttt{pipeline.py}：选样、顺序计时和中断恢复。
\item \texttt{data/*\_inputs.jsonl}：固定精确输入；\texttt{*\_gmp\_results.jsonl}：完整输出、原始三遍时间和种子。
\item \texttt{tables/all\_inputs.csv}、\texttt{large\_inputs.csv}：逐例可读摘要；\texttt{scale\_families.csv}：180 个家族。
\item \texttt{tables/small\_inputs.csv}：20,129 个穷举实例；\texttt{small\_families.csv}：全部 24 个穷举家族。
\item \texttt{scale\_cohorts\_detailed.csv}：普通/平衡/边界按规模与参数类型细分的结果；
\par
\texttt{timings\_by\_cohort.csv}：含三个 $R/F$ 分段各自的统计。
\item \texttt{verification.json}：独立结果复核及原始数据哈希；\texttt{README.txt}：完整运行命令。
\end{itemize}
CSV 的大整数列（尤其 $p,R,N$）应按字符串读取，避免电子表格软件丢失整数精度。
所有图的矢量 PDF 和绘图源文件都提供；可以更换统计方式而不重跑算法。

这些测量展示本实现、这台机器和明确给定选样规则下的行为。
没有出现长搜索不能推出一般输入上有常数次搜索保证；30 个大整数也不足以建立平均复杂度定理。
Python 循环、GMP 的整数算法、不同退出分支和随机尝试次数共同影响时间，
不宜直接把有限规模曲线的斜率当成论文渐近复杂度的指数。
实验分别覆盖参数结构、输入规模、素合性和边界位置，每一项结果都能追溯到精确输入和原始计时。
\end{document}
'''
    (REPORT/'experiment_report_zh.tex').write_text(zh,encoding='utf-8')
    build_english(suites,summary,detailed,large,cohort_table,large_table,d_total,r_total,actual,composite_en)
    print('Wrote detailed Chinese report and English article section')


def build_english(suites,summary,detailed,large,cohort_table,large_table,d_total,r_total,actual,composite_en):
    scale=suites['scale']; primes=[r for r in scale if r['truth']=='PRIME']
    first=sum(r['deterministic']['pairs']==1 for r in primes)
    comp=[r for r in scale if r['truth']=='COMPOSITE']
    repeat_b=json.loads((DATA/'timing_followup.json').read_text())['records'][1]
    c_all=next(r for r in load_csv('large_composite_comparison.csv') if r['regime']=='all')
    faster_primes=sum(r['random_ms']<r['det_ms'] for r in large if r['truth']=='PRIME')
    recommendation_en=f'''
On the fifteen large composites, Algorithm 2 has a shorter per-input median
time in {c_all['det_faster_inputs']} cases and the randomized wrapper in
{c_all['random_faster_inputs']} cases. Their sums of per-input medians are
{num(c_all['det_total_median_seconds'])} and {num(c_all['random_total_median_seconds'])} seconds,
respectively. Algorithm 2 identifies {c_all['det_composite_outputs']} composites,
whereas {c_all['random_undecided']} randomized runs remain inconclusive after six trials.
On the fifteen large primes, the randomized wrapper is faster in {faster_primes} cases.
'''+r'''
For applications requiring a definite decision within the paper's parameter
family and under its ERH hypothesis, Algorithm 2 is therefore an appropriate
default final decision procedure among the two tested procedures. This recommendation concerns the completed
task, not a universal claim that it is faster on every large input.
Randomized testing remains attractive for quickly obtaining certificates on
prime inputs. Uncontrolled processor frequency and scheduling, together with
the finite sample, also preclude a universal speedup claim.
'''
    small_stat=summary['small']
    small_rows=load_csv('small_summary_by_p.csv')
    small_en_table=table([r'$p$',r'$m_P$',r'$m_C$',r'$D_P$',r'$R_P$',r'$D_C$',r'$R_C$',r'$U_P$',r'$U_C$'],
        [[r['p'] if r['p']!='0' else 'All',r['primes'],r['composites'],
          *[num(r[k],4) for k in ('prime_det_median_ms','prime_random_median_ms','composite_det_median_ms','composite_random_median_ms')],
          r['prime_random_undecided'],r['composite_random_undecided']]
         for r in sorted(small_rows,key=lambda r:(r['p']=='0',int(r['p'])))],
        'Exhaustive small corpus: median times in milliseconds. Inconclusive counts are subsets of the prime and composite counts. The pooled medians are recomputed over all corresponding instances.','rrrrrrrrr')
    small_text=r'''\subsection{Exhaustive small-parameter corpus}
We take every combination $p\in\{5,7,11,13\}$, $n\in\{1,2\}$ and
$s\in\{2,3,4\}$, giving 24 families. For each family we exhaust all integers
$1\le R<B(F)$ with $\gcd(R,6p)=1$, without a small-factor sieve or primality
quota. A set comparison verifies that all such parameter tuples occur exactly once.
'''+f'''The corpus contains {small_stat['inputs']:,} parameter instances:
{small_stat['prime_inputs']:,} prime and {small_stat['composite_inputs']:,} composite instances,
representing {small_stat['distinct_N']:,} distinct integers. An integer may occur with more
than one parameter prime $p$. All inputs have 5--26 bits and are below $10^8$,
so trial division by primes up to 10,000 gives exact reference labels.
All deterministic decisions agree with those labels. The randomized wrapper
returns PRIME on {small_stat['randomized_prime_outcomes'].get('PRIME',0):,} instances and
COMPOSITE on {small_stat['randomized_composite_outcomes'].get('COMPOSITE',0):,} instances;
{small_stat['randomized_prime_outcomes'].get('INCONCLUSIVE',0):,} prime and
{small_stat['randomized_composite_outcomes'].get('INCONCLUSIVE',0):,} composite instances remain inconclusive.
'''+r'''
In the table, $m_P,m_C$ count instances; $D_P,R_P,D_C,R_C$ are deterministic
and six-trial randomized median times for the respective primalities;
$U_P,U_C$ count inconclusive results among those same inputs.
'''+small_en_table+f'''
On prime instances, the mean deterministic search length is
{num(small_stat['prime_pairs_mean'])}, the maximum is {small_stat['prime_pairs_max']}, and
{small_stat['prime_pair_histogram']['1']:,} of {small_stat['prime_inputs']:,}
({100*small_stat['prime_pair_histogram']['1']/small_stat['prime_inputs']:.2f}\\%) succeed on the first pair.
The overall maximum is {small_stat['all_pairs_max']} pairs, on the composite $N=1693999$.
The full 24-family table and all 20,129 individual records are supplied with the data.
\\FloatBarrier
'''
    body=r'''\section{Computational experiments}
\label{sec:expanded-experiments}
We implemented Algorithms 1 and 2 for $N=2^sp^nR-1$ under the strict hypothesis
$R<B(2^sp^n)$. Every input satisfies $s\ge2$, $n\ge1$, $p\ge5$ prime, and
$\gcd(R,6p)=1$. The experiment contains 20,129 exhaustive small-parameter
instances, 10,080 scale inputs and 30 large inputs, reported as three separate corpora.

\subsection{Selection of parameter families and inputs}
A family fixes $(p,n,s)$, hence fixes $F=2^sp^n$ and $B(F)$; its inputs are
obtained by varying $R$. For each nominal bit length
$t\in\{128,256,512,1024,2048,4096\}$ we use 30 families:
\begin{enumerate}
\item Twenty ordinary families use all combinations of
$p\in\{5,17,101,1009\}$ and $s\in\{2,3,4,8,16\}$, with
$n=\max(1,\operatorname{round}((t/2-s-1)/\log_2p))$.
\item Ten large-$p$ families use $n\in\{1,2\}$ and the same five values of $s$.
A certified prime $p$ is constructed near $2^{(t/2-s-1)/n}$.
\end{enumerate}
Thus precisely 60 of 180 families, and one third of the scale inputs, use
large $p$ with small $n$. This rule fixes a nominal scale; rounding and the
choice of $R$ cause the actual bit lengths to vary. Exact parameters and
actual lengths are preserved for every input.

For reproducibility, let $a=(t/2-s-1)/n$, $k=\lfloor a\rfloor$ and
$u=\lfloor2^{a-k}2^{40}\rfloor$. The prime-selection interval is
$[P_0,P_1)$, where $P_0=\lfloor2^ku/2^{40}\rfloor$ and
$P_1=P_0+\max(100,\lfloor P_0/(128n)\rfloor)$.
Parameter primes are generated with recursive Pocklington certificates,
independently of the measured search lengths and running times. This is a
reproducible construction, not uniform sampling over all primes in the interval.
If a fixed auxiliary prime exhausts the finite candidate set in a narrow interval,
the auxiliary prime is replaced while keeping the target interval fixed.

Each family contributes exactly 56 distinct inputs:
30 uniformly sampled admissible $R$ from $[1,B(F))$, without a sieve or
primality quota; 18 balanced inputs; and the eight admissible $R$ immediately
below $B(F)$. The balanced inputs are sampled separately in
$[F/4,F/2)$, $[F,2F)$ and $[5F,B(F))$. In each interval, uniform integer
candidates are rejected unless they are admissible, previously unused, and
$FR-1$ has no prime divisor at most 10,000. Candidates are then collected by
the primality of $N$, until three primes and three composites have been
obtained. There is no selection by the measured running time, witness, or
candidate count. The prime/composite quotas and sieve are nevertheless
selection conditions, so this corpus is not used to estimate the natural
primality density of admissible integers.

The three scale cohorts contain 5,400, 3,240 and 1,440 inputs respectively.
At each nominal length there are 900 uniform, 540 balanced and 240 boundary
inputs. In particular, the balanced cohort has 270 primes and 270 composites
at every nominal length. Both algorithms process the same inputs; repeated
timing and inconclusive outputs do not increase these sample counts.

The large corpus has ten inputs in each of three regimes. The six profiles
use $(t,s)=(8192,2),(8192,3),(16384,4),(16384,8),(16384,3),(32768,3)$ and
the low, middle, low, high, middle and high $R/F$ bands respectively.
The first four profiles contribute one prime and one composite each; the
fifth contributes a prime and the sixth a composite. Thus each regime has
five primes and five composites. Small-$p$ profiles use
$p=5,17,101,7,31,13$ and determine $n$ by the scale formula. Large-$p$
profiles use $n=1,2,1,2,3,2$ and construct $p$ in the prescribed interval.
Intermediate profiles set $n=\operatorname{round}\sqrt{t/2-s-1}$ and use
the same prime-construction rule, making $n$ and $\log_2p$ comparable.
All approximately 32,768-bit inputs in this corpus are composites.

For both primalities, integer candidates $R$ are drawn uniformly from the
specified band, rejecting inadmissible or duplicate inputs and any $FR-1$
with a prime divisor at most 10,000. Prime candidates must ultimately obtain
an exact certificate. Each composite profile takes the first candidate with
an explicit strong Miller--Rabin compositeness witness, testing bases
$2,3,5,7,11,13,17,19,23,29$ after GMP screening. These witnesses are checked
independently through GMP's strong probable-prime interface; no factorization
is required. Selection and reference checks are outside timing, and no
reference witness is passed to a tested algorithm. Selection uses neither
algorithmic running times nor candidate counts or exit branches.
Thus the composites are random samples conditional on the fixed families,
bands, sieve and compositeness quota. The sieve does not guarantee that all
remaining factors are large relative to $N$.

\subsection{Implementation, timing, and validation}
We used Python 3.12.14, gmpy2 2.3.2 and GMP 6.3.0 on an Intel Core i7-14700
under Windows 11. Quadratic-algebra powers use binary exponentiation.
Algorithm 2 retains the lexicographic enumeration with $a$ outermost and
$b$ innermost, starting at $(-H,-H)$, where
$H=20\lceil\log_2N\rceil+50$. Candidate counts include skipped pairs.
Algorithm 1 is repeated only after an inconclusive result, at most six times,
and has no deterministic fallback. Each trial samples uniformly from
$(\mathbb Z/N\mathbb Z)^2\setminus\{(0,0)\}$; one coordinate may be zero.
The common preliminary test for $3\mid N$
is applied at both entry points, as specified in the manuscript's prose.
Parameter extraction and admissibility checks precede these prechecks in this implementation;
the deterministic entry point also prepares $H$ and $E$. Their costs are included in early-exit timings.
We use the theorem's verifier condition $v_0=0$, $z_0\ne0$: the two indices
in the manuscript's displayed equation (5.5) are transposed and should read
$P_{L/(4p)}(x)=2z_0$ and $P_{L/4}(x)=2v_0$.

Parameter primes are proved before timing. For a recursive certificate
$p=2rq+1$ with certified $q$ and $q^2>p$, we verify
$a^{p-1}\equiv1\pmod p$ and $\gcd(a^{2r}-1,p)=1$.
Every prime divisor of $p$ must then be $1$ modulo $q$ and greater than
$\sqrt p$. Probable-prime screening alone is never accepted as the final
prime label. All returned primality certificates are independently checked
by a scalar Dickson recurrence. Composite reference labels have a proper
factor or an explicit strong Miller--Rabin witness, checked outside timing.

Each input is run three times per algorithm in a single sequential process,
after warm-up. Algorithm order alternates between repetitions. We record
wall and process CPU times, with Python garbage collection disabled within
each timed call. Wall times use \texttt{perf\_counter\_ns}.
Each scale or large input's random seed is derived from master seed 20261201 and its ID
using SHA-256. The same random path is replayed in the three timing
repetitions; these are not eighteen independent trials. Timing includes
algorithmic prechecks, parameter extraction, search, random sampling and
internal certificate verification, but excludes generation, parameter
certification, independent checking, serialization and interpreter startup.
The generator is seeded before the timed call; random draws within the algorithm are timed.
The small corpus uses master seed 20261130. Large-composite selection uses
a separate seed derived by appending \texttt{/composite-selection} to the input ID.
No CPU affinity or frequency lock was imposed.

Reported per-input times are medians of three repetitions. A cohort's median
is the median of these per-input medians. All repetitions, seeds, exact
inputs, certificates and branch codes are retained in the supplementary data.
After observing a local timing increase, three fixed 4096-bit-scale inputs
were rerun three times with interleaved execution and identical random paths.
For the $p=1009,s=4$ high-band third prime, deterministic and randomized
medians changed from '''+f"{num(repeat_b['original_det_ms'])} and {num(repeat_b['original_random_ms'])} ms to {num(repeat_b['repeat_det_ms'])} and {num(repeat_b['repeat_random_ms'])}"+r''' ms.
The other two inputs were substantially closer to their original times;
outputs and search counts were unchanged in all three cases.
The cause of this variation was not isolated. All main tables and figures
retain the original measurements; these diagnostic reruns neither replace
data nor add inputs to the corpus. Full records are supplied in
\texttt{data/timing\_followup.json}.

'''+small_text+r'''
\subsection{Scale results by sampling cohort}
In the following tables $m_P,m_C$ count prime and composite inputs;
$D_P,R_P,D_C,R_C$ are the corresponding deterministic and six-trial
randomized median times, in milliseconds. The counts $U_P,U_C$ are
inconclusive randomized outputs among those same inputs. A row contains
only $m_P+m_C$ inputs, not $m_P+m_C+U_P+U_C$.
'''+cohort_table('uniform','en')+cohort_table('balanced','en')+cohort_table('boundary','en')+r'''
\FloatBarrier
The uniform cohort retains early exits; the balanced cohort removes small
factors and fixes primality quotas; the boundary cohort deterministically
selects the closest admissible values below the theorem's bound. These
cohorts answer different questions and are therefore reported separately.
'''+figure('balanced_small_p','Balanced scale corpus, ordinary parameter families. Each nominal length has 180 primes and 180 composites. Randomized times include inconclusive terminations.')+figure('balanced_large_p','Balanced scale corpus, large-$p$ families with $n=1,2$. Each nominal length has 90 primes and 90 composites.')
    body+=f'''\nIn the scale corpus, all {len(primes):,} primes were certified and
all {len(comp):,} composites were identified by Algorithm 2.
The mean search length on primes was {num(mean(r['deterministic']['pairs'] for r in primes))}
pairs, with maximum {max(r['deterministic']['pairs'] for r in primes)};
{first:,} of {len(primes):,} primes ({100*first/len(primes):.2f}\\%) succeeded on the first pair.
The search-exhaustion branch was reached
{summary['scale']['deterministic_branches'].get('D30_EXHAUSTED',0)} times in this corpus.
'''
    branch_values=[]
    for key,line,label in [('D03_FACTOR_3',3,r'$3\mid N$'),('D06_SCALAR',6,'Scalar check fails'),
       ('D15_NORM_GCD',15,'Proper norm gcd'),('D25_VERIFY_FAIL',25,'Certificate verification fails'),('D30_EXHAUSTED',30,'Search exhausted')]:
        branch_values.append([line,label,summary['small']['deterministic_branches'].get(key,0),
                              summary['scale']['deterministic_branches'].get(key,0),summary['large']['deterministic_branches'].get(key,0)])
    body+=table(['Line','Composite exit','Small','Scale','Large'],branch_values,
                 'Final compositeness exits. Each composite instance contributes to exactly one row.','rlrrr')
    body+=composite_en+r'''\FloatBarrier
\subsection{Thirty large inputs}
Tables below give every large input, not selected representative times.
$\ell_N,\ell_p$ are the bit lengths of $N,p$; the exact integers are in the
data files. IDs encode the regime, profile and primality. P, C and U denote
prime, composite and inconclusive outputs. Times are in seconds.
'''
    for regime in REGIMES:
        body+=large_table(regime,'en')
    body+=figure('large_all','All thirty large inputs on a shared logarithmic time scale. '
                 'Markers are medians of three repetitions; horizontal segments give the observed minimum and maximum. '
                 'Open red squares denote inconclusive randomized outputs. IDs identify the regime, profile and true primality.','.99')
    body+=f'''\\FloatBarrier
The sums of the 30 per-input median times were {num(d_total)} seconds
for Algorithm 2 and {num(r_total)} seconds for the six-trial randomized wrapper.
The actual sum over all three timed repetitions of both algorithms was
{num(actual)} seconds. The sums of medians are not medians of separately
timed batch runs. Detailed minimum/maximum and CPU times are supplied.
'''+r'''
Comparisons between regimes should match profile, actual bit length and
primality, and should account for candidate counts and randomized trials.
In particular, an inconclusive six-trial run and a successful composite
decision are not equivalent completed tasks.

'''+recommendation_en+r'''
For prime inputs the single-trial success probability is $(p-1)/(2p)$.
The expected number of inconclusive inputs after six trials is consequently
$\sum_i((p_i+1)/(2p_i))^6$, with input-specific $p_i$.
The recorded trial count is capped, so its expectation is
\[
\mathbb E[\min(T,6)]=\frac{1-((p+1)/(2p))^6}{(p-1)/(2p)}.
\]
The prime-input probability supplies no analogous six-trial decision
guarantee for composites. Removing small factors can substantially reduce
the frequency of the randomized compositeness exits.

These measurements establish behavior on the specified corpora and
implementation. They do not prove a constant expected search length,
exclude the exhaustion branch on other inputs, or identify a worst-case
complexity exponent from the observed timing curves. The largest-size
samples remain modest, and Python overhead, GMP arithmetic and ordinary
desktop scheduling affect the measured times.
'''
    (REPORT/'experimental_section.tex').write_text(body,encoding='utf-8')
    wrapper=r'''\documentclass[11pt,a4paper]{article}
\usepackage[margin=22mm]{geometry}
\usepackage{amsmath,amssymb,booktabs,graphicx,array,placeins}
\usepackage[hidelinks]{hyperref}
\renewcommand{\topfraction}{0.95}\renewcommand{\bottomfraction}{0.9}
\renewcommand{\textfraction}{0.05}\renewcommand{\floatpagefraction}{0.8}
\setcounter{topnumber}{5}\setcounter{bottomnumber}{5}\setcounter{totalnumber}{10}
\setlength{\emergencystretch}{2em}
\begin{document}\input{experimental_section.tex}\end{document}
'''
    (REPORT/'experimental_section_standalone.tex').write_text(wrapper,encoding='utf-8')


if __name__=='__main__':
    main()
