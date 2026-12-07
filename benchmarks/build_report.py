"""Build the English experiment report and insertable article section.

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
    labels={'small':'Small exhaustive','scale':'Scale','large':'Large'}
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
    count_rows=[[labels[r['suite']],*[f"{r[k]:,}" for k in ('count','zero','one','more','max')]]
                for r in stats]
    small=stats[0]
    longer=', '.join(str(k) for k in sorted(small['hist']) if k>2)
    assert all(small['hist'][k]==1 for k in small['hist'] if k>2)
    worst=max((r for r in suites['small'] if r['truth']=='COMPOSITE'),
              key=lambda r:r['deterministic']['pairs'])
    assert (worst['N'],worst['p'],worst['n'],worst['s'],worst['R'])==(1693999,11,2,4,875)
    det=worst['deterministic']
    assert (det['pairs'],det['power_tests'],det['H'],det['a'],det['b'],det['factor'])==(194,193,470,-470,-277,251)
    count_en=table(['Corpus','Composites','$K=0$','$K=1$','$K>1$','Max. $K$'],
        count_rows,'Candidate pairs visited by Algorithm 2 before declaring a composite. '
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
    return counts_en


def main():
    suites={s:read_jsonl(DATA/f'{s}_gmp_results.jsonl') for s in ('small','scale','large')}
    assert [len(suites[s]) for s in suites]==[20129,10080,30]
    assert json.loads((DATA/'verification.json').read_text())['status']=='PASS'
    composite_en=composite_search_sections(suites)
    summary=json.loads((TABLES/'summary.json').read_text())
    followup=json.loads((DATA/'timing_followup.json').read_text())
    assert followup['outputs_identical']
    detailed=load_csv('scale_cohorts_detailed.csv')
    scale,large=suites['scale'],suites['large']
    assert all(r['reference_evidence']['method']=='strong_MR_witness'
               and r['sampling_method']=='uniform_R_conditioned_on_compositeness'
               for r in large if r['truth']=='COMPOSITE')
    scale_by_id={r['id']:r for r in scale}
    for r in followup['records']:
        assert r['original_det_ms']==scale_by_id[r['id']]['det_ms']
        assert r['original_random_ms']==scale_by_id[r['id']]['random_ms']
    d_total=sum(r['det_ms'] for r in large)/1000
    r_total=sum(r['random_ms'] for r in large)/1000
    actual=sum(t['wall_ns'] for r in large for ts in r['timings'].values() for t in ts)/1e9

    def cohort_table(cohort,regime='all'):
        rows=[r for r in detailed if r['cohort']==cohort and r['regime']==regime]
        values=[[r['target_bits'],r['primes'],r['composites'],num(r['prime_det_median_ms']),
                 num(r['prime_random_median_ms']),num(r['composite_det_median_ms']),
                 num(r['composite_random_median_ms']),r['prime_random_undecided'],r['composite_random_undecided']] for r in rows]
        cap=(cohort.capitalize()+' corpus: counts and median times in milliseconds. '
             '$U_P,U_C$ are subsets of $m_P,m_C$, not additional inputs.')
        return table([r'$t$',r'$m_P$',r'$m_C$',r'$D_P$',r'$R_P$',r'$D_C$',r'$R_C$',r'$U_P$',r'$U_C$'],values,cap)

    def large_table(regime):
        rows=[]
        for r in large:
            if r['regime']!=regime:
                continue
            out={'PRIME':'P','COMPOSITE':'C','INCONCLUSIVE':'U'}[r['randomized']['status']]
            rows.append([short_id(r),r['bits'],r['p'].bit_length(),r['n'],r['s'],
                         'P' if r['truth']=='PRIME' else 'C',r['deterministic']['pairs'],
                         int(r['deterministic']['branch'][1:3]),
                         num(r['det_ms']/1000),num(r['random_ms']/1000),str(r['randomized']['trials'])+'/'+out])
        cap=(EN[regime]+': ten large inputs. Times are in seconds; the last column gives trials/output. U means inconclusive.')
        return table(['ID',r'$\ell_N$',r'$\ell_p$',r'$n$',r'$s$','Truth',
                      'Pairs','Line','D/s','R6/s','Trials/out'],rows,cap,'lrrrrcrrrrc')

    build_english(suites,summary,detailed,large,cohort_table,large_table,d_total,r_total,actual,composite_en)
    print('Wrote the English experiment report and article section')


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
and randomized median times for the respective primalities; each randomized
run makes at most six trials, stopping as soon as a conclusion is reached;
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
We use the theorem's verifier condition $v_0=0$, $z_0\ne0$, with the trace
identities $P_{L/(4p)}(x)=2z_0$ and $P_{L/4}(x)=2v_0$, as in the manuscript.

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
\texttt{benchmarks/data/timing\_followup.json} in the benchmark data archive
accompanying the GitHub release.

'''+small_text+r'''
\subsection{Scale results by sampling cohort}
In the following tables $m_P,m_C$ count prime and composite inputs;
$D_P,R_P,D_C,R_C$ are the corresponding deterministic and randomized median times, in
milliseconds. Each randomized run uses at most six trials, with early stopping. The counts $U_P,U_C$ are
inconclusive randomized outputs among those same inputs. A row contains
only $m_P+m_C$ inputs, not $m_P+m_C+U_P+U_C$.
'''+cohort_table('uniform')+cohort_table('balanced')+cohort_table('boundary')+r'''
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
        body+=large_table(regime)
    body+=figure('large_all','All thirty large inputs on a shared logarithmic time scale. '
                 'Markers are medians of three repetitions; horizontal segments give the observed minimum and maximum. '
                 'Open red squares denote inconclusive randomized outputs. IDs identify the regime, profile and true primality.','.99')
    body+=f'''\\FloatBarrier
The sums of the 30 per-input median times were {num(d_total)} seconds
for Algorithm 2 and {num(r_total)} seconds for the randomized wrapper (at most six trials).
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
