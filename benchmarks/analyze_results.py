"""Create machine-readable tables from the preserved raw measurements."""

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
from statistics import mean, median

import environment
from run_experiments import DATA, read_jsonl, save_json

TABLES = Path(__file__).resolve().parent / 'tables'


def percentile(values, fraction):
    values = sorted(values)
    if len(values) == 1:
        return values[0]
    position = (len(values)-1)*fraction
    lo = int(position)
    hi = min(lo+1, len(values)-1)
    return values[lo]*(hi-position) + values[hi]*(position-lo) if lo != hi else values[lo]


def write_csv(name, rows):
    if not rows:
        return
    with (TABLES / name).open('w', newline='', encoding='utf-8-sig') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def summary(rows):
    primes = [r for r in rows if r['truth'] == 'PRIME']
    composites = [r for r in rows if r['truth'] == 'COMPOSITE']
    return {
        'inputs': len(rows), 'distinct_N': len({r['N'] for r in rows}),
        'prime_inputs': len(primes), 'composite_inputs': len(composites),
        'distinct_prime_N': len({r['N'] for r in primes}),
        'distinct_composite_N': len({r['N'] for r in composites}),
        'bit_range': [min(r['bits'] for r in rows), max(r['bits'] for r in rows)],
        'deterministic_branches': dict(Counter(r['deterministic']['branch'] for r in rows)),
        'randomized_prime_outcomes': dict(Counter(r['randomized']['status'] for r in primes)),
        'randomized_composite_outcomes': dict(Counter(r['randomized']['status'] for r in composites)),
        'prime_pair_histogram': dict(sorted(Counter(r['deterministic']['pairs'] for r in primes).items())),
        'prime_pairs_mean': mean(r['deterministic']['pairs'] for r in primes) if primes else None,
        'prime_pairs_max': max((r['deterministic']['pairs'] for r in primes), default=None),
        'randomized_prime_trials_mean': mean(r['randomized']['trials'] for r in primes) if primes else None,
        'randomized_prime_trial_histogram': dict(sorted(Counter(r['randomized']['trials'] for r in primes).items())),
        'max_pair_input': max(rows, key=lambda r:r['deterministic']['pairs'])['id'],
        'all_pairs_max': max(r['deterministic']['pairs'] for r in rows),
    }


def main():
    TABLES.mkdir(exist_ok=True)
    suites = {suite: read_jsonl(DATA / f'{suite}_gmp_results.jsonl')
              for suite in ('small', 'scale', 'large')}
    suites = {suite: rows for suite, rows in suites.items() if rows}
    all_rows = [row for rows in suites.values() for row in rows]
    overview = {suite: summary(rows) for suite, rows in suites.items()}
    overview['all'] = summary(all_rows)
    save_json(overview, TABLES / 'summary.json')

    input_table = []
    for suite, rows in suites.items():
        for r in rows:
            input_table.append({
                'suite': suite, 'id': r['id'], 'cohort': r['cohort'], 'p': r['p'],
                'family_id':r.get('family_id','legacy'), 'regime':r.get('regime','legacy'),
                'report_id':({'small_p':'S','middle':'M','large_p':'L'}[r['regime']]+str(r['profile'])
                             +('P' if r['truth']=='PRIME' else 'C')) if suite=='large' else r['id'],
                'p_bits':r['p'].bit_length(), 'target_bits':r['target_bits'],
                'n': r['n'], 's': r['s'], 'bits': r['bits'], 'digits': r['digits'],
                'R': str(r['R']), 'N': str(r['N']), 'R_over_F': r['R_over_F'],
                'B_minus_R': str(r['B']-r['R']), 'truth': r['truth'],
                'reference_method':r['reference_evidence']['method'],
                'reference_value':str(r['reference_evidence'].get('value','')),
                'det_status':r['deterministic']['status'],
                'det_branch': r['deterministic']['branch'], 'pairs': r['deterministic']['pairs'],
                'power_tests': r['deterministic']['power_tests'],
                'pair_bound': r['deterministic']['pair_bound'],
                'random_status': r['randomized']['status'],
                'random_branch': r['randomized']['branch'], 'trials': r['randomized']['trials'],
                'random_seed': str(r['random_seed']),
                'det_ms': r['det_ms'], 'random_ms': r['random_ms'], 'repeats': r['repeats'],
                'det_min_ms':min(t['wall_ns'] for t in r['timings']['deterministic'])/1e6,
                'det_max_ms':max(t['wall_ns'] for t in r['timings']['deterministic'])/1e6,
                'random_min_ms':min(t['wall_ns'] for t in r['timings']['randomized'])/1e6,
                'random_max_ms':max(t['wall_ns'] for t in r['timings']['randomized'])/1e6,
                'det_cpu_ms':median(t['cpu_ns'] for t in r['timings']['deterministic'])/1e6,
                'random_cpu_ms':median(t['cpu_ns'] for t in r['timings']['randomized'])/1e6,
            })
    write_csv('all_inputs.csv', input_table)
    write_csv('small_inputs.csv',[r for r in input_table if r['suite']=='small'])
    small_tables(suites.get('small',[]))

    branch_rows = []
    pair_rows = []
    probability_rows = []
    for suite, rows in suites.items():
        composites = [r for r in rows if r['truth'] == 'COMPOSITE']
        for branch in ('D03_FACTOR_3', 'D06_SCALAR', 'D15_NORM_GCD', 'D25_VERIFY_FAIL', 'D30_EXHAUSTED'):
            subset = [r for r in composites if r['deterministic']['branch'] == branch]
            branch_rows.append({'suite': suite, 'branch': branch, 'count': len(subset),
                                'distinct_N': len({r['N'] for r in subset}),
                                'percent_composites': 100*len(subset)/len(composites) if composites else 0,
                                'median_ms': median(r['det_ms'] for r in subset) if subset else None})
        primes = [r for r in rows if r['truth'] == 'PRIME']
        for p in sorted({r['p'] for r in primes}):
            subset = [r for r in primes if r['p'] == p]
            pairs = [r['deterministic']['pairs'] for r in subset]
            inconclusive = sum(r['randomized']['status'] == 'INCONCLUSIVE' for r in subset)
            pair_rows.append({'suite': suite, 'p': p, 'prime_inputs': len(subset),
                              'mean_pairs': mean(pairs), 'median_pairs': median(pairs),
                              'p95_pairs': percentile(pairs, .95), 'max_pairs': max(pairs),
                              'first_pair_count': pairs.count(1),
                              'first_pair_percent': 100*pairs.count(1)/len(pairs)})
            fail_probability = ((p+1)/(2*p))**6
            probability_rows.append({'suite': suite, 'p': p, 'prime_inputs': len(subset),
                                     'inconclusive_after_6': inconclusive,
                                     'observed_failure_fraction': inconclusive/len(subset),
                                     'theoretical_failure_probability': fail_probability,
                                     'expected_failures': len(subset)*fail_probability,
                                     'mean_capped_trials': mean(r['randomized']['trials'] for r in subset),
                                     'theoretical_mean_capped_trials': (1-fail_probability)/((p-1)/(2*p))})
    write_csv('deterministic_composite_branches.csv', branch_rows)
    write_csv('prime_pairs_by_p.csv', pair_rows)
    write_csv('random_prime_probability.csv', probability_rows)

    groups = defaultdict(list)
    for suite, rows in suites.items():
        for r in rows:
            groups[(suite, r['cohort'], r['target_bits'], r['truth'])].append(r)
    timing_rows = []
    for (suite, cohort, target, truth), rows in sorted(groups.items()):
        d = [r['det_ms'] for r in rows]
        random_times = [r['random_ms'] for r in rows]
        timing_rows.append({'suite': suite, 'cohort': cohort, 'target_bits': target, 'truth': truth,
                            'count': len(rows), 'min_bits': min(r['bits'] for r in rows),
                            'max_bits': max(r['bits'] for r in rows),
                            'det_median_ms': median(d), 'det_p90_ms': percentile(d, .9),
                            'det_mean_ms': mean(d), 'random_median_ms': median(random_times),
                            'random_p90_ms': percentile(random_times, .9), 'random_mean_ms': mean(random_times),
                            'random_conclusive': sum(r['randomized']['status'] != 'INCONCLUSIVE' for r in rows),
                            'random_inconclusive': sum(r['randomized']['status'] == 'INCONCLUSIVE' for r in rows),
                            'mean_pairs': mean(r['deterministic']['pairs'] for r in rows),
                            'max_pairs': max(r['deterministic']['pairs'] for r in rows)})
    write_csv('timings_by_cohort.csv', timing_rows)

    # A compact scale table pools the three balanced R bands, with primality
    # separated from composites. Unfiltered and boundary data remain separate.
    scale_table = []
    for target in (128, 256, 512, 1024, 2048, 4096):
        for truth in ('PRIME', 'COMPOSITE'):
            rows = [r for r in suites.get('scale', []) if r['target_bits'] == target
                    and r['cohort'].startswith('balanced_') and r['truth'] == truth]
            if rows:
                scale_table.append({'target_bits': target, 'truth': truth, 'count': len(rows),
                                    'bit_min': min(r['bits'] for r in rows), 'bit_max': max(r['bits'] for r in rows),
                                    'det_median_ms': median(r['det_ms'] for r in rows),
                                    'random_median_ms': median(r['random_ms'] for r in rows),
                                    'random_undecided': sum(r['randomized']['status'] == 'INCONCLUSIVE' for r in rows),
                                    'mean_pairs': mean(r['deterministic']['pairs'] for r in rows),
                                    'max_pairs': max(r['deterministic']['pairs'] for r in rows)})
    write_csv('balanced_scale.csv', scale_table)
    write_csv('large_inputs.csv', [r for r in input_table if r['suite'] == 'large'])
    compact=[]
    for r in input_table:
        if r['suite']!='large':
            continue
        compact.append({
            'ID':r['report_id'],'regime':r['regime'],'N_bits':r['bits'],'N_decimal_digits':r['digits'],
            'p_bits':r['p_bits'],'n':r['n'],'s':r['s'],'truth':r['truth'],
            'pairs':r['pairs'],'det_branch':r['det_branch'],
            'det_min_s':f"{r['det_min_ms']/1000:.6f}",'det_median_s':f"{r['det_ms']/1000:.6f}",
            'det_max_s':f"{r['det_max_ms']/1000:.6f}",'random_min_s':f"{r['random_min_ms']/1000:.6f}",
            'random_median_s':f"{r['random_ms']/1000:.6f}",'random_max_s':f"{r['random_max_ms']/1000:.6f}",
            'random_trials':r['trials'],'random_status':r['random_status']})
    write_csv('large_timing_compact.csv',compact)
    expanded_tables(suites)
    print(json.dumps(overview, indent=2))


def metrics(rows):
    """Every input counts once; time = median across input-level medians."""
    primes=[r for r in rows if r['truth']=='PRIME']
    composites=[r for r in rows if r['truth']=='COMPOSITE']
    answer={'inputs':len(rows),'primes':len(primes),'composites':len(composites),
            'bits_min':min(r['bits'] for r in rows),'bits_max':max(r['bits'] for r in rows)}
    for label,subset in (('all',rows),('prime',primes),('composite',composites)):
        for method,key in (('det','det_ms'),('random','random_ms')):
            values=[r[key] for r in subset]
            for stat,value in (('median',median(values) if values else None),
                               ('mean',mean(values) if values else None),
                               ('p10',percentile(values,.1) if values else None),
                               ('p90',percentile(values,.9) if values else None)):
                answer[f'{label}_{method}_{stat}_ms']=value
        answer[label+'_random_undecided']=sum(r['randomized']['status']=='INCONCLUSIVE' for r in subset)
    pairs=[r['deterministic']['pairs'] for r in primes]
    answer.update(prime_mean_pairs=mean(pairs) if pairs else None,
                  prime_max_pairs=max(pairs) if pairs else None,
                  prime_first_pair=sum(x==1 for x in pairs),
                  all_max_pairs=max(r['deterministic']['pairs'] for r in rows))
    return answer


def expanded_tables(suites):
    scale=suites.get('scale',[])
    large=suites.get('large',[])
    detailed=[]
    for cohort in ('uniform','balanced','boundary'):
        for regime in ('all','small_p','large_p'):
            for target in (128,256,512,1024,2048,4096):
                rows=[r for r in scale if r['cohort'].startswith(cohort)
                      and (regime=='all' or r['regime']==regime) and r['target_bits']==target]
                if rows:
                    detailed.append({'cohort':cohort,'regime':regime,'target_bits':target,**metrics(rows)})
    write_csv('scale_cohorts_detailed.csv',detailed)
    family_rows=[]
    families=defaultdict(list)
    for r in scale:
        families[r['family_id']].append(r)
    for family,rows in sorted(families.items()):
        r=rows[0]
        family_rows.append({'family_id':family,'regime':r['regime'],'target_bits':r['target_bits'],
                            'p':str(r['p']),'p_bits':r['p'].bit_length(),'n':r['n'],'s':r['s'],
                            'F':str(r['F']),'B':str(r['B']),**metrics(rows)})
    write_csv('scale_families.csv',family_rows)
    large_summary=[]
    for regime in ('small_p','middle','large_p'):
        for target in (0,8192,16384,32768):
            rows=[r for r in large if r['regime']==regime and (not target or r['target_bits']==target)]
            if rows:
                large_summary.append({'regime':regime,'target_bits':target,**metrics(rows),
                    'det_total_median_seconds':sum(r['det_ms'] for r in rows)/1000,
                    'random_total_median_seconds':sum(r['random_ms'] for r in rows)/1000,
                    'actual_timed_seconds_all_repetitions':sum(t['wall_ns'] for r in rows for ts in r['timings'].values() for t in ts)/1e9})
    write_csv('large_regime_summary.csv',large_summary)
    composite_comparison=[]
    for regime in ('small_p','middle','large_p','all'):
        group=[r for r in large if r['truth']=='COMPOSITE' and (regime=='all' or r['regime']==regime)]
        if group:
            composite_comparison.append({'regime':regime,'inputs':len(group),
                'det_total_median_seconds':sum(r['det_ms'] for r in group)/1000,
                'random_total_median_seconds':sum(r['random_ms'] for r in group)/1000,
                'det_faster_inputs':sum(r['det_ms']<r['random_ms'] for r in group),
                'random_faster_inputs':sum(r['random_ms']<r['det_ms'] for r in group),
                'det_composite_outputs':sum(r['deterministic']['status']=='COMPOSITE' for r in group),
                'random_composite_outputs':sum(r['randomized']['status']=='COMPOSITE' for r in group),
                'random_undecided':sum(r['randomized']['status']=='INCONCLUSIVE' for r in group)})
    write_csv('large_composite_comparison.csv',composite_comparison)
    branch_rows=[]
    for suite,rows in suites.items():
        for regime in sorted({r.get('regime','legacy') for r in rows}):
            for cohort in sorted({'balanced' if r['cohort'].startswith('balanced') else r['cohort'] for r in rows}):
                subset=[r for r in rows if r.get('regime','legacy')==regime and
                        ('balanced' if r['cohort'].startswith('balanced') else r['cohort'])==cohort]
                for branch in ('D03_FACTOR_3','D06_SCALAR','D15_NORM_GCD','D25_VERIFY_FAIL','D30_EXHAUSTED'):
                    group=[r for r in subset if r['deterministic']['branch']==branch]
                    branch_rows.append({'suite':suite,'regime':regime,'cohort':cohort,'branch':branch,
                                        'instances':len(group),'distinct_N':len({r['N'] for r in group})})
    write_csv('branches_by_cohort.csv',branch_rows)
    random_rows=[]
    for suite,rows in suites.items():
        for regime in sorted({r.get('regime','legacy') for r in rows}):
            group=[r for r in rows if r.get('regime','legacy')==regime and r['truth']=='PRIME']
            if group:
                fail=[((r['p']+1)/(2*r['p']))**6 for r in group]
                random_rows.append({'suite':suite,'regime':regime,'prime_inputs':len(group),
                    'undecided':sum(r['randomized']['status']=='INCONCLUSIVE' for r in group),
                    'expected_undecided':sum(fail),'expected_undecided_fraction':mean(fail),
                    'mean_capped_trials':mean(r['randomized']['trials'] for r in group),
                    'expected_mean_capped_trials':mean((1-f)/((r['p']-1)/(2*r['p'])) for r,f in zip(group,fail))})
    write_csv('random_probability_by_regime.csv',random_rows)


def small_tables(rows):
    """Summarize the complete small corpus without executing either algorithm."""
    if not rows:
        return
    families=defaultdict(list)
    for r in rows:
        families[(r['p'],r['n'],r['s'])].append(r)
    family_rows=[]
    for (p,n,s),group in sorted(families.items()):
        r=group[0]
        family_rows.append({'p':p,'n':n,'s':s,'F':r['F'],'B':r['B'],
                            'R_min':min(t['R'] for t in group),'R_max':max(t['R'] for t in group),
                            'N_min':min(t['N'] for t in group),'N_max':max(t['N'] for t in group),
                            **metrics(group)})
    write_csv('small_families.csv',family_rows)
    grouped=[]
    for p in [0]+sorted({r['p'] for r in rows}):
        group=[r for r in rows if p==0 or r['p']==p]
        grouped.append({'p':p,'distinct_N':len({r['N'] for r in group}),**metrics(group),
                        'det_total_median_ms':sum(r['det_ms'] for r in group),
                        'random_total_median_ms':sum(r['random_ms'] for r in group)})
    write_csv('small_summary_by_p.csv',grouped)


if __name__ == '__main__':
    main()
