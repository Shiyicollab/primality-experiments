"""Recheck preserved benchmark decisions and certificates outside timing.

This does not trust a GMP probable-prime result as a primality proof.
Prime outputs must satisfy Theorem 7 via a separate scalar Dickson routine.
Composite labels have either exact factors or explicit Miller--Rabin witnesses.
"""

from collections import Counter
import hashlib
from math import gcd, isqrt
from pathlib import Path

import environment
import gmpy2
from algorithms import parameters, verify_by_dickson
from run_experiments import DATA, read_jsonl, save_json, strong_mr_witness, small_factor, seed_for
from prime_certificates import read_cache, verify_certificate, trial_prime
from statistics import median
from design import DESIGN
import json


def main():
    counts = Counter()
    files = {}
    assert json.loads((DATA/'design.json').read_text())==DESIGN
    certificates = {int(c['p']):c for c in read_cache().values()}
    checked_parameters = set()
    for suite in ('small', 'scale', 'large'):
        path = DATA / f'{suite}_gmp_results.jsonl'
        if not path.exists():
            raise FileNotFoundError(f'Complete verification requires {path}')
        rows = read_jsonl(path)
        inputs = read_jsonl(DATA / f'{suite}_inputs.jsonl')
        original_by_id={r['id']:r for r in inputs}
        assert {r['id'] for r in inputs} == {r['id'] for r in rows}
        assert len({r['id'] for r in rows}) == len(rows)
        if suite == 'small':
            expected=set()
            for p in (5,7,11,13):
                for n in (1,2):
                    for s in (2,3,4):
                        F=(1<<s)*p**n
                        B=6*F-(1 if F%3==1 else 5)
                        expected.update((p,n,s,R) for R in range(1,B) if gcd(R,6*p)==1)
            assert len(rows)==len(expected)==20129
            assert {(r['p'],r['n'],r['s'],r['R']) for r in rows}==expected
            assert all(r['N']<10000**2 for r in rows)
        if suite == 'scale':
            assert len(rows) == 10080 and len({r['N'] for r in rows}) == 10080
            families = {r['family_id'] for r in rows}
            assert len(families) == 180
            assert Counter(r['regime'] for r in rows) == {'small_p':6720,'large_p':3360}
            assert Counter(r['target_bits'] for r in rows) == {b:1680 for b in (128,256,512,1024,2048,4096)}
            for f in families:
                group = [r for r in rows if r['family_id'] == f]
                assert len(group) == 56
                assert Counter(r['cohort'] for r in group) == {
                    'uniform':30,'balanced_low':6,'balanced_middle':6,'balanced_high':6,'boundary':8}
                for band in ('low','middle','high'):
                    assert Counter(r['truth'] for r in group if r['cohort']=='balanced_'+band) == {'PRIME':3,'COMPOSITE':3}
        if suite == 'large':
            assert len(rows) == 30 and len({r['N'] for r in rows}) == 30
            assert Counter(r['regime'] for r in rows) == {'small_p':10,'middle':10,'large_p':10}
            for regime in ('small_p','middle','large_p'):
                assert Counter(r['truth'] for r in rows if r['regime']==regime) == {'PRIME':5,'COMPOSITE':5}
            for r in rows:
                F=r['F']
                lo,hi={'low':(F//4,F//2),'middle':(F,2*F),'high':(5*F,r['B'])}[r['band']]
                assert lo<=r['R']<hi and small_factor(r['N']) is None
                if r['truth']=='COMPOSITE':
                    assert r['sampling_method']=='uniform_R_conditioned_on_compositeness'
                    assert r['sampling_seed']==seed_for(r['id']+'/composite-selection')
                    assert r['reference_evidence']['method']=='strong_MR_witness'
                    assert not gmpy2.is_strong_prp(r['N'],r['reference_evidence']['value'])
                    counts['large_composite_independent_MR_checks']+=1
        for r in rows:
            assert all(r[key]==value for key,value in original_by_id[r['id']].items())
            N, p = r['N'], r['p']
            assert r['bits']==N.bit_length() and r['digits']==len(str(N))
            _, L, s, n, F, R = parameters(N, p)
            assert (s, n, F, R) == (r['s'], r['n'], r['F'], r['R'])
            assert gcd(R, 6*p) == 1 and R < r['B']
            assert r['B'] == 6*F-(1 if F%3 == 1 else 5)
            if p not in checked_parameters:
                assert trial_prime(p) if p < 2**20 else verify_certificate(certificates[p])
                checked_parameters.add(p)
            assert r['repeats'] == len(r['timings']['deterministic']) == len(r['timings']['randomized']) == 3
            for method,key in (('deterministic','det_ms'),('randomized','random_ms')):
                assert r[key] == median(t['wall_ns'] for t in r['timings'][method])/1e6
                assert all(t['wall_ns']>0 and t['cpu_ns']>=0 for t in r['timings'][method])
            result=r['deterministic']
            assert result['power_tests'] <= result['pairs'] <= result['pair_bound']
            if 'a' in result:
                h=result['H']
                assert result['pairs']==(result['a']+h)*(2*h+1)+result['b']+h+1
            assert 0 <= r['randomized']['trials'] <= 6
            evidence = r['reference_evidence']
            if r['truth'] == 'COMPOSITE':
                if evidence['method'] == 'proper_factor':
                    assert 1 < evidence['value'] < N and N % evidence['value'] == 0
                else:
                    assert evidence['method'] == 'strong_MR_witness'
                    assert strong_mr_witness(N, evidence['value'])
                counts['composite_reference_proofs'] += 1
            for method in ('deterministic', 'randomized'):
                result = r[method]
                if result['status'] == 'PRIME':
                    assert r['truth'] == 'PRIME'
                    assert verify_by_dickson(N, p, result['x'], result['y'])
                    counts['prime_certificates_rechecked'] += 1
                if 'factor' in result:
                    assert 1 < result['factor'] < N and N % result['factor'] == 0
                    counts['algorithm_factors_rechecked'] += 1
            if r['randomized']['trials'] == 6 and r['randomized']['status'] == 'INCONCLUSIVE':
                assert len(r['randomized']['history']) == 6
                assert set(r['randomized']['history']) <= {'R16_PREVIOUS_ZERO', 'R27_NO_CERTIFICATE'}
            counts['inputs_rechecked'] += 1
        files[path.name] = {'records': len(rows), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}
        print(f'{suite}: {len(rows)} inputs verified', flush=True)
    save_json({'status': 'PASS', 'counts': dict(counts), 'files': files}, DATA / 'verification.json')
    print(dict(counts))


if __name__ == '__main__':
    main()
