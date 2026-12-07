"""Independent coverage, arithmetic, and certificate checks after the measured run."""

import argparse
from collections import Counter,defaultdict
from contextlib import redirect_stdout
import hashlib
import json
from math import isqrt
from pathlib import Path
import time

from check_hybrid_results import check
from primality import power,primes_up_to,hybrid_test,original_terms

ROOT=Path(__file__).resolve().parent


def check_case(directory,summary,deep_small=False):
    start=time.perf_counter()
    scan=summary['scan']; data=directory/'scan'
    bound=int(scan['N_inclusive_bound'])
    primes=[p for p in primes_up_to(scan['p_max']) if p!=3]
    expected={}
    for n in range(scan['n_min'],scan['n_max']+1):
        for p in primes:
            pn=p**n
            if bound and 8*pn-1>bound:break
            maximum=(pn-1)//8
            if scan['k_cap']:maximum=min(maximum,scan['k_cap'])
            if bound:maximum=min(maximum,(bound+1)//(8*pn))
            if maximum>0:expected[(p,n)]=maximum
    intervals=defaultdict(list); ids=set(); totals=Counter(); per_spec=defaultdict(Counter)
    for line in (data/'per_block.jsonl').open(encoding='utf-8'):
        block=json.loads(line); key=(block['p'],block['n'])
        assert key in expected and block['k_max']==expected[key]
        assert block['block_id'] not in ids
        ids.add(block['block_id']); intervals[key].append((block['k_from'],block['k_to']))
        count=lambda x:x-x//3
        assert block['admissible']==count(block['k_to'])-count(block['k_from']-1)
        assert block['admissible']==block['local_rejected']+block['full_trace_evaluations']
        assert block['trace_zero']==block['previous_zero']+block['direct_certificates']
        for field in ('admissible','local_rejected','full_trace_evaluations','trace_zero','previous_zero','direct_certificates','bigint_trace_evaluations'):
            totals[field]+=block[field]; per_spec[key][field]+=block[field]
    assert set(intervals)==set(expected)
    for key,maximum in expected.items():
        cursor=1
        for low,high in sorted(intervals[key]):
            assert low==cursor and low<=high<=maximum
            cursor=high+1
        assert cursor==maximum+1
    assert ids==set(range(scan['completed_blocks']))
    for key,value in totals.items():assert value==scan[key],(key,value,scan[key])
    with (directory/'verification.log').open('w',encoding='utf-8') as log,redirect_stdout(log):
        check(data)
    both_keys=set()
    for line in (data/'hybrid_decisions.jsonl').open(encoding='utf-8'):
        row=json.loads(line); N,p=int(row['N']),row['p']
        key=(p,row['n'],row['k'])
        assert key not in both_keys
        both_keys.add(key)
        assert power((2,1),(N+1)//2,N)==(N-1,0)
        assert 2*power((2,1),(N+1)//(4*p),N)[0]%N==0
    assert len(both_keys)==scan['previous_zero']
    samples=p2_samples=big_samples=0
    for line in (data/'direct_certificate_samples.jsonl').open(encoding='utf-8'):
        row=json.loads(line); N,p,k,n=int(row['N']),row['p'],row['k'],row['n']
        assert N==8*k*p**n-1 and k%3 and 8*k<p**n
        assert power((2,1),(N+1)//2,N)==(N-1,0)
        previous=2*power((2,1),(N+1)//(4*p),N)[0]%N
        assert previous==int(row['previous_trace']) and previous!=0
        if p==2:
            s=((N+1)&-(N+1)).bit_length()-1
            assert ((1<<s)-1)**2>N
            p2_samples+=1
        big_samples+=N>=2**64
        samples+=1
    result={'status':'PASS','coverage':'all (p,n) specifications and every k interval, no gaps or overlaps',
            'specifications':len(expected),'blocks':len(ids),'all_hybrid_certificates':len(both_keys),
            'direct_certificate_samples':samples,'p2_samples':p2_samples,'big_integer_samples':big_samples}
    if deep_small:
        assert summary['small_check']
        max_N=max((8*k*p**n-1 for (p,n),k in expected.items()),default=3)
        divisors=primes_up_to(isqrt(max_N))
        def trial_prime(N):
            for q in divisors:
                if q*q>N:return True
                if N%q==0:return N==q
            return True
        brute_total=brute_zeros=0; brute_both=set()
        for (p,n),maximum in expected.items():
            zeros=total=0
            for k in range(1,maximum+1):
                if k%3==0:continue
                N=8*k*p**n-1; total+=1
                terminal=2*power((2,1),(N+1)//4,N)[0]%N
                assert (terminal==0)==trial_prime(N),(p,n,k,N)
                if terminal==0:
                    zeros+=1
                    if 2*power((2,1),(N+1)//(4*p),N)[0]%N==0:brute_both.add((p,n,k))
            assert total==per_spec[(p,n)]['admissible'] and zeros==per_spec[(p,n)]['trace_zero']
            brute_total+=total; brute_zeros+=zeros
        assert brute_both==both_keys
        result['unsieved_and_trial_division']={'admissible':brute_total,'terminal_zero':brute_zeros,'status':'PASS'}
    result['seconds']=time.perf_counter()-start
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=ROOT/'results/main')
    parser.add_argument('--deep-small',action='store_true')
    args=parser.parse_args(); args.results=args.results.resolve()
    recorded=json.loads((args.results/'experiment_results.json').read_text())
    for name,digest in recorded['session']['source_sha256'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==digest,name
    verified=[]
    for item in recorded['cases']:
        summary=item['summary']; name=summary['case']
        result=check_case(args.results/name,summary,args.deep_small)
        result['case']=name
        (args.results/name/'verification.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
        verified.append(result)
        print(json.dumps(result),flush=True)
    # A true composite must reach the hybrid branch and be rejected.
    N,terms=original_terms(256376139501149,142733,3)
    assert terms==[0,0] and N==89174309391703*66880732043778001
    assert hybrid_test(N,142733)['status']=='COMPOSITE'
    output={'status':'PASS','cases':verified,'known_counterexample_regression':'PASS'}
    (args.results/'verification_summary.json').write_text(json.dumps(output,indent=2),encoding='utf-8')


if __name__=='__main__':main()
