"""Bounded-memory parallel classification of the two-zero candidates only."""

from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import time

from primality import hybrid_test


def classify_batch(rows):
    counts=Counter()
    lines=[]
    composites=[]
    total_trials=0
    for row in rows:
        N,p,k,n=int(row['N']),row['p'],row['k'],row['n']
        assert p>3 and n>=3 and k>0 and k%3 and 8*k<p**n and N==8*k*p**n-1
        assert int(row['terminal_trace'])==int(row['previous_trace'])==0
        result=hybrid_test(N,p,seed=20261130,trials=6)
        history=result.get('random_trials',[])
        assert 1<=len(history)<=6
        if result['method']=='algorithm2_fallback':
            assert len(history)==6 and all(t['status']=='INCONCLUSIVE' for t in history)
        counts[result['status']]+=1
        counts[result['method']]+=1
        counts['random_trials_'+str(len(history))]+=1
        total_trials+=len(history)
        record=json.dumps({**row,'hybrid':result})
        lines.append(record)
        if result['status']!='PRIME':composites.append(record)
    return dict(counts),total_trials,lines,composites


def classify(directory,workers):
    started=time.perf_counter()
    directory=Path(directory)
    scan=json.loads((directory/'scan_summary.json').read_text())
    assert scan['previous_zero_only']
    counts=Counter(); total_trials=classified=0
    with (directory/scan['candidates_file']).open(encoding='utf-8') as source, \
         (directory/'hybrid_decisions.jsonl').open('w',encoding='utf-8') as output, \
         (directory/'hybrid_counterexamples.jsonl').open('w',encoding='utf-8') as composites:
        def batches():
            batch=[]
            for line in source:
                batch.append(json.loads(line))
                if len(batch)==500:
                    yield batch
                    batch=[]
            if batch:yield batch
        def consume(result):
            nonlocal total_trials,classified
            c,t,lines,hits=result
            counts.update(c); total_trials+=t; classified+=len(lines)
            output.write('\n'.join(lines)+'\n')
            for line in hits:composites.write(line+'\n')
        if workers==1 or scan['previous_zero']<500:
            for batch in batches():consume(classify_batch(batch))
        else:
            iterator=iter(batches())
            with ProcessPoolExecutor(max_workers=workers) as pool:
                pending=deque()
                for _ in range(2*workers):
                    batch=next(iterator,None)
                    if batch is None:break
                    pending.append(pool.submit(classify_batch,batch))
                while pending:
                    consume(pending.popleft().result())
                    batch=next(iterator,None)
                    if batch is not None:pending.append(pool.submit(classify_batch,batch))
    assert classified==scan['previous_zero']
    result={'method':'six_random_then_deterministic','workers':workers,'seed':20261130,
            'random_limit':6,'classified':classified,'counts':dict(counts),'random_trials_total':total_trials,
            'all_outputs_unconditional':counts['COMPOSITE_ERH']==0,'seconds':time.perf_counter()-started}
    (directory/'hybrid_classification_summary.json').write_text(json.dumps(result,indent=2),encoding='utf-8')
    print(json.dumps({'classification_complete':classified,'seconds':result['seconds'],'counts':dict(counts)}),flush=True)
    return result
