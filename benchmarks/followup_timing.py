"""Short diagnostic rerun of three fixed inputs; never replaces primary data.

Selected after noticing a local timing increase, solely to assess repeatability.
This diagnostic is not an additional input corpus or an algorithm change.
"""
import random
from statistics import median
import environment
from run_experiments import DATA,read_jsonl,timed,save_json
from algorithms import deterministic_test,randomized_six


def main():
    ids=['S4096-small-p1009-s3-high-PRIME_CANDIDATE-3',
         'S4096-small-p1009-s4-high-PRIME_CANDIDATE-3',
         'S4096-large-n1-s3-high-PRIME_CANDIDATE-3']
    all_rows=read_jsonl(DATA/'scale_gmp_results.jsonl')
    assert len(all_rows)==10080
    by_id={r['id']:r for r in all_rows}
    records={i:{'id':i,'bits':by_id[i]['bits'],'original_det_ms':by_id[i]['det_ms'],
                'original_random_ms':by_id[i]['random_ms'],'runs':{'deterministic':[],'randomized':[]}} for i in ids}
    order=random.Random(20261202)
    for repetition in range(3):
        labels=ids.copy();order.shuffle(labels)
        for label in labels:
            r=by_id[label]
            for method in (('deterministic','randomized') if repetition%2==0 else ('randomized','deterministic')):
                if method=='deterministic':
                    call=lambda:deterministic_test(r['N'],r['p'])
                else:
                    rng=random.Random(r['random_seed'])
                    call=lambda:randomized_six(r['N'],r['p'],rng)
                result,wall,cpu=timed(call)
                assert result==r[method]
                records[label]['runs'][method].append({'wall_ns':wall,'cpu_ns':cpu})
    for r in records.values():
        r['repeat_det_ms']=median(t['wall_ns'] for t in r['runs']['deterministic'])/1e6
        r['repeat_random_ms']=median(t['wall_ns'] for t in r['runs']['randomized'])/1e6
    save_json({'purpose':'Exploratory repeatability diagnostic; primary records unchanged; '
                         'these reruns do not add inputs to the reported corpus.',
               'outputs_identical':True,'records':list(records.values())},DATA/'timing_followup.json')
    for r in records.values():
        print(r['id'],'D',r['original_det_ms'],'->',r['repeat_det_ms'],
              'R',r['original_random_ms'],'->',r['repeat_random_ms'])


if __name__=='__main__':
    main()
