"""Generate reproducible inputs and time the manuscript's two algorithms.

Examples:
    python run_experiments.py generate --suite small
    python run_experiments.py generate --suite scale
    python run_experiments.py run --suite small --repeats 3
    python run_experiments.py run --suite scale --repeats 3
    python run_experiments.py generate --suite large
    python run_experiments.py run --suite large --repeats 3

Generation and validation are outside algorithm timing.  The JSONL output
contains every input, every timed repetition, seeds, return branches, and
certificates.  Existing records are resumed, never silently replaced.
"""

import argparse
from collections import Counter
from datetime import datetime, timezone
import gc
import hashlib
import json
from math import gcd, isqrt, log2
from pathlib import Path
import platform
import random
from statistics import median
import sys
from time import perf_counter, perf_counter_ns, process_time_ns

import environment
import gmpy2
from algorithms import deterministic_test, randomized_six, verify_by_dickson
from design import scale_families, large_families, DESIGN
from prime_certificates import read_cache, verify_certificate, trial_prime

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
BASE_SEED = 20261201


def cpu_model():
    if platform.system() == 'Windows':
        import winreg
        with winreg.OpenKey(winreg.HKEY_LOCAL_MACHINE,
                           r'HARDWARE\DESCRIPTION\System\CentralProcessor\0') as key:
            return winreg.QueryValueEx(key,'ProcessorNameString')[0].strip()
    return platform.processor()


def save_json(value, path):
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False), encoding='utf-8')


def plain(value):
    if isinstance(value, dict):
        return {key: plain(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [plain(item) for item in value]
    if isinstance(value, gmpy2.mpz):
        return int(value)
    return value


def seed_for(label, master_seed=BASE_SEED):
    payload = f'{master_seed}|{label}'.encode('ascii')
    return int.from_bytes(hashlib.sha256(payload).digest()[:16], 'big')


def primes_up_to(limit):
    flags = bytearray(b'\1')*(limit+1)
    flags[:2] = b'\0\0'
    for p in range(2, isqrt(limit)+1):
        if flags[p]:
            flags[p*p:limit+1:p] = b'\0'*((limit-p*p)//p+1)
    return [p for p in range(2, limit+1) if flags[p]]


SIEVE_PRIMES = primes_up_to(10000)


def small_factor(N):
    for q in SIEVE_PRIMES:
        if q*q > N:
            return None
        if N % q == 0:
            return q
    return None


def strong_mr_witness(N, base):
    """Return True only when this base proves compositeness."""
    N = gmpy2.mpz(N)
    d, s = N-1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    x = gmpy2.powmod(base, d, N)
    if x in (1, N-1):
        return False
    for _ in range(s-1):
        x = x*x % N
        if x == N-1:
            return False
    return True


def reference(N):
    factor = small_factor(N)
    if factor:
        return 'COMPOSITE', {'method': 'proper_factor', 'value': factor}
    if N < 10000**2:
        return 'PRIME', {'method': 'trial_division_to_sqrt'}
    if gmpy2.is_probab_prime(N, 25):
        return 'PRIME_CANDIDATE', {'method': 'GMP_probable_prime_25'}
    for base in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29):
        if strong_mr_witness(N, base):
            return 'COMPOSITE', {'method': 'strong_MR_witness', 'value': base}
    raise AssertionError('The independent composite proof needs more bases.')


def family_record(label, cohort, target_bits, p, n, s, R):
    F = (1 << s)*p**n
    B = 6*F - (1 if F % 3 == 1 else 5)
    assert n >= 1 and s >= 2 and 0 < R < B and gcd(R, 6*p) == 1
    N = F*R-1
    return {'id': label, 'cohort': cohort, 'target_bits': target_bits,
            'p': p, 'n': n, 's': s, 'R': R, 'F': F, 'B': B, 'N': N,
            'bits': N.bit_length(), 'digits': len(str(N)), 'R_over_F': R/F,
            'random_seed': seed_for(label)}


def append_record(record, stream):
    stream.write(json.dumps(plain(record), separators=(',', ':'))+'\n')
    stream.flush()


def generate_small(stream, done):
    count = 0
    for p in (5, 7, 11, 13):
        for n in (1, 2):
            for s in (2, 3, 4):
                F = (1 << s)*p**n
                B = 6*F - (1 if F % 3 == 1 else 5)
                for R in range(1, B, 2):
                    if gcd(R, 3*p) != 1:
                        continue
                    record = family_record(f'small-{p}-{n}-{s}-{R}', 'small', 0, p, n, s, R)
                    record['random_seed'] = seed_for(record['id'], 20261130)
                    if record['id'] in done:
                        continue
                    status, evidence = reference(record['N'])
                    assert status in ('PRIME', 'COMPOSITE')
                    record.update(reference_status=status, reference_evidence=evidence)
                    append_record(record, stream)
                    count += 1
    return count


def generate_scale(stream, done):
    count = 0
    for family in scale_families():
        target_bits, p, n, s = [family[k] for k in ('target_bits','p','n','s')]
        prefix = family['family_id']
        if sum(label.startswith(prefix+'-') for label in done) == 56:
            continue
        rng = random.Random(seed_for(prefix))
        F = (1 << s)*p**n
        B = 6*F - (1 if F % 3 == 1 else 5)
        seen = set()
        # Unfiltered inputs show the actual proportions of early decisions.
        for i in range(30):
            while True:
                R = rng.randrange(1, B)
                if gcd(R, 6*p) == 1 and R not in seen:
                    seen.add(R)
                    break
            label = f'{prefix}-uniform-{i}'
            if label in done:
                continue
            record = family_record(label, 'uniform', target_bits, p, n, s, R)
            record.update(family)
            status, evidence = reference(record['N'])
            record.update(reference_status=status, reference_evidence=evidence)
            append_record(record, stream)
            count += 1
        # Balanced diagnostic samples are reported separately from uniform data.
        for band, lo, hi in (('low', max(1, F//4), F//2),
                             ('middle', F, 2*F), ('high', 5*F, B)):
            selected = Counter()
            attempts = 0
            while selected['PRIME_CANDIDATE'] < 3 or selected['COMPOSITE'] < 3:
                R = rng.randrange(lo, hi)
                attempts += 1
                if gcd(R, 6*p) != 1 or R in seen:
                    continue
                N = F*R-1
                if small_factor(N):
                    continue
                status, evidence = reference(N)
                if selected[status] >= 3:
                    continue
                selected[status] += 1
                seen.add(R)
                label = f'{prefix}-{band}-{status}-{selected[status]}'
                if label in done:
                    continue
                record = family_record(label, f'balanced_{band}', target_bits, p, n, s, R)
                record.update(family)
                record.update(reference_status=status, reference_evidence=evidence,
                              generation_attempts=attempts, sieve_bound=10000)
                append_record(record, stream)
                count += 1
        # The first eight admissible R immediately below the theorem's bound.
        candidates = (r for r in range(B-1, 0, -1) if gcd(r, 6*p) == 1)
        for i in range(8):
            R = next(candidates)
            label = f'{prefix}-boundary-{i}'
            if label in done:
                continue
            record = family_record(label, 'boundary', target_bits, p, n, s, R)
            record.update(family)
            status, evidence = reference(record['N'])
            record.update(reference_status=status, reference_evidence=evidence, B_minus_R=B-R)
            append_record(record, stream)
            count += 1
        print(f'Generated {prefix}, {count} new inputs', flush=True)
    return count


def generate_large(stream, done):
    count = 0
    seen = {r['N'] for r in read_jsonl(DATA/'large_inputs.jsonl')}
    # Full primality proofs are obtained by the measured algorithm and checked
    # with a separately implemented Dickson recurrence after timing.
    for family in large_families():
        target_bits, p, n, s = [family[k] for k in ('target_bits','p','n','s')]
        F = (1 << s)*p**n
        B = 6*F - (1 if F % 3 == 1 else 5)
        band = family['band']
        lo, hi = {'low':(F//4,F//2),'middle':(F,2*F),'high':(5*F,B)}[band]
        for kind in family['kinds']:
            label = family['family_id']+'-'+kind
            if label in done:
                continue
            if kind == 'C':
                sampling_seed = seed_for(label+'/composite-selection')
                rng = random.Random(sampling_seed)
                start = perf_counter()
                attempts = tested = 0
                while True:
                    attempts += 1
                    R = rng.randrange(lo,hi)
                    if gcd(R,6*p) != 1:
                        continue
                    N = F*R-1
                    if N in seen or small_factor(N):
                        continue
                    tested += 1
                    status,evidence = reference(N)
                    if status == 'COMPOSITE':
                        assert evidence['method']=='strong_MR_witness'
                        break
                record = family_record(label,'large_composite',target_bits,p,n,s,R)
                record.update(family)
                record.update(reference_status='COMPOSITE',
                              reference_evidence=evidence,
                              sampling_method='uniform_R_conditioned_on_compositeness',
                              sampling_seed=sampling_seed,
                              generation_attempts=attempts, generation_tests=tested,
                              generation_seconds=perf_counter()-start,
                              sieve_bound=10000)
                seen.add(N)
                append_record(record,stream)
                count += 1
                print(f'Generated {label}: {record["bits"]} bits, {attempts} R draws, '
                      f'MR witness base {evidence["value"]}, {record["generation_seconds"]:.3f}s',flush=True)
                continue
            rng = random.Random(seed_for(label))
            start = perf_counter()
            attempts = tested = 0
            while True:
                attempts += 1
                R = rng.randrange(lo, hi)
                if gcd(R, 6*p) != 1:
                    continue
                N = F*R-1
                if N in seen or small_factor(N):
                    continue
                tested += 1
                if tested % 50 == 0:
                    print(f'{label}: {attempts} candidates, {tested} GMP tests, '
                          f'{perf_counter()-start:.1f} s', flush=True)
                if gmpy2.is_probab_prime(N, 25):
                    record = family_record(label, 'large_prime', target_bits, p, n, s, R)
                    record.update(family)
                    record.update(reference_status='PRIME_CANDIDATE',
                                  reference_evidence={'method': 'GMP_probable_prime_25'},
                                  generation_attempts=attempts, generation_seconds=perf_counter()-start,
                                  sieve_bound=10000, band=band)
                    append_record(record, stream)
                    seen.add(N)
                    count += 1
                    print(f'Found {label}, {record["bits"]} bits, {perf_counter()-start:.1f} s', flush=True)
                    break
    return count


def read_jsonl(path):
    if not path.exists():
        return []
    return [json.loads(line) for line in path.read_text(encoding='utf-8').splitlines() if line]


def validate(record, deterministic, randomized, backend):
    N, p = record['N'], record['p']
    reference_status = record['reference_status']
    evidence = record['reference_evidence']
    if reference_status == 'COMPOSITE':
        if evidence['method'] == 'proper_factor':
            factor = evidence['value']
            assert 1 < factor < N and N % factor == 0
        else:
            assert strong_mr_witness(N, evidence['value'])
        assert deterministic['status'] in ('COMPOSITE', 'COMPOSITE_ERH')
        assert randomized['status'] != 'PRIME'
    else:
        assert deterministic['status'] == 'PRIME', (record['id'], deterministic)
        assert randomized['status'] in ('PRIME', 'INCONCLUSIVE')
    for result in (deterministic, randomized):
        if 'factor' in result:
            factor = result['factor']
            assert 1 < factor < N and N % factor == 0
        if result['status'] == 'PRIME':
            assert verify_by_dickson(N, p, result['x'], result['y'], backend)
    return 'PRIME' if deterministic['status'] == 'PRIME' else 'COMPOSITE'


def timed(call):
    was_enabled = gc.isenabled()
    gc.disable()
    try:
        wall = perf_counter_ns()
        cpu = process_time_ns()
        result = call()
        cpu = process_time_ns()-cpu
        wall = perf_counter_ns()-wall
    finally:
        if was_enabled:
            gc.enable()
    return plain(result), wall, cpu


def run_suite(args):
    inputs = read_jsonl(DATA / f'{args.suite}_inputs.jsonl')
    output = DATA / f'{args.suite}_{args.backend}_results.jsonl'
    done = {r['id'] for r in read_jsonl(output)}
    # Prime-parameter proofs are checked once, outside every algorithm timer.
    certificates = {int(c['p']):c for c in read_cache().values()}
    for p in sorted({r['p'] for r in inputs}):
        assert trial_prime(p) if p < 2**20 else verify_certificate(certificates[p])
    # Warm-up is outside the timer and uses inputs outside the measured corpus.
    for _ in range(10):
        deterministic_test(499, 5, args.backend)
        randomized_six(499, 5, random.Random(1), args.backend)
    start = perf_counter()
    with output.open('a', encoding='utf-8') as stream:
        for index, record in enumerate(inputs):
            if record['id'] in done:
                continue
            if args.suite == 'large':
                print(f'Start {record["id"]}: N={record["bits"]} bits, '
                      f'p={record["p"].bit_length()} bits, n={record["n"]}',flush=True)
            runs = {'deterministic': [], 'randomized': []}
            outputs = {}
            for repetition in range(args.repeats):
                generator = random.Random(record['random_seed'])
                methods = ['deterministic', 'randomized']
                if repetition % 2:
                    methods.reverse()
                for method in methods:
                    if method == 'deterministic':
                        call = lambda: deterministic_test(record['N'], record['p'], args.backend)
                    else:
                        call = lambda: randomized_six(record['N'], record['p'], generator, args.backend)
                    result, wall_ns, cpu_ns = timed(call)
                    if args.suite == 'large':
                        print(f'  repetition {repetition+1} {method}: '
                              f'{wall_ns/1e9:.3f}s {result["status"]}',flush=True)
                    runs[method].append({'wall_ns': wall_ns, 'cpu_ns': cpu_ns})
                    if method in outputs:
                        assert outputs[method] == result
                    outputs[method] = result
            truth = validate(record, outputs['deterministic'], outputs['randomized'], args.backend)
            result = {**record, 'truth': truth, 'backend': args.backend,
                      'repeats': args.repeats, 'deterministic': outputs['deterministic'],
                      'randomized': outputs['randomized'], 'timings': runs,
                      'det_ms': median(v['wall_ns'] for v in runs['deterministic'])/1e6,
                      'random_ms': median(v['wall_ns'] for v in runs['randomized'])/1e6}
            append_record(result, stream)
            if (index+1) % 100 == 0 or args.suite == 'large':
                print(f'{index+1}/{len(inputs)} {record["id"]} {truth} '
                      f'{outputs["deterministic"]["branch"]} '
                      f'pairs={outputs["deterministic"]["pairs"]} '
                      f'D={result["det_ms"]:.3f}ms R={result["random_ms"]:.3f}ms '
                      f'{outputs["randomized"]["status"]} '
                      f'elapsed={perf_counter()-start:.1f}s', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=('generate', 'run'))
    parser.add_argument('--suite', choices=('small', 'scale', 'large'), required=True)
    parser.add_argument('--backend', choices=('gmp', 'python'), default='gmp')
    parser.add_argument('--repeats', type=int, default=3)
    args = parser.parse_args()
    DATA.mkdir(parents=True, exist_ok=True)
    if not (DATA/'design.json').exists():
        save_json(DESIGN,DATA/'design.json')
    meta = DATA / 'environment.json'
    if not meta.exists():
        save_json({'python': sys.version, 'platform': platform.platform(),
                   'processor': platform.processor(), 'gmpy2': gmpy2.version(),
                   'cpu_name':cpu_model(),
                   'experiment_date':datetime.now(timezone.utc).date().isoformat(),
                   'recorded_at_utc':datetime.now(timezone.utc).isoformat(),
                   'GMP': gmpy2.mp_version(), 'base_seed': BASE_SEED,
                   'timing_clock': 'time.perf_counter_ns', 'parallel_workers': 1,
                   'timing_notes':'Sequential runs; no affinity/frequency lock; '
                       '3 repetitions replay identical random paths; generation, '
                       'parameter certification and external validation excluded.'}, meta)
    if args.action == 'run':
        run_suite(args)
        return
    path = DATA / f'{args.suite}_inputs.jsonl'
    done = {r['id'] for r in read_jsonl(path)}
    start = perf_counter()
    with path.open('a', encoding='utf-8') as stream:
        if args.suite == 'small':
            count = generate_small(stream, done)
        elif args.suite == 'scale':
            count = generate_scale(stream, done)
        else:
            count = generate_large(stream, done)
    print(f'Generated {count} inputs in {perf_counter()-start:.1f}s.', flush=True)


if __name__ == '__main__':
    main()
