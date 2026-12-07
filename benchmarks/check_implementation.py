"""Independent small-integer checks for the benchmark implementation."""

import json
from math import gcd, isqrt
import random

import environment
from algorithms import (deterministic_test, randomized_six, dickson, power,
                        verify_by_dickson, parameters)
from run_experiments import DATA, plain, save_json
from prime_certificates import certified_prime, verify_certificate
import prime_certificates as parameter_proofs


def trial_prime(N):
    return N >= 2 and all(N % d for d in range(2, isqrt(N)+1))


def main():
    recurrence_checks = 0
    for N in range(3, 100, 2):
        for x in (0, 1, 4, 7):
            a, b = 2 % N, x % N
            for index in range(40):
                assert dickson(index, x, N) == a
                a, b = b, (x*b-a) % N
                recurrence_checks += 1
        for index in range(30):
            assert dickson(index, 4, N) == 2*power((2, 1), index, N)[0] % N
    inputs = 0
    branches = set()
    for N in range(19, 5000, 4):
        for p in (5, 7, 11, 13, 17):
            try:
                parameters(N, p, 'python')
            except ValueError:
                continue
            truth = trial_prime(N)
            result = deterministic_test(N, p, 'python')
            assert (result['status'] == 'PRIME') == truth, (N, p, result)
            assert result == plain(deterministic_test(N, p, 'gmp'))
            branches.add(result['branch'])
            for backend in ('python', 'gmp'):
                randomized = randomized_six(N, p, random.Random(N), backend)
                if randomized['status'] != 'INCONCLUSIVE':
                    assert (randomized['status'] == 'PRIME') == truth
                if randomized['status'] == 'PRIME':
                    assert verify_by_dickson(N, p, randomized['x'], randomized['y'], backend)
            inputs += 1
    # Small fixed parameter primes; large p has a separate recursive proof.
    parameter_primes = (5, 7, 11, 13, 17, 31, 101, 1009)
    assert all(trial_prime(p) for p in parameter_primes)
    parameter, certificate=certified_prime(2**127,2**128,'selftest-128')
    assert verify_certificate(certificate)
    altered=dict(certificate); altered['a']=1
    assert not verify_certificate(altered)
    # Reproduce the exhausted narrow progression in an isolated cache.
    label='S128-large-n2-s8'
    cached=parameter_proofs.read_cache()
    narrow_check='not yet available'
    if label+'/q' in cached:
        from math import floor
        exponent=27.5
        lo=((1<<floor(exponent))*int(2**(exponent-floor(exponent))*(1<<40)))>>40
        hi=lo+lo//256
        qcert=cached[label+'/q']; q=qcert['p']
        first=(lo-1+2*q-1)//(2*q); last=(hi-2)//(2*q)+1
        assert all(not trial_prime(2*r*q+1) for r in range(first,last))
        previous_cache=parameter_proofs.CACHE
        parameter_proofs.CACHE=DATA/'narrow_interval_regression_cache.json'
        try:
            _, proof=certified_prime(lo,hi,label,cache={label+'/q':qcert})
            assert proof['auxiliary_prime_restarts']>=1 and verify_certificate(proof)
            narrow_check='PASS: exhausted auxiliary progression replaced, prime certificate verified'
        finally:
            parameter_proofs.CACHE=previous_cache
    report = {'status': 'PASS', 'scalar_recurrence_checks': recurrence_checks,
              'small_admissible_inputs': inputs, 'backends_agree': True,
              'parameter_primes_certified_by_trial_division': list(parameter_primes),
              'recursive_parameter_certificate_selftest':'PASS: 128-bit certificate accepted, altered witness rejected',
              'narrow_interval_regression':narrow_check,
              'observed_deterministic_branches': sorted(branches)}
    DATA.mkdir(exist_ok=True)
    save_json(report, DATA / 'implementation_checks.json')
    print(json.dumps(report))


if __name__ == '__main__':
    main()
