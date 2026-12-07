"""Reproducible parameter primes with elementary, independently checkable proofs.

For p = 2*r*q+1, q is already certified and q*q > p.  A certificate a
satisfies a^(p-1)=1 (mod p) and gcd(a^((p-1)/q)-1,p)=1.  Every prime
divisor of p must then be 1 modulo q, hence greater than sqrt(p).
GMP probable-prime screening selects candidates; it is not the proof.
"""
import hashlib
import json
from math import gcd, isqrt, floor
from pathlib import Path
import random
from time import perf_counter

import environment
import gmpy2

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'data' / 'parameter_certificates.json'
BASE_SEED = 20261201


def seed_for(label):
    return int.from_bytes(hashlib.sha256(f'{BASE_SEED}|{label}'.encode()).digest()[:16], 'big')


def trial_prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p)+1))


def verify_certificate(cert):
    p = int(cert['p'])
    if cert['method'] == 'trial_division':
        return p.bit_length() <= 20 and trial_prime(p)
    if cert['method'] != 'Pocklington_single_q':
        return False
    q, a = int(cert['q']['p']), int(cert['a'])
    return (verify_certificate(cert['q']) and q*q > p and (p-1) % q == 0
            and 1 < a < p and pow(a, p-1, p) == 1
            and gcd(pow(a, (p-1)//q, p)-1, p) == 1)


def read_cache():
    return json.loads(CACHE.read_text()) if CACHE.exists() else {}


def save_cache(cache):
    CACHE.parent.mkdir(exist_ok=True)
    temporary = CACHE.with_suffix('.tmp')
    temporary.write_text(json.dumps(cache, separators=(',', ':')), encoding='utf-8')
    temporary.replace(CACHE)


def certified_prime(lo, hi, label, cache=None):
    """Select a prime in [lo,hi); persist completed recursive proof nodes."""
    if cache is None:
        cache = read_cache()
    if label in cache:
        cert = cache[label]
        assert lo <= int(cert['p']) < hi
        return int(cert['p']), cert
    assert 3 <= lo < hi
    rng = random.Random(seed_for('parameter|' + label))
    started = perf_counter()
    attempts = 0
    if hi.bit_length() <= 20:
        while True:
            attempts += 1
            p = rng.randrange(lo, hi) | 1
            if p < hi and trial_prime(p):
                cert = {'p': p, 'method': 'trial_division'}
                break
    else:
        qbits = hi.bit_length()//2 + 2
        q, qcert = certified_prime(1 << (qbits-1), 1 << qbits, label+'/q', cache)
        rlo = max(1, (lo-1+2*q-1)//(2*q))
        rhi = (hi-2)//(2*q) + 1
        assert q*q > hi
        seen_r=set()
        q_restarts=0
        while True:
            # A narrow interval can contain no prime of the form 2*r*q+1
            # for this particular q. Detect exhaustion instead of sampling
            # the same finite set forever. Previously successful searches
            # keep exactly the same draws and selected prime.
            if rlo>=rhi or (rhi-rlo<=10000 and len(seen_r)==rhi-rlo):
                q_restarts+=1
                q,qcert=certified_prime(1 << (qbits-1),1 << qbits,
                                       label+f'/q_retry_{q_restarts}',cache)
                rlo=max(1,(lo-1+2*q-1)//(2*q))
                rhi=(hi-2)//(2*q)+1
                seen_r.clear()
                continue
            attempts += 1
            r = rng.randrange(rlo, rhi)
            if rhi-rlo<=10000:
                if r in seen_r:
                    continue
                seen_r.add(r)
            p = 2*r*q+1
            if not gmpy2.is_probab_prime(p, 25):
                continue
            for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29):
                if (gmpy2.powmod(a, p-1, p) == 1
                        and gmpy2.gcd(gmpy2.powmod(a, 2*r, p)-1, p) == 1):
                    cert = {'p': p, 'method': 'Pocklington_single_q', 'a': a, 'q': qcert,
                            'auxiliary_prime_restarts':q_restarts}
                    break
            else:
                continue
            break
    cert.update(label=label, generation_attempts=attempts,
                generation_seconds=perf_counter()-started)
    cache[label] = cert
    save_cache(cache)
    if not label.endswith('/q'):
        print(f'Parameter prime {label}: {p.bit_length()} bits, '
              f'{attempts} candidates, {perf_counter()-started:.2f}s', flush=True)
    return p, cert


def prime_near_power(exponent, n, label):
    """A narrow interval near 2**exponent, using fixed-point arithmetic."""
    integer = floor(exponent)
    mantissa = int(2**(exponent-integer)*(1 << 40))
    lo = ((1 << integer)*mantissa) >> 40
    hi = lo + max(100, lo//(128*n))
    return certified_prime(lo, hi, label)[0]

