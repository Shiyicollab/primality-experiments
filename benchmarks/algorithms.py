"""Algorithms 1 and 2 of the supplied 16-page manuscript (2026-11-30).

The integer p is assumed certified prime, as in the manuscript.  All decisions,
loop order, and return branches follow the manuscript.  Equation (5.5) has its
two indices transposed; the verifier implements (3.3), (5.4), and the prose
acceptance condition v0 == 0 and z0 != 0.

Adapted from experiments_20261130/primality.py in the existing workspace.
The arithmetic backend can be GMP (gmpy2) or Python's built-in integers.
"""

from math import gcd

try:
    import gmpy2
except ImportError:
    gmpy2 = None


def integer_type(backend):
    if backend == 'python':
        return int
    if backend == 'gmp' and gmpy2 is not None:
        return gmpy2.mpz
    raise RuntimeError('The GMP backend requires gmpy2; use --backend python otherwise.')


def parameters(N, p, backend='gmp'):
    cast = integer_type(backend)
    N = cast(N)
    if N < 19 or p < 5 or p % 2 == 0:
        raise ValueError('N >= 19 and a certified odd prime p != 3 are required.')
    L = N + 1
    R = L
    s = n = 0
    while R % 2 == 0:
        s += 1
        R //= 2
    while R % p == 0:
        n += 1
        R //= p
    F = (1 << s) * p**n
    B = 6*F - (1 if F % 3 == 1 else 5)
    if s < 2 or n < 1 or L % 3 == 0 or R >= B:
        raise ValueError('The input does not satisfy (3.1)-(3.2).')
    return N, L, s, n, F, R


def multiply(left, right, modulus):
    a, b = left
    c, d = right
    ac, bd = a*c, b*d
    return ((ac + 3*bd) % modulus,
            ((a+b)*(c+d) - ac - bd) % modulus)


def power(base, exponent, modulus):
    """Right-to-left binary exponentiation in (Z/NZ)[t]/(t^2-3)."""
    result = (modulus*0 + 1, modulus*0)
    base = (base[0] % modulus, base[1] % modulus)
    exponent = int(exponent)
    while exponent:
        if exponent & 1:
            result = multiply(result, base, modulus)
        a, b = base
        base = ((a*a + 3*b*b) % modulus, (2*a*b) % modulus)
        exponent >>= 1
    return result


def norm_one(a, b, norm, N):
    inverse = pow(norm, -1, N)
    return ((a*a + 3*b*b)*inverse % N, 2*a*b*inverse % N)


def verify(N, p, x, y):
    if (x*x - 3*y*y) % N != 4:
        return False
    inverse_two = (N + 1)//2
    w = (x*inverse_two % N, y*inverse_two % N)
    z = power(w, (N + 1)//(4*p), N)
    v = power(z, p, N)
    return v[0] == 0 and z[0] != 0


def deterministic_test(N, p, backend='gmp'):
    N, L, s, n, F, R = parameters(N, p, backend)
    ell = (int(N) - 1).bit_length()
    H = 20*ell + 50
    E = (N*N - 1)//p
    common = {'pairs': 0, 'power_tests': 0, 'H': H,
              'pair_bound': (2*H+1)**2}
    if N % 3 == 0:
        return {**common, 'status': 'COMPOSITE', 'branch': 'D03_FACTOR_3', 'factor': 3}
    if s == 2:
        delta = pow(N*0 + 3, (N-3)//4, N)
        if (3*delta*delta + 1) % N:
            return {**common, 'status': 'COMPOSITE', 'branch': 'D06_SCALAR'}
        alpha = (N*0, delta)
    else:
        alpha = (N*0 + 2, N*0 + 1)
    g_two = power(alpha, p**n*R, N)
    pairs = power_tests = 0
    for a in range(-H, H+1):
        for b in range(-H, H+1):
            pairs += 1
            norm = (a*a - 3*b*b) % N
            factor = gcd(norm, N)
            details = {**common, 'pairs': pairs, 'power_tests': power_tests, 'a': a, 'b': b}
            if 1 < factor < N:
                return {**details, 'status': 'COMPOSITE', 'branch': 'D15_NORM_GCD', 'factor': factor}
            if factor != 1:
                continue
            power_tests += 1
            if power((a, b), E, N) == (1, 0):
                continue
            v = norm_one(a, b, norm, N)
            g_p = power(v, (1 << s)*R, N)
            w = multiply(g_two, g_p, N)
            x, y = 2*w[0] % N, 2*w[1] % N
            details.update(power_tests=power_tests, x=x, y=y)
            if verify(N, p, x, y):
                return {**details, 'status': 'PRIME', 'branch': 'D23_PRIME'}
            return {**details, 'status': 'COMPOSITE', 'branch': 'D25_VERIFY_FAIL'}
    return {**common, 'pairs': pairs, 'power_tests': power_tests,
            'status': 'COMPOSITE_ERH', 'branch': 'D30_EXHAUSTED'}


def randomized_trial(N, p, generator):
    a, b = generator.randrange(int(N)), generator.randrange(int(N))
    while a == 0 and b == 0:
        a, b = generator.randrange(int(N)), generator.randrange(int(N))
    # Conversion prevents the random input coefficients from doing expensive
    # built-in integer multiplication in an otherwise GMP experiment.
    a, b = N*0+a, N*0+b
    norm = (a*a - 3*b*b) % N
    factor = gcd(norm, N)
    details = {'a': a, 'b': b}
    if 1 < factor < N:
        return {**details, 'status': 'COMPOSITE', 'branch': 'R04_NORM_GCD', 'factor': factor}
    if factor == N:
        return {**details, 'status': 'COMPOSITE', 'branch': 'R07_ZERO_NORM'}
    w = norm_one(a, b, norm, N)
    z = power(w, (N+1)//(4*p), N)
    factor = gcd(z[0], N)
    if 1 < factor < N:
        return {**details, 'status': 'COMPOSITE', 'branch': 'R13_PREVIOUS_GCD', 'factor': factor}
    if factor == N:
        return {**details, 'status': 'INCONCLUSIVE', 'branch': 'R16_PREVIOUS_ZERO'}
    v = power(z, p, N)
    if v[0] == 0:
        return {**details, 'status': 'PRIME', 'branch': 'R21_PRIME',
                'x': 2*w[0] % N, 'y': 2*w[1] % N}
    factor = gcd(v[0], N)
    if 1 < factor < N:
        return {**details, 'status': 'COMPOSITE', 'branch': 'R25_TERMINAL_GCD', 'factor': factor}
    return {**details, 'status': 'INCONCLUSIVE', 'branch': 'R27_NO_CERTIFICATE'}


def randomized_six(N, p, generator, backend='gmp'):
    """At most six trials, with no deterministic fallback.

    The common preliminary 3|N test is specified in Section 5, page 7, even
    though it is outside the displayed Algorithm 1 pseudocode.
    """
    N, *_ = parameters(N, p, backend)
    if N % 3 == 0:
        return {'status': 'COMPOSITE', 'branch': 'R00_FACTOR_3', 'factor': 3,
                'trials': 0, 'history': []}
    history = []
    for trial in range(1, 7):
        result = randomized_trial(N, p, generator)
        history.append(result['branch'])
        if result['status'] != 'INCONCLUSIVE':
            return {**result, 'trials': trial, 'history': history}
    return {**result, 'branch': 'R6_INCONCLUSIVE', 'trials': 6, 'history': history}


def dickson(index, x, modulus):
    """Independent scalar verifier, using adjacent Dickson polynomial values."""
    a, b = modulus*0+2, x % modulus
    for bit in bin(int(index))[2:]:
        middle = (a*b-x) % modulus
        if bit == '0':
            a, b = (a*a-2) % modulus, middle
        else:
            a, b = middle, (b*b-2) % modulus
    return a


def verify_by_dickson(N, p, x, y, backend='gmp'):
    cast = integer_type(backend)
    N, x, y = cast(N), cast(x), cast(y)
    return ((x*x - 3*y*y) % N == 4
            and dickson((N+1)//4, x, N) == 0
            and dickson((N+1)//(4*p), x, N) != 0)
