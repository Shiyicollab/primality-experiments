using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Numerics;
using System.Text;
using System.Text.Json;

// Exhaustive scans of explicit (p,k) boxes. BigInteger handles N >= 2^64.
// A local filter rejects only values whose original trace is provably nonzero
// modulo a known divisor. Merely finding a factor never discards a trace-zero N.
public static class TraceScanner
{
    public static List<int> Primes(int limit)
    {
        var marked = new bool[limit + 1];
        var primes = new List<int>();
        for (int p = 2; p <= limit; p++)
        {
            if (marked[p]) continue;
            primes.Add(p);
            if ((long)p * p <= limit)
                for (int j = p * p; j <= limit; j += p) marked[j] = true;
        }
        return primes;
    }

    public static ulong Trace64(ulong index, ulong x, ulong modulus)
    {
        ulong a = 2 % modulus, b = x % modulus;
        x %= modulus;
        int top = 63 - BitOperations.LeadingZeroCount(index);
        for (int bit = top; bit >= 0; bit--)
        {
            ulong middle = (ulong)(((UInt128)a * b + modulus - x) % modulus);
            if (((index >> bit) & 1) == 0)
            {
                a = (ulong)(((UInt128)a * a + modulus - 2) % modulus);
                b = middle;
            }
            else
            {
                a = middle;
                b = (ulong)(((UInt128)b * b + modulus - 2) % modulus);
            }
        }
        return a;
    }

    public static BigInteger TraceBig(BigInteger index, BigInteger x, BigInteger modulus)
    {
        BigInteger a = 2 % modulus, b = x % modulus;
        x %= modulus;
        for (int bit = (int)index.GetBitLength() - 1; bit >= 0; bit--)
        {
            BigInteger middle = (a*b + modulus - x) % modulus;
            if (((index >> bit) & 1) == 0)
            {
                a = (a*a + modulus - 2) % modulus;
                b = middle;
            }
            else
            {
                a = middle;
                b = (b*b + modulus - 2) % modulus;
            }
        }
        return a;
    }

    public static int Order(int prime)
    {
        int a = 1, b = 0;
        for (int d = 1; d <= prime + 1; d++)
        {
            int next = (2*a + 3*b) % prime;
            b = (a + 2*b) % prime;
            a = next;
            if (a == 1 && b == 0) return d;
        }
        throw new InvalidOperationException("Order not found");
    }

    public static void Run(int pMax, long kCap, string outputDirectory, int pMin = 2, bool previousZeroOnly = true, string nMax = "", int exponent = 3)
    {
        if (pMax < 2 || pMax > 200000 || kCap < 0 || exponent < 3 || pMin < 2)
            throw new ArgumentOutOfRangeException("Use 2 <= pMax <= 200000, kCap >= 0, exponent >= 3, pMin >= 2");
        BigInteger numberBound = string.IsNullOrEmpty(nMax) ? 0 : BigInteger.Parse(nMax);
        Directory.CreateDirectory(outputDirectory);
        var clock = Stopwatch.StartNew();
        var sieve = new List<(int Prime, int Order)>();
        foreach (int q in Primes(199))
            if (q >= 5) sieve.Add((q, Order(q)));
        long total = 0, localRejected = 0, traces = 0, passes = 0, previousZero = 0;
        long p2Admissible = 0, p2Direct = 0, bigIntegerTraces = 0;
        string candidatesFile = previousZeroOnly ? "needs_hybrid.jsonl" : "trace_zero.jsonl";
        using var found = new StreamWriter(Path.Combine(outputDirectory, candidatesFile), false, new UTF8Encoding(false));
        using var perPrime = new StreamWriter(Path.Combine(outputDirectory, "per_prime.jsonl"), false, new UTF8Encoding(false));
        using var directSamples = new StreamWriter(Path.Combine(outputDirectory, "direct_certificate_samples.jsonl"), false, new UTF8Encoding(false));
        foreach (int p in Primes(pMax))
        {
            if (p == 3 || p < pMin) continue;
            BigInteger primePower = BigInteger.Pow(p, exponent);
            if (numberBound > 0 && 8*primePower-1 > numberBound) break;
            if (primePower > long.MaxValue) throw new ArgumentOutOfRangeException("p^n exceeds the supported scan range");
            long cube = (long)primePower;
            long kMax = (cube-1)/8;
            if (kCap > 0) kMax = Math.Min(kMax, kCap);
            if (numberBound > 0)
                kMax = (long)BigInteger.Min(kMax, (numberBound+1)/(8*(BigInteger)cube));
            var before = new long[] {total, localRejected, traces, passes, previousZero};
            // The required N=1 mod 3 condition discards exactly the wrong k
            // residue, because P_(2j)(4) = 2 mod 3 for every j.
            int allowedResidue = cube % 3 == 1 ? 1 : 2;
            long admissible = kMax - kMax/3;
            checked { total += admissible; }
            if (p == 2) p2Admissible += admissible;
            long selected = kMax < allowedResidue ? 0 : (kMax-allowedResidue)/3+1;
            localRejected += admissible - selected;
            for (long k = allowedResidue; k <= kMax; k += 3)
            {
                bool rejected = false;
                foreach (var item in sieve)
                {
                    long q = item.Prime;
                    long nResidue = (8*(k%q) * (cube%q) + q-1) % q;
                    if (nResidue != 0) continue;
                    int d = item.Order;
                    if (d % 4 != 0 || 2*(k%(d/2)) * (cube%(d/2)) % (d/2) != d/4)
                    {
                        rejected = true;
                        break;
                    }
                }
                if (rejected) {localRejected++; continue;}
                traces++;
                UInt128 full = (UInt128)8 * (ulong)k * (ulong)cube;
                BigInteger modulus;
                BigInteger previous;
                if (full <= (UInt128)ulong.MaxValue)
                {
                    ulong n = (ulong)full-1;
                    if (Trace64((ulong)(full/4), 4, n) != 0) continue;
                    previous = Trace64((ulong)(full/(4*(ulong)p)), 4, n);
                    modulus = n;
                }
                else
                {
                    bigIntegerTraces++;
                    modulus = (BigInteger)full-1;
                    if (TraceBig((modulus+1)/4, 4, modulus) != 0) continue;
                    previous = TraceBig((modulus+1)/(4*p), 4, modulus);
                }
                passes++;
                // P_2(x)=x^2-2 forbids two zero terms modulo this odd N>2.
                // For p=2, a zero terminal trace proves primality by the 2-power
                // order bound q >= 2^v2(N+1)-1 > sqrt(N), not the odd-p theorem.
                if (p == 2)
                {
                    if (previous == 0) throw new InvalidOperationException("Impossible p=2 trace pair");
                    p2Direct++;
                }
                if (previous == 0) previousZero++;
                else if (passes-previousZero <= 16 || (passes-previousZero) % 4096 == 0)
                    directSamples.WriteLine(JsonSerializer.Serialize(new {p, n=exponent, k, N=modulus.ToString(), previous_trace=previous.ToString(), terminal_trace="0", x=4, y=2, reason=p == 2 ? "P2_ORDER_BOUND" : "THEOREM_7"}));
                if (!previousZeroOnly || previous == 0)
                    found.WriteLine(JsonSerializer.Serialize(new {p, n=exponent, k, N=modulus.ToString(), previous_trace=previous.ToString(), terminal_trace="0", S0=exponent == 3 ? previous.ToString() : null, S1=exponent == 3 ? "0" : null}));
            }
            perPrime.WriteLine(JsonSerializer.Serialize(new {p, k_max=kMax, admissible=total-before[0], local_rejected=localRejected-before[1], full_trace_evaluations=traces-before[2], trace_zero=passes-before[3], previous_zero=previousZero-before[4], direct_certificates=passes-before[3]-(previousZero-before[4])}));
            found.Flush();
            perPrime.Flush();
            if (pMax <= 1000 || p % 1000 < 10)
                Console.WriteLine($"p={p}, candidates={total}, trace_zero={passes}, seconds={clock.Elapsed.TotalSeconds:F2}");
        }
        var summary = new {method="exhaustive_box", p_min=pMin, p_max=pMax, k_cap=kCap, N_inclusive_bound=numberBound.ToString(), n=exponent, admissible=total,
            local_rejected=localRejected, full_trace_evaluations=traces, trace_zero=passes,
            previous_zero=previousZero, direct_certificates=previousZeroOnly ? passes-previousZero : 0,
            p2_admissible=p2Admissible, p2_direct_certificates=p2Direct, bigint_trace_evaluations=bigIntegerTraces,
            previous_zero_only=previousZeroOnly, candidates_file=candidatesFile,
            seconds=clock.Elapsed.TotalSeconds};
        string json = JsonSerializer.Serialize(summary, new JsonSerializerOptions {WriteIndented=true});
        File.WriteAllText(Path.Combine(outputDirectory, "scan_summary.json"), json);
        Console.WriteLine(json);
    }
}
