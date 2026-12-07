using System;
using System.Collections.Generic;
using System.Diagnostics;
using System.IO;
using System.Linq;
using System.Numerics;
using System.Text;
using System.Text.Json;
using System.Threading;
using System.Threading.Tasks;

// Complete, segmented enumeration. A sieve mark proves that the original
// terminal trace is nonzero modulo a divisor; it does not just test compositeness.
public static class ParallelScanner
{
    private record LocalRule(int Q, int KResidue, int InverseThree, int Order, int PowerResidue);
    private record Spec(int P, int Exponent, BigInteger Power, long KMax, LocalRule[] Rules);
    private record Job(long Id, Spec Spec, long From, long To);

    private static int Inverse(int value, int modulus)
    {
        int r=modulus, next=value, t=0, nextT=1;
        while (next != 0) { int q=r/next; (r,next)=(next,r-q*next); (t,nextT)=(nextT,t-q*nextT); }
        if (r != 1) throw new InvalidOperationException();
        return (t%modulus+modulus)%modulus;
    }

    private static long Admissible(long to) => to-to/3;

    public static void Run(string kind, int threads, string directory, bool small=false)
    {
        var clock=Stopwatch.StartNew();
        if (kind != "rectangle" && kind != "all_k" && kind != "number_bound") throw new ArgumentException(kind);
        if (threads < 1 || threads > 64) throw new ArgumentOutOfRangeException(nameof(threads));
        Directory.CreateDirectory(directory);
        BigInteger bound=kind == "number_bound" ? BigInteger.Pow(10,small ? 8 : 17) : 0;
        int pMax=kind == "rectangle" ? (small ? 43 : 200000) : kind == "all_k" ? (small ? 43 : 1000) : (small ? 233 : 232080);
        int nMax=kind == "rectangle" ? 5 : kind == "all_k" ? 3 : 3;
        if (kind == "number_bound") while (8*BigInteger.Pow(2,nMax+1)-1 <= bound) nMax++;
        long kCap=kind == "rectangle" ? 500 : 0;
        long blockWidth=3L*262144;
        var primes=TraceScanner.Primes(pMax);
        var smallPrimes=TraceScanner.Primes(199).Where(q=>q>=5).Select(q=>(q,order:TraceScanner.Order(q))).ToArray();
        var specs=new List<Spec>();
        for (int exponent=3; exponent<=nMax; exponent++)
        {
            foreach (int p in primes)
            {
                if (p == 3) continue;
                BigInteger pn=BigInteger.Pow(p,exponent);
                if (bound>0 && 8*pn-1>bound) break;
                BigInteger maximum=(pn-1)/8;
                if (kCap>0) maximum=BigInteger.Min(maximum,kCap);
                if (bound>0) maximum=BigInteger.Min(maximum,(bound+1)/(8*pn));
                if (maximum>long.MaxValue) throw new InvalidOperationException("k exceeds supported range");
                long kMax=(long)maximum;
                if (kMax<1) continue;
                var rules=new List<LocalRule>();
                foreach (var item in smallPrimes)
                {
                    int coefficient=(int)(8*(pn%item.q)%item.q);
                    if (coefficient==0) continue; // N=-1 mod q, so q cannot divide N.
                    int inv3=item.q%3==1 ? (2*item.q+1)/3 : (item.q+1)/3;
                    int residue=item.order%4==0 ? (int)(pn%(item.order/2)) : 0;
                    rules.Add(new LocalRule(item.q,Inverse(coefficient,item.q),inv3,item.order,residue));
                }
                specs.Add(new Spec(p,exponent,pn,kMax,rules.ToArray()));
            }
        }
        long expected=specs.Sum(s=>Admissible(s.KMax));
        long expectedP2=specs.Where(s=>s.P==2).Sum(s=>Admissible(s.KMax));
        IEnumerable<Job> Jobs()
        {
            long id=0;
            // Long jobs are split into independently auditable contiguous k blocks.
            foreach (var spec in specs.OrderByDescending(s=>s.KMax))
                for (long from=1; from<=spec.KMax; from+=blockWidth)
                    yield return new Job(id++,spec,from,Math.Min(spec.KMax,from+blockWidth-1));
        }
        var sync=new object();
        long total=0,rejected=0,traces=0,zeros=0,both=0,p2Total=0,p2Direct=0,bigTraces=0,completed=0;
        double nextProgress=30;
        using var candidates=new StreamWriter(Path.Combine(directory,"needs_hybrid.jsonl"),false,new UTF8Encoding(false));
        using var blocks=new StreamWriter(Path.Combine(directory,"per_block.jsonl"),false,new UTF8Encoding(false));
        using var samples=new StreamWriter(Path.Combine(directory,"direct_certificate_samples.jsonl"),false,new UTF8Encoding(false));
        Parallel.ForEach(Jobs(),new ParallelOptions {MaxDegreeOfParallelism=threads},job=>
        {
            var spec=job.Spec;
            int allowed=(int)(spec.Power%3);
            long first=job.From+(allowed-job.From%3+3)%3;
            int selected=first>job.To ? 0 : (int)((job.To-first)/3+1);
            long admissible=Admissible(job.To)-Admissible(job.From-1);
            var mask=new byte[selected];
            long localRejected=admissible-selected;
            foreach (var rule in spec.Rules)
            {
                int firstIndex=(int)(((rule.KResidue-first%rule.Q+rule.Q)%rule.Q)*rule.InverseThree%rule.Q);
                for (int index=firstIndex; index<selected; index+=rule.Q)
                {
                    if (mask[index]!=0) continue;
                    long k=first+3L*index;
                    if (rule.Order%4!=0 || 2*(k%(rule.Order/2))*rule.PowerResidue%(rule.Order/2)!=rule.Order/4)
                    { mask[index]=1; localRejected++; }
                }
            }
            long localTraces=0,localZeros=0,localBoth=0,localBig=0,localP2Direct=0;
            var candidateLines=new List<string>();
            string directSample=null;
            bool power64=spec.Power<=ulong.MaxValue;
            ulong pn64=power64 ? (ulong)spec.Power : 0;
            for (int index=0; index<selected; index++)
            {
                if (mask[index]!=0) continue;
                long k=first+3L*index;
                localTraces++;
                BigInteger N,previous;
                if (power64 && (UInt128)8*(ulong)k*pn64<=(UInt128)ulong.MaxValue)
                {
                    ulong full=8*(ulong)k*pn64, modulus=full-1;
                    if (TraceScanner.Trace64(full/4,4,modulus)!=0) continue;
                    previous=TraceScanner.Trace64(full/(4*(ulong)spec.P),4,modulus);
                    N=modulus;
                }
                else
                {
                    localBig++;
                    N=8*k*spec.Power-1;
                    if (TraceScanner.TraceBig((N+1)/4,4,N)!=0) continue;
                    previous=TraceScanner.TraceBig((N+1)/(4*spec.P),4,N);
                }
                localZeros++;
                if (spec.P==2)
                {
                    if (previous==0) throw new InvalidOperationException("Impossible p=2 trace pair");
                    localP2Direct++;
                }
                if (previous==0)
                {
                    localBoth++;
                    candidateLines.Add(JsonSerializer.Serialize(new {p=spec.P,n=spec.Exponent,k,N=N.ToString(),previous_trace="0",terminal_trace="0",block_id=job.Id}));
                }
                else if (directSample==null)
                    directSample=JsonSerializer.Serialize(new {p=spec.P,n=spec.Exponent,k,N=N.ToString(),previous_trace=previous.ToString(),terminal_trace="0",x=4,y=2,reason=spec.P==2 ? "P2_ORDER_BOUND" : "THEOREM_7",block_id=job.Id});
            }
            if (localRejected+localTraces!=admissible) throw new InvalidOperationException("Count mismatch");
            lock (sync)
            {
                total+=admissible; rejected+=localRejected; traces+=localTraces; zeros+=localZeros; both+=localBoth;
                bigTraces+=localBig; p2Direct+=localP2Direct; if(spec.P==2) p2Total+=admissible; completed++;
                foreach(var line in candidateLines) candidates.WriteLine(line);
                if(directSample!=null) samples.WriteLine(directSample);
                blocks.WriteLine(JsonSerializer.Serialize(new {block_id=job.Id,p=spec.P,n=spec.Exponent,k_from=job.From,k_to=job.To,k_max=spec.KMax,admissible,local_rejected=localRejected,full_trace_evaluations=localTraces,trace_zero=localZeros,previous_zero=localBoth,direct_certificates=localZeros-localBoth,bigint_trace_evaluations=localBig}));
                if(clock.Elapsed.TotalSeconds>=nextProgress)
                {
                    Console.WriteLine(JsonSerializer.Serialize(new {progress_case=kind,completed_blocks=completed,admissible=total,expected,seconds=clock.Elapsed.TotalSeconds}));
                    candidates.Flush(); blocks.Flush(); samples.Flush(); nextProgress=clock.Elapsed.TotalSeconds+30;
                }
            }
        });
        candidates.Flush(); blocks.Flush(); samples.Flush();
        if(total!=expected || p2Total!=expectedP2) throw new InvalidOperationException("Incomplete enumeration");
        var summary=new {method="complete_parallel_segmented_sieve",case_name=kind,threads,small_check=small,p_max=pMax,n_min=3,n_max=nMax,k_cap=kCap,N_inclusive_bound=bound.ToString(),block_width=blockWidth,specifications=specs.Count,completed_blocks=completed,admissible=total,local_rejected=rejected,full_trace_evaluations=traces,trace_zero=zeros,previous_zero=both,direct_certificates=zeros-both,p2_admissible=p2Total,p2_direct_certificates=p2Direct,bigint_trace_evaluations=bigTraces,previous_zero_only=true,candidates_file="needs_hybrid.jsonl",seconds=clock.Elapsed.TotalSeconds};
        var json=JsonSerializer.Serialize(summary,new JsonSerializerOptions {WriteIndented=true});
        File.WriteAllText(Path.Combine(directory,"scan_summary.json"),json);
        Console.WriteLine(json);
    }
}
