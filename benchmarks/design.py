"""Fixed design, chosen before inspecting the new benchmark outcomes."""
from math import log2, sqrt
from prime_certificates import prime_near_power

TARGET_BITS = (128, 256, 512, 1024, 2048, 4096)
S_VALUES = (2, 3, 4, 8, 16)


def scale_families():
    for target in TARGET_BITS:
        for p in (5, 17, 101, 1009):
            for s in S_VALUES:
                n = max(1, round((target/2-s-1)/log2(p)))
                yield {'family_id': f'S{target}-small-p{p}-s{s}', 'target_bits': target,
                       'regime': 'small_p', 'p': p, 'n': n, 's': s}
        for n in (1, 2):
            for s in S_VALUES:
                label = f'S{target}-large-n{n}-s{s}'
                p = prime_near_power((target/2-s-1)/n, n, label)
                yield {'family_id': label, 'target_bits': target,
                       'regime': 'large_p', 'p': p, 'n': n, 's': s}


def large_families():
    # Five prime cases plus five composites in each regime. Profiles 1--4
    # are matched P/C pairs; profile 5 is P, profile 6 is a 32768-bit C.
    profiles = [(1,8192,2,'low','PC'), (2,8192,3,'middle','PC'),
                (3,16384,4,'low','PC'), (4,16384,8,'high','PC'),
                (5,16384,3,'middle','P'), (6,32768,3,'high','C')]
    for regime in ('small_p', 'middle', 'large_p'):
        for index, target, s, band, kinds in profiles:
            label = f'L-{regime}-{index}'
            if regime == 'small_p':
                p = (5,17,101,7,31,13)[index-1]
                n = round((target/2-s-1)/log2(p))
            else:
                n = ((1,2,1,2,3,2)[index-1] if regime == 'large_p'
                     else round(sqrt(target/2-s-1)))
                p = prime_near_power((target/2-s-1)/n, n, label)
            yield {'family_id': label, 'regime': regime, 'profile': index,
                   'target_bits': target, 'p': p, 'n': n, 's': s,
                   'band': band, 'kinds': kinds}


DESIGN = {
 'version':'2026-12-01', 'base_seed':20261201,
 'scale':{'families':180,'inputs_per_family':56,'inputs':10080,
          'small_p_families':120,'large_p_families':60,
          'targets':list(TARGET_BITS),'s_values':list(S_VALUES),
          'small_p':[5,17,101,1009],'large_p_n':[1,2],
          'uniform_per_family':30,'balanced_per_band':{'PRIME':3,'COMPOSITE':3},
          'bands':{'low':'[F/4,F/2)','middle':'[F,2F)','high':'[5F,B(F))'},
          'boundary_per_family':8,'sieve_bound_balanced':10000},
 'large':{'inputs':30,'per_regime':10,'primes_per_regime':5,'composites_per_regime':5,
          'targets':[8192,16384,32768],
          'small_p':[5,17,101,7,31,13], 'large_p_n':[1,2,1,2,3,2],
          'middle_n':'round(sqrt(target_bits/2-s-1))',
          'prime_targets':[8192,8192,16384,16384,16384],
          'composite_targets':[8192,8192,16384,16384,32768],
          'composite_selection':'uniform_R_then_independent_strong_MR_witness',
          'composite_sampling_seed':'seed_for(input_id + /composite-selection)',
          'reject_duplicate_N':True,'sieve_bound':10000},
 'timing':{'repetitions':3,'randomized_max_trials':6,
           'same_random_path_per_repetition':True,'sequential_workers':1,
           'generation_and_external_verification_timed':False},
 'legacy':{'small_inputs':20129,'source':'benchmark_R_BF_20261130',
           'new_scale_replaces_old_scale':True,'new_large_replaces_old_large':True},
 'interpretation':{'undecided_counts_are_subsets':True,
                   'same_inputs_for_both_algorithms':True,
                   'balanced_selection_uses_no_algorithm_runtime_or_search_length':True,
                   'report_uniform_balanced_boundary_separately':True}
}
