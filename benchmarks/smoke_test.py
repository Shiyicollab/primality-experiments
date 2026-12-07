"""Quick, non-timing check of the published code and exact small input generator."""
import io
import json
import random

import environment
from algorithms import deterministic_test, randomized_six, verify_by_dickson
from run_experiments import DATA, generate_small, read_jsonl, plain


def main():
    stream = io.StringIO()
    assert generate_small(stream, set()) == 20129
    generated = [json.loads(line) for line in stream.getvalue().splitlines()]
    archived = {r['id']: r for r in read_jsonl(DATA / 'small_inputs.jsonl')}
    fields = ('id', 'p', 'n', 's', 'R', 'F', 'B', 'N', 'random_seed',
              'reference_status', 'reference_evidence')
    for row in generated:
        assert all(row[k] == archived[row['id']][k] for k in fields), row['id']
    examples = [('small-5-1-2-1', True), ('small-11-2-4-875', False)]
    for label, prime in examples:
        row = archived[label]
        outputs = []
        for backend in ('python', 'gmp'):
            result = plain(deterministic_test(row['N'], row['p'], backend))
            assert (result['status'] == 'PRIME') == prime
            if prime:
                assert verify_by_dickson(row['N'], row['p'], result['x'], result['y'], backend)
            rnd = randomized_six(row['N'], row['p'], random.Random(row['random_seed']), backend)
            assert rnd['status'] == 'INCONCLUSIVE' or (rnd['status'] == 'PRIME') == prime
            outputs.append(result)
        assert outputs[0] == outputs[1]
    assert outputs[0]['pairs'] == 194 and outputs[0]['factor'] == 251
    print('PASS: all 20,129 small inputs and seeds reproduced; two arithmetic backends agree.')


if __name__ == '__main__':
    main()
