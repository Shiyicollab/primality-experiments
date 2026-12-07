"""Independently verify every primality certificate in a hybrid decision file."""

import argparse
from collections import Counter
import json
from math import gcd
from pathlib import Path

from primality import dickson, parameters, power


def check(directory):
    directory = Path(directory)
    counts = Counter()
    for line in (directory / "hybrid_decisions.jsonl").open(encoding="utf-8"):
        row = json.loads(line)
        N, p = int(row["N"]), int(row["p"])
        parameters(N, p)
        result = row["hybrid"]
        history = result.get("random_trials", [])
        if result["method"] == "algorithm2_fallback":
            assert len(history) == 6 and all(t["status"] == "INCONCLUSIVE" for t in history)
            final = result["algorithm2"]
        elif result["method"] == "algorithm1":
            assert 1 <= len(history) <= 6
            assert all(t["status"] == "INCONCLUSIVE" for t in history[:-1])
            final = history[-1]
        else:
            assert result["method"] == "factor_3" and N % 3 == 0 and N > 3
            final = result
        assert final["status"] == result["status"]
        if final["status"] == "PRIME":
            x, y = final["x"], final["y"]
            # Dickson doubling is independent of the algorithm's ring powers.
            assert (x*x-3*y*y) % N == 4
            assert dickson((N+1)//4, x, N) == 0
            assert dickson((N+1)//(4*p), x, N) != 0
        elif final["status"] == "COMPOSITE":
            if "factor" in final:
                assert 1 < final["factor"] < N and N % final["factor"] == 0
            elif final["reason"] == "NONZERO_NORM_ZERO":
                assert (final["a"] % N, final["b"] % N) != (0, 0)
                assert (final["a"]**2-3*final["b"]**2) % N == 0
            elif final["reason"] == "FAILED_VERIFY":
                a, b = final["a"], final["b"]
                assert gcd(a*a-3*b*b, N) == 1
                assert power((a, b), (N*N-1)//p, N) != (1, 0)
                x = final["x"]
                assert dickson((N+1)//4, x, N) != 0 or dickson((N+1)//(4*p), x, N) == 0
            else:
                raise AssertionError(final)
        else:
            raise AssertionError("Conditional or undetermined result: " + str(final))
        counts[result["status"]] += 1
        counts[result["method"]] += 1
    summary = {"status": "PASS", "counts": dict(counts),
               "check": "All certificates, not a sample; independent Dickson doubling"}
    (directory / "hybrid_verification.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    check(parser.parse_args().directory)
