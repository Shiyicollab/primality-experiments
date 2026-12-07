"""Configure exact large-integer I/O; dependencies come from requirements.txt."""

import sys

if hasattr(sys, 'set_int_max_str_digits'):
    sys.set_int_max_str_digits(0)
