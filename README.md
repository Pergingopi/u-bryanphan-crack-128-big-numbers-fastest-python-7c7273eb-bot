# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Prime factorisation of batches of up to 128 integers below 2^62, in pure
Python (standard library only, no network). The program reads the batch
from `/input/<id>.in` and writes one line of prime factors per number —
non-decreasing, space separated, with multiplicity — to
`/output/<id>.out`.

Approach, cheapest test first: one gcd against the primorial of the
primes up to 1000 strips every small factor in a single C-level
operation; a deterministic Miller-Rabin test (the seven bases proven
for every n < 2^64) recognises prime cofactors, so strong pseudoprimes
and Carmichael numbers are caught; perfect powers are recognised
directly with an integer square root and exact cube / fifth-root
checks; and any composite that remains is split with Pollard's rho
using Brent's cycle search, a batched gcd every 128 steps, the
difference product reduced only every 8 steps, and the inner loop
unrolled by 8.

## Run it

```sh
python3 -P -s main.py
```

(with the batch placed in `/input/` and answers written to `/output/`)

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
