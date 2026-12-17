"""Prime factors of up to 128 integers below 2**62, as fast as pure
Python allows.

The grader drops one batch in /input/<id>.in (line 1 is N, then N
integers) and expects /output/<id>.out to hold, per integer, its prime
factors in non-decreasing order separated by single spaces.  Standard
library only, no network, and the same bytes on every run.

Four sieves, in rising order of cost, do the work:

1. A single gcd against the product of every prime up to 1000 reveals
   all small factors at once; each is then divided out with its full
   multiplicity.  One C-level gcd replaces 168 Python-level trial
   divisions.
2. A deterministic Miller-Rabin test decides primality of the cofactor
   that remains: the seven Sorenson-Webster bases, proven for every
   n < 2**64 (three bases suffice below 2**32).  Strong pseudoprimes
   and Carmichael numbers therefore never pass as prime.
3. Perfect powers are spotted directly -- integer square root for
   squares, float roots verified by exact exponentiation for cubes
   and fifth powers -- so p**2 for a 31-bit prime is free instead of
   a long rho walk.
4. Any other composite is split by Pollard's rho with Brent's cycle
   search: gcd batched every 128 steps, the product of differences
   reduced modulo n only every 8 steps, inner loop unrolled by 8.
   The walk is deterministic (start 2, polynomial x*x + 1, next
   constant only if a walk ever degenerates).
"""

import os
from math import gcd, isqrt, prod


def _sieve(limit):
    """Every prime up to limit, via a bytearray sieve of Eratosthenes."""
    flags = bytearray(b"\x01") * (limit + 1)
    flags[0:2] = b"\x00\x00"
    for step in range(2, isqrt(limit) + 1):
        if flags[step]:
            flags[step * step :: step] = b"\x00" * len(flags[step * step :: step])
    return [value for value in range(2, limit + 1) if flags[value]]


_TRIAL_PRIMES = _sieve(1000)
_TRIAL_PRODUCT = prod(_TRIAL_PRIMES)
# Trial division to 1000 leaves a cofactor below 1009**2 certainly prime.
_PRIME_FLOOR = 1009 * 1009
_BASES_BELOW_2_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
_BASES_BELOW_2_32 = (2, 7, 61)


def _prime_p(n):
    """True iff n is prime.  Precondition: n > 1000, odd, and free of
    prime factors up to 1000 (the caller strips those first)."""
    if n < _PRIME_FLOOR:
        return True
    odd_part = n - 1
    twos = (odd_part & -odd_part).bit_length() - 1
    odd_part >>= twos
    for base in _BASES_BELOW_2_32 if n < 4294967296 else _BASES_BELOW_2_64:
        base %= n
        if base == 0:
            continue
        residue = pow(base, odd_part, n)
        if residue == 1 or residue == n - 1:
            continue
        for _ in range(twos - 1):
            residue = residue * residue % n
            if residue == n - 1:
                break
        else:
            return False
    return True


def _power_root(n):
    """(root, exponent) when n is a perfect power with exponent 2, 3
    or 5, else None.  Higher exponents of a prime above 1000 cannot
    fit below 2**62 except 4 and 6, which the square test catches.
    Float roots at this size land within 1 of the true root, and the
    candidates are verified by exact exponentiation."""
    root = isqrt(n)
    if root * root == n:
        return root, 2
    for exponent, approx in ((3, round(n ** (1.0 / 3.0))), (5, round(n ** 0.2))):
        for cand in (approx - 1, approx, approx + 1):
            if cand > 1 and cand**exponent == n:
                return cand, exponent
    return None


def _brent_factor(n):
    """One nontrivial factor of composite n, by Pollard-Brent rho."""
    constant = 1
    while True:
        walk = 2
        span = 1
        found = 1
        anchor = batch_start = 0
        while found == 1:
            anchor = walk
            for _ in range(span):
                walk = (walk * walk + constant) % n
            done = 0
            while done < span and found == 1:
                batch_start = walk
                take = 128 if span - done > 128 else span - done
                diff_product = 1
                for _ in range(take // 8):
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                    diff_product %= n
                for _ in range(take % 8):
                    walk = (walk * walk + constant) % n
                    diff_product *= anchor - walk
                found = gcd(diff_product % n, n)
                done += take
            span <<= 1
        if found == n:
            # The batch swallowed both factors; replay it step by step.
            found = 1
            while found == 1:
                batch_start = (batch_start * batch_start + constant) % n
                found = gcd(anchor - batch_start, n)
        if found != n:
            return found
        constant += 1


def _collect(n, out):
    """Append every prime factor of n (no factor <= 1000) to out."""
    if n == 1:
        return
    if _prime_p(n):
        out.append(n)
        return
    power = _power_root(n)
    if power is not None:
        root, exponent = power
        for _ in range(exponent):
            _collect(root, out)
        return
    factor = _brent_factor(n)
    _collect(factor, out)
    _collect(n // factor, out)


def _factorise(value):
    """The sorted prime factors of value, with multiplicity."""
    factors = []
    shared = gcd(value, _TRIAL_PRODUCT)
    if shared != 1:
        # Only a prime dividing the gcd can divide value; strip each
        # such prime from value as many times as it occurs.
        kernel = shared
        for prime in _TRIAL_PRIMES:
            if kernel == 1:
                break
            if kernel % prime == 0:
                while kernel % prime == 0:
                    kernel //= prime
                while value % prime == 0:
                    value //= prime
                    factors.append(prime)
    if value > 1:
        _collect(value, factors)
        factors.sort()
    return factors


def _read_batch():
    """(input filename or None, list of values).  The grader always
    provides exactly one file in /input; stdin is a local fallback."""
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        with open(os.path.join("/input", names[0]), "rb") as handle:
            data = handle.read()
        filename = names[0]
    else:
        import sys

        data = sys.stdin.buffer.read()
        filename = None
    numbers = list(map(int, data.split()))
    return filename, numbers[1 : 1 + numbers[0]] if numbers else []


def main():
    filename, values = _read_batch()
    cache = {}
    lines = []
    for value in values:
        line = cache.get(value)
        if line is None:
            line = " ".join(map(str, _factorise(value)))
            cache[value] = line
        lines.append(line)
    text = "\n".join(lines) + ("\n" if lines else "")
    if filename is None:
        import sys

        sys.stdout.write(text)
    else:
        stem = filename[:-3] if filename.endswith(".in") else filename
        out_path = os.path.join("/output", stem + ".out")
        with open(out_path, "w") as handle:
            handle.write(text)
        os.chmod(out_path, 0o644)


if __name__ == "__main__":
    main()
