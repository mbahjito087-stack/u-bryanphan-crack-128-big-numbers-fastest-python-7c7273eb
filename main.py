#!/usr/bin/env python3
"""Factor up to 128 integers below 2^62 into primes, fast.

Input (stdin):  line 1 is N, then N integers follow.
Output (stdout): one line per integer, prime factors in non-decreasing
order separated by single spaces.

Method, cheapest first:
  * strip prime factors <= 1000 with one gcd against their primorial;
  * deterministic Miller-Rabin for 64-bit integers;
  * a short Fermat search (close factors, perfect squares);
  * a batch gcd across the remaining hard numbers (shared factors);
  * Brent's variant of Pollard's rho with batched gcd.  When at least
    three hard composites are pending, up to four rho walks are packed
    into a single CRT residue modulo the product of their moduli, so
    one big-integer step advances every walk at once; lanes are
    unpacked and repacked as they split.

Pure standard library, deterministic: two runs write identical bytes.
"""

import sys
from math import gcd, isqrt, prod


def _primes_upto(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i::i] = b"\x00" * len(sieve[i * i::i])
    return [i for i in range(limit + 1) if sieve[i]]


_SMALL_PRIMES = _primes_upto(1000)
_PRIMORIAL = prod(_SMALL_PRIMES)

# Deterministic Miller-Rabin bases for n < 2^64 (Jim Sinclair's set).
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic primality test for odd n < 2^64 with no prime
    factor <= 1000 (the caller strips those, so n > 1000 here)."""
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in _BASES:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _strip_small(n, out):
    """Append prime factors <= 1000 of n to out; return the remainder."""
    g = gcd(n, _PRIMORIAL)
    while g > 1:
        p = g
        for q in _SMALL_PRIMES:
            if q * q > g:
                break
            if g % q == 0:
                p = q
                break
        while n % p == 0:
            out.append(p)
            n //= p
        while g % p == 0:
            g //= p
    return n


def _fermat(n, limit=128):
    """Return a factor of odd composite n if its factors are close to
    sqrt(n) (or n is a perfect square), else None."""
    a = isqrt(n)
    if a * a == n:
        return a
    a += 1
    b2 = a * a - n
    for _ in range(limit):
        b = isqrt(b2)
        if b * b == b2:
            return a - b
        b2 += 2 * a + 1
        a += 1
    return None


def _brent(n):
    """Return a nontrivial factor of composite n via Brent's rho."""
    seed = n
    while True:
        # Deterministic pseudo-random start/polynomial derived from n,
        # so two runs of the program behave identically.
        seed = (seed * 6364136223846793005 + 1442695040888963407) \
            & 0xFFFFFFFFFFFFFFFF
        y = seed % n
        c = (seed >> 17) % (n - 1) + 1
        if c == n - 2:  # x^2 - 2 degenerates; avoid it
            c = 1
        r = 1
        while r <= 1 << 21:
            x = y
            # Advance the walk r steps (anchor phase).
            left = r
            while left >= 4:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                left -= 4
            while left:
                y = (y * y + c) % n
                left -= 1
            k = 0
            while k < r:
                ys = y
                step = r - k
                if step > 128:
                    step = 128
                q = 1
                left = step
                # Compare phase: accumulate the product of differences
                # eight at a time before reducing modulo n.
                while left >= 8:
                    y = (y * y + c) % n
                    p = x - y
                    y = (y * y + c) % n
                    p *= x - y
                    y = (y * y + c) % n
                    p *= x - y
                    y = (y * y + c) % n
                    p *= x - y
                    y = (y * y + c) % n
                    p *= x - y
                    y = (y * y + c) % n
                    p *= x - y
                    y = (y * y + c) % n
                    p *= x - y
                    y = (y * y + c) % n
                    p *= x - y
                    q = q * p % n
                    left -= 8
                while left:
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                    left -= 1
                g = gcd(q, n)
                if g == 1:
                    k += step
                    continue
                if g == n:
                    # Replay this batch one step at a time.
                    g = 1
                    while g == 1:
                        ys = (ys * ys + c) % n
                        g = gcd(x - ys, n)
                if g != n:
                    return g
                break  # exact cycle modulo n: retry, new polynomial
            else:
                r <<= 1
                continue
            break
        # Unlucky polynomial; retry with the next seed.


def _pack(residues, coeffs, modulus):
    total = 0
    for residue, coeff in zip(residues, coeffs):
        total += residue * coeff
    return total % modulus


def _crt_coeffs(moduli):
    modulus = prod(moduli)
    coeffs = []
    for m in moduli:
        rest = modulus // m
        coeffs.append(rest * pow(rest, -1, m) % modulus)
    return modulus, coeffs


def _packed_brent(lanes):
    """Split several hard composites at once.

    lanes: list of distinct composite moduli.  Returns a list of
    (n, factor) with 1 < factor < n for every lane that split, and a
    list of lanes that failed and need the solo walk.  The rho walks
    (polynomial x^2 + 1, Brent block schedule shared by all lanes) are
    packed into one CRT residue modulo the product of the moduli.
    """
    moduli = list(lanes)
    starts = []
    for n in moduli:
        seed = (n * 6364136223846793005 + 1442695040888963407) \
            & 0xFFFFFFFFFFFFFFFF
        starts.append(seed % n)
    modulus, coeffs = _crt_coeffs(moduli)
    y = _pack(starts, coeffs, modulus)
    x = y
    solved = []
    failed = []
    r = 1
    while moduli and r <= 1 << 21:
        x = y
        left = r
        while left >= 4:
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            y = (y * y + 1) % modulus
            left -= 4
        while left:
            y = (y * y + 1) % modulus
            left -= 1
        k = 0
        while k < r and moduli:
            ys = y
            step = r - k
            if step > 128:
                step = 128
            q = 1
            left = step
            while left >= 2:
                y = (y * y + 1) % modulus
                p = x - y
                y = (y * y + 1) % modulus
                p *= x - y
                q = q * p % modulus
                left -= 2
            if left:
                y = (y * y + 1) % modulus
                q = q * (x - y) % modulus
            g = gcd(q, modulus)
            k += step
            if g == 1:
                continue
            # At least one lane collided modulo a factor.  Work out
            # which, replaying the batch solo for any lane whose whole
            # modulus divides the batch product.
            keep = []
            for n in moduli:
                gn = gcd(g, n)
                if gn == 1:
                    keep.append(n)
                elif gn < n:
                    solved.append((n, gn))
                else:
                    factor = None
                    walk = ys % n
                    anchor = x % n
                    for _ in range(step):
                        walk = (walk * walk + 1) % n
                        gn = gcd(anchor - walk, n)
                        if gn != 1:
                            if gn < n:
                                factor = gn
                            break
                    if factor is None:
                        failed.append(n)
                    else:
                        solved.append((n, factor))
            if len(keep) == len(moduli):
                continue
            moduli = keep
            if moduli:
                # Repack the surviving walks, preserving each lane's
                # position and anchor so the Brent schedule continues.
                y_residues = [y % n for n in moduli]
                x_residues = [x % n for n in moduli]
                modulus, coeffs = _crt_coeffs(moduli)
                y = _pack(y_residues, coeffs, modulus)
                x = _pack(x_residues, coeffs, modulus)
        r <<= 1
    failed.extend(moduli)
    return solved, failed


def factor_all(values):
    """Return the sorted prime-factor list of each value in values."""
    results = [[] for _ in values]
    # Work items are (n, owners): owners are result indexes that must
    # receive every prime factor of n.  Identical hard remainders from
    # different inputs merge into one walk with several owners.
    pending = [(v, [i]) for i, v in enumerate(values) if v >= 2]
    hard = {}
    shared_checked = False
    while pending or hard:
        while pending:
            n, owners = pending.pop()
            small = []
            n = _strip_small(n, small)
            if small:
                for i in owners:
                    results[i].extend(small)
            if n == 1:
                continue
            if n < 1000000 or _is_prime(n):
                for i in owners:
                    results[i].append(n)
                continue
            d = _fermat(n)
            if d is not None:
                pending.append((d, owners))
                pending.append((n // d, owners))
                continue
            if n in hard:
                hard[n].extend(owners)
            else:
                hard[n] = list(owners)
        if not hard:
            break
        if not shared_checked and len(hard) >= 4:
            # One batch gcd: a prime shared by two hard numbers splits
            # both for the price of a few big divisions.
            shared_checked = True
            total = prod(hard)
            for n in list(hard):
                g = gcd(n, (total // n) % n)
                if 1 < g < n:
                    owners = hard.pop(n)
                    pending.append((g, owners))
                    pending.append((n // g, owners))
            if pending:
                continue
        if len(hard) >= 3:
            lanes = list(hard)[:4]
            solved, failed = _packed_brent(lanes)
            for n, d in solved:
                owners = hard.pop(n)
                pending.append((d, owners))
                pending.append((n // d, owners))
            for n in failed:
                owners = hard.pop(n)
                d = _brent(n)
                pending.append((d, owners))
                pending.append((n // d, owners))
        else:
            n, owners = hard.popitem()
            d = _brent(n)
            pending.append((d, owners))
            pending.append((n // d, owners))
    for factors in results:
        factors.sort()
    return results


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    nums = list(map(int, data))
    count = nums[0]
    values = nums[1:1 + count]
    if len(values) < count:  # tolerate a short / headerless input
        values = nums[1:] if len(nums) > 1 else nums
    # Factor each distinct value once, however often it appears.
    distinct = list(dict.fromkeys(values))
    factored = factor_all(distinct)
    by_value = dict(zip(distinct, factored))
    lines = [" ".join(map(str, by_value[v])) for v in values]
    sys.stdout.write("\n".join(lines))
    if lines:
        sys.stdout.write("\n")


if __name__ == "__main__":
    main()
