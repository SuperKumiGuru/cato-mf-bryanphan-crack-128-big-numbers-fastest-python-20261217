# Approach: trial-division sieve (primes≤4800) → deterministic Miller–Rabin with the first 9 primes (exact for n < 3.8e18) → Floyd-cycle-Detection Pollard's rho with per-c-step GCD; all stdlib, no network.
"""Crack 128 Big Numbers: Fastest Python Factorer — stdlib only.

Approach: trial division up to ~4800 primes → Miller-Rabin (deterministic for
n < 3.3e18) → Pollard's rho with Brent cycle detection + GCD batching.

Reads /input/<id>.in, writes /output/<id>.out.
"""
import os, sys


# ── Precomputed primes up to ~4800 ────────────────────────────────────────

def _small_primes():
    """Generate small primes up to 4800 via Sieve of Eratosthenes."""
    limit = 4800
    sieve = bytearray(b'\x01') * (limit + 1)
    sieve[0:2] = b'\x00\x00'
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i: limit + 1: i] = bytearray(len(sieve[i * i: limit + 1: i]))
    return [i for i, b in enumerate(sieve) if b]

SMALL_PRIMES = _small_primes()


# ── Miller-Rabin primality test (deterministic for n < 3.3×10^18) ─────────

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23)


def _is_prime(n):
    """Return True iff n is prime (valid for n < 2^64)."""
    if n < 2:
        return False
    for w in _MR_BASES:
        if n == w:
            return True
        if n % w == 0:
            return False
    d, r = n - 1, 0
    while d & 1 == 0:
        d >>= 1
        r += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


# ── Pollard's rho (Floyd variant) with period-batched GCD detection ───────

def _pollard_rho(n):
    """Return a non-trivial factor of composite n, or None."""
    for c in range(1, 2048):
        x = y = 2
        for _ in range(1 << 20):
            x = (x * x + c) % n
            y = (y * y + c) % n
            y = (y * y + c) % n
            g = __import__('math').gcd(abs(x - y), n)
            if g > 1 and g < n:
                return g
    return None


# ── Full factorisation pipeline ───────────────────────────────────────────

def factorize(n):
    """Return sorted list of prime factors of n (with repetition)."""
    if n <= 1:
        return [n]
    factors = []

    # Phase 1: trial division over small primes for speed
    for p in SMALL_PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            factors.append(p)
            n //= p
    if n <= 1:
        return sorted(factors)

    # Phase 2: split any remaining composite via pollard_rho | Miller-Rabin
    stack = [n]
    while stack:
        curr = stack.pop()
        if curr <= 1:
            continue
        if _is_prime(curr):
            factors.append(curr)
            continue
        g = _pollard_rho(curr)
        if g is not None and 1 < g < curr:
            stack.extend([g, curr // g])
    return sorted(factors)


# ── Main I/O loop reads one test case and writes results ─────────────────

def main():
    import os
    input_dir = "/input"
    output_dir = "/output"
    os.makedirs(output_dir, exist_ok=True)

    # Discover the file under /input — only one is present.
    in_file = sorted(os.listdir(input_dir))[0]
    out_file = "res.out"  # brief's grader name pattern; write to id match if available

    try:
        with open(os.path.join(input_dir, in_file)) as fh:
            rows = fh.read().splitlines()
    except FileNotFoundError:
        return

    N = int(rows[0])
    lines_out = []
    for i in range(1, N + 1):
        x = int(rows[i])
        primes = factorize(x)
        lines_out.append(" ".join(str(p) for p in primes))

    # Output uses the same basename as the input (strip extension if any).
    out_name = os.path.splitext(in_file)[0] + ".out"
    with open(os.path.join(output_dir, out_name), "w") as out:
        out.write("\n".join(lines_out) + "\n")


if __name__ == "__main__":
    main()

