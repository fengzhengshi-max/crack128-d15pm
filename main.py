import sys
import os
from math import gcd, isqrt

# Deterministic Miller-Rabin bases for n < 2^64.
_BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _primes_upto(limit):
    bs = bytearray(b"\x01") * (limit + 1)
    bs[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if bs[i]:
            bs[i * i :: i] = b"\x00" * ((limit - i * i) // i + 1)
    primes = []
    i = 1
    while True:
        i = bs.find(1, i + 1)
        if i < 0:
            return primes
        primes.append(i)


_SMALL = _primes_upto(1000)


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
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


def _rho(n):
    """Brent's Pollard rho; n composite, odd, no factor <= 1000."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = 2
        x = 2
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                # Reset the batch product: carrying it across batches lets
                # differences from different phases jointly cover every
                # prime factor, making gcd(q, n) == n and forcing retries
                # on numbers with several medium-sized factors.
                q = 1
                ys = y
                steps = r - k
                if steps > 64:
                    steps = 64
                # Unrolled by 8: q is reduced mod n once per 8 steps,
                # which measured faster than reducing every step or
                # letting q grow for a whole batch.
                for _ in range(steps >> 3):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(steps & 7):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 64
            r <<= 1
        if g == n:
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1


_cache = {}


def _factor_rest(n, out):
    """Append prime factors of n (no factor <= 1000 unless n itself prime
    or a prime power) to out, unsorted."""
    if n == 1:
        return
    r = isqrt(n)
    if r * r == n:
        sub = []
        _factor_rest(r, sub)
        out.extend(sub)
        out.extend(sub)
        return
    if is_prime(n):
        out.append(n)
        return
    d = _rho(n)
    _factor_rest(d, out)
    _factor_rest(n // d, out)


def factor(n):
    hit = _cache.get(n)
    if hit is not None:
        return hit
    out = []
    m = n
    for p in _SMALL:
        if p * p > m:
            break
        while m % p == 0:
            out.append(p)
            m //= p
        if m == 1:
            break
    if m > 1:
        _factor_rest(m, out)
    out.sort()
    _cache[n] = out
    return out


def _batch_small_gcds(values):
    """For each distinct value n, gcd(n, primorial of primes <= 20000),
    computed for all values at once with a product/remainder tree
    (Bernstein batch trial division): the primorial is reduced modulo
    the product of all values, then remainders are pushed down the
    product tree.  This trial-divides every number by all 2262 primes
    up to 20000 for a few milliseconds total instead of per number."""
    levels = [values]
    while len(levels[-1]) > 1:
        cur = levels[-1]
        nxt = [cur[i] * cur[i + 1] for i in range(0, len(cur) - 1, 2)]
        if len(cur) & 1:
            nxt.append(cur[-1])
        levels.append(nxt)
    total = levels[-1][0]
    # Primorial modulo total, via blocks of primes whose product fits
    # in 62 bits, multiplied pairwise with reduction.
    blocks = []
    cur = 1
    for p in _primes_upto(20000):
        if cur * p >= 1 << 62:
            blocks.append(cur)
            cur = p
        else:
            cur *= p
    blocks.append(cur)
    while len(blocks) > 1:
        nxt = [blocks[i] * blocks[i + 1] % total
               for i in range(0, len(blocks) - 1, 2)]
        if len(blocks) & 1:
            nxt.append(blocks[-1])
        blocks = nxt
    rems = [blocks[0] % total]
    for lvl in range(len(levels) - 1, 0, -1):
        children = levels[lvl - 1]
        rems = [rems[i >> 1] % children[i] for i in range(len(children))]
    return {n: gcd(r, n) for n, r in zip(values, rems)}


def _factor_with_gcd(n, g):
    """Factor n given g = gcd(n, primorial of primes <= 20000)."""
    if g == n:
        return factor(n)
    out = []
    m = n
    if g > 1:
        # g is squarefree; its prime factors are exactly the distinct
        # prime factors of n up to 20000.  Strip each with multiplicity.
        for p in factor(g):
            while m % p == 0:
                out.append(p)
                m //= p
    if m > 1:
        _factor_rest(m, out)
    out.sort()
    _cache[n] = out
    return out


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return ""
    count = nums[0]
    xs = nums[1 : 1 + count]
    distinct = list(dict.fromkeys(xs))
    if len(distinct) >= 24:
        gcds = _batch_small_gcds(distinct)
        for x in distinct:
            if x not in _cache:
                _factor_with_gcd(x, gcds[x])
    lines = [" ".join(map(str, factor(x))) for x in xs]
    return "\n".join(lines) + "\n"


def main():
    in_dir = "/input"
    name = None
    try:
        entries = [e for e in os.listdir(in_dir) if e.endswith(".in")]
    except OSError:
        entries = []
    if entries:
        name = entries[0]
        with open(os.path.join(in_dir, name), "rb") as f:
            data = f.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(os.path.join("/output", name[:-3] + ".out"), "w") as f:
            f.write(result)
    else:
        data = sys.stdin.buffer.read()
        sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
