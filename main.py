import os
import sys
from math import gcd, isqrt

BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)
# One gcd against the product of all primes up to 100 exposes every small
# factor at once; only the hard remainder needs Miller-Rabin / Pollard-Brent.
PRIMES_100 = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53,
              59, 61, 67, 71, 73, 79, 83, 89, 97)
PRIMORIAL = 1
for _p in PRIMES_100:
    PRIMORIAL *= _p


def prime(n):
    # Only called on remainders stripped of primes up to 100 (and their
    # factors), so deterministic Miller-Rabin for < 2^64 runs directly.
    if n < 2:
        return False
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    for a in BASES:
        if a % n == 0:
            continue
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def split(n):
    c = 1
    while True:
        y, r, q, g = 2, 1, 1, 1
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                steps = r - k
                if steps > 128:
                    steps = 128
                for _ in range(steps):
                    y = (y * y + c) % n
                    diff = x - y
                    q = q * (diff if diff >= 0 else -diff) % n
                g = gcd(q, n)
                k += steps
            r *= 2
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                diff = x - ys
                g = gcd(diff if diff >= 0 else -diff, n)
        if g != n:
            return g
        c += 1


def sigma(n):
    counts = {}
    g = gcd(n, PRIMORIAL)
    if g > 1:
        for p in PRIMES_100:
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                counts[p] = e
                if n == 1:
                    break
    stack = [n]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        if prime(m):
            counts[m] = counts.get(m, 0) + 1
            continue
        r = isqrt(m)
        if r * r == m:
            stack += [r, r]
            continue
        d = split(m)
        stack += [d, m // d]
    total = 1
    for p, e in counts.items():
        total *= (p ** (e + 1) - 1) // (p - 1)
    return total


def main():
    if os.path.isdir("/input") and os.listdir("/input"):
        name = os.listdir("/input")[0]
        data = open("/input/" + name, "rb").read()
        out_path = "/output/" + (name[:-3] if name.endswith(".in") else name) + ".out"
    else:
        data = sys.stdin.buffer.read()
        out_path = None
    nums = list(map(int, data.split()))
    cache = {}
    lines = []
    for n in nums[1:1 + nums[0]] if nums else []:
        if n not in cache:
            cache[n] = str(sigma(n))
        lines.append(cache[n])
    text = "\n".join(lines) + "\n"
    if out_path:
        open(out_path, "w").write(text)
    else:
        sys.stdout.write(text)


if __name__ == "__main__":
    main()
