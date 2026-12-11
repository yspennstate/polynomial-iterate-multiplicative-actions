"""Exact checks for small cases of the identities used in
'Norm convergence of ergodic averages with one polynomial iterate and several
multiplicative actions'. Python 3 standard library only."""
from fractions import Fraction
from itertools import combinations
from math import gcd, prod


def primes_upto(n):
    s = [True] * (n + 1)
    s[0] = s[1] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = [False] * len(s[i * i::i])
    return [i for i in range(n + 1) if s[i]]


def check_variance():
    # (1/N) sum (w(n)-h)^2 = sum (1/q - 1/q^2) when N is a multiple of prod(P)
    for P in ([2], [2, 3], [3, 5, 7], [2, 5, 11], [2, 3, 5, 7]):
        L = prod(P)
        h = sum(Fraction(1, q) for q in P)
        for N in (L, 3 * L):
            tot = sum((sum(1 for q in P if n % q == 0) - h) ** 2 for n in range(1, N + 1))
            lhs = tot / N
            rhs = sum(Fraction(1, q) - Fraction(1, q * q) for q in P)
            assert lhs == rhs, (P, N, lhs, rhs)
        print("variance identity P=%s: %s <= h=%s" % (P, rhs, h))


def poly_eval(c, x):
    return sum(a * x ** i for i, a in enumerate(c))


def check_dilated_degree():
    # p(q1 m) - p(q2 m) has degree d and leading coefficient a_d (q1^d - q2^d)
    polys = [[0, 0, 1], [3, -1, 2], [0, 1], [5, 0, 0, -2], [1, 1, 1, 1, 1]]
    ps = primes_upto(30)
    count = 0
    for c in polys:
        d = len(c) - 1
        for q1, q2 in combinations(ps, 2):
            # coefficients of r(m) = p(q1 m) - p(q2 m)
            r = [a * (q1 ** i - q2 ** i) for i, a in enumerate(c)]
            assert r[d] == c[d] * (q1 ** d - q2 ** d) != 0
            for m in range(-5, 6):
                assert poly_eval(r, m) == poly_eval(c, q1 * m) - poly_eval(c, q2 * m)
            count += 1
    print("dilated polynomials: %d pairs checked, leading coefficient nonzero" % count)


def check_residue_reduction():
    # n = r mod q  <=>  n = d m with m = a mod t, d = gcd(r,q) (d = q if r = 0), t = q/d, a = r/d
    count = 0
    for q in range(1, 41):
        for r in range(q):
            d = gcd(r, q) if r else q
            t, a = q // d, r // d
            assert gcd(a, t) == 1 or t == 1
            lhs = [n for n in range(1, 400) if n % q == r]
            rhs = [d * m for m in range(1, 400) if (m - a) % t == 0 and d * m < 400]
            assert lhs == rhs, (q, r)
            count += 1
    print("residue reduction: %d classes checked" % count)


def rho(m, t):
    # completely multiplicative, rho(p) = p mod t for p not dividing t, 1 for p dividing t
    v = 1
    k = m
    p = 2
    while p * p <= k:
        while k % p == 0:
            v = v * (p % t if t % p else 1) % t
            k //= p
        p += 1
    if k > 1:
        v = v * (k % t if t % k else 1) % t
    return v % t if t > 1 else 0


def check_inclusion_exclusion():
    # sum_{E subset D} (-1)^|E| [b_E | m][rho(m)=a] = [m = a mod t] for gcd(a,t)=1
    count = 0
    for t in range(1, 61):
        D = [p for p in primes_upto(t) if t % p == 0]
        units = [a for a in range(t) if gcd(a, t) == 1] if t > 1 else [0]
        for a in units:
            for m in range(1, 1200):
                s = 0
                for k in range(len(D) + 1):
                    for E in combinations(D, k):
                        b = prod(E)
                        if m % b == 0 and rho(m, t) == a % max(t, 1):
                            s += (-1) ** k
                assert s == (1 if (t == 1 or m % t == a) else 0), (t, a, m, s)
            count += 1
        for b in [prod(E) for k in range(len(D) + 1) for E in combinations(D, k)]:
            for kk in range(1, 200):
                assert rho(b * kk, t) == rho(kk, t), (t, b, kk)
    print("inclusion-exclusion with rho: %d (t, a) pairs checked, t <= 60" % count)


def check_remark_example():
    # on Z/4, f(x) = i^x, T f = i f; average of i^{n^2} over n <= N tends to (1+i)/2
    for N in (4, 40, 4000):
        re = sum(1 for n in range(1, N + 1) if (n * n) % 4 == 0)
        im = sum(1 for n in range(1, N + 1) if (n * n) % 4 == 1)
        assert re + im == N
        print("N=%5d: average of i^(n^2) = %s + %s i" % (N, Fraction(re, N), Fraction(im, N)))
        assert Fraction(re, N) == Fraction(1, 2) and Fraction(im, N) == Fraction(1, 2)


if __name__ == "__main__":
    check_variance()
    check_dilated_degree()
    check_residue_reduction()
    check_inclusion_exclusion()
    check_remark_example()
    print("All checks passed.")
