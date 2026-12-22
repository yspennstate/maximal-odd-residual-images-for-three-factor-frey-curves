"""Exact Laurent polynomial check for the residual prime five. Python 3."""

from collections import Counter


def add(*polys):
    out = {}
    for poly in polys:
        for i, a in poly.items():
            out[i] = out.get(i, 0) + a
    return out


def scale(a, poly):
    return {i: a * b for i, b in poly.items()}


def mul(*polys):
    result = {0: 1}
    for poly in polys:
        out = {}
        for i, a in result.items():
            for j, b in poly.items():
                out[i + j] = out.get(i + j, 0) + a * b
        result = out
    return result


def obstruction(c, d):
    # X = Z + Z^(-1). Substitution of Y replaces Z by Z^5.
    x = {1: 1, -1: 1}
    xx = mul(x, x)
    a = mul(x, add(x, {0: 2}), add({0: c - 2*d}, scale(d, xx)))
    b = mul(add(xx, x, {0: -1}), add({0: c}, scale(d, x)))
    ay = {5*i: v for i, v in a.items()}
    by = {5*i: v for i, v in b.items()}
    a5, b5 = mul(a, a, a, a, a), mul(b, b, b, b, b)
    diff = add(mul(ay, b5), scale(-1, mul(a5, by)))
    if any(v % 5 for v in diff.values()):
        raise ArithmeticError("inexact division")
    delta = {i: v // 5 for i, v in diff.items()}
    h = add(mul(a, a), scale(-1, mul(a, b)), mul(b, b))
    n = add(scale(2, mul(h, delta)),
            mul(a5, add(mul(a, a), scale(-1, mul(b, b))), b5))
    return {i: v % 5 for i, v in n.items() if v % 5}


def main():
    pairs = [(c, 1) for c in range(25)] + [(1, d) for d in range(0, 25, 5)]
    primes = [r for r in range(11, 88) if all(r % h for h in range(2, r))]
    degrees = Counter()
    checks = 0
    for c, d in pairs:
        n = obstruction(c, d)
        if not n or max(map(abs, n)) > 43:
            raise ArithmeticError((c, d, n))
        degrees[max(n)] += 1
        for r in primes:
            folded = [0] * r
            for i, v in n.items():
                folded[i % r] = (folded[i % r] + v) % 5
            if len(set(folded)) == 1:
                raise ArithmeticError((c, d, r))
            checks += 1
    print("Degrees", sorted(degrees.items()))
    print("Pairs", len(pairs), "primes", len(primes), "checks", checks)


if __name__ == "__main__":
    main()
