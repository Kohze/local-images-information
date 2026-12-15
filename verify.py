"""Exact controls for local image observations. Python 3.10+ standard library."""
from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction as F
from math import gcd, prod


@cache
def hnf(k):
    return [(a, b, k // a) for a in range(1, k + 1) if k % a == 0 for b in range(a)]


def inside(x, y, H):
    a, b, c = H
    return y % c == 0 and (x - b * (y // c)) % a == 0


@cache
def proj(L, d):
    a, b, c = L
    E = [H for H in hnf(d) if inside(a, 0, H) and inside(b, c, H)]
    assert len(E) == 1
    return E[0]


def check_hnf():
    n1 = n2 = n3 = 0
    for q in range(1, 151):
        a = len(hnf(q))
        counts = Counter(x[0] for x in hnf(q))
        assert all(w == t for t, w in counts.items())
        assert sum(F(q, t * t) for t, _, _ in hnf(q)) == a
        n1 += a
        for d in range(1, q + 1):
            if q % d or gcd(d, q // d) > 1:
                continue
            m = q // d
            C = Counter((proj(L, d), proj(L, m)) for L in hnf(q))
            assert len(C) == a == len(hnf(d)) * len(hnf(m))
            n2 += a
            for H in hnf(d):
                a0, b0, c0 = H
                U = Counter(
                    (a0 * x, (a0 * y + b0 * z) % (a0 * x), c0 * z) for x, y, z in hnf(m)
                )
                assert U == Counter(L for L in hnf(q) if proj(L, d) == H)
                n3 += len(U)
    print("HNF order and moment", n1, "CRT pairs", n2, "projection fibers (points)", n3)


def transcript(k, L):
    mark = lambda p: hnf(p).index(proj(L, p)) if k % p == 0 else 0
    v = lambda p: int(k % p == 0)
    x = mark(2)
    s = [(2, v(2)), "m2", "m2", (13, v(13)), "m13"]
    d = 2 * (13 if v(13) else 1)
    if x == 0:
        return tuple(s + ["stop"]), d, proj(L, d)
    y = mark(3)
    s.extend([(3, v(3)), "m3"])
    d *= 3
    if y != 3:
        p = 5 if y != 2 else 7
        s.extend([(p, v(p)), "m3"])
        if v(p):
            d *= p
            s.append("m" + str(p))
    return tuple(s + ["stop"]), d, proj(L, d)


def check_transcript():
    pk = {6: F(1, 7), 30: F(2, 7), 42: F(2, 7), 66: F(1, 7), 210: F(1, 7)}
    qk = {6: F(1, 10), 30: F(3, 10), 42: F(1, 10), 78: F(2, 10), 330: F(3, 10)}
    p, q = Counter(), Counter()
    u, b = Counter(), Counter()
    Rect = defaultdict(set)
    r = Counter()
    for k in pk.keys() | qk.keys():
        w = {
            L: (hnf(2).index(proj(L, 2)) != 0) * ((L[0] + 2 * L[1] + 3 * L[2]) % 11)
            for L in hnf(k)
        }
        Z = sum(w.values())
        for L in hnf(k):
            s, d, H = transcript(k, L)
            p[s, H] += pk.get(k, 0) * F(w[L], Z)
            q[s, H] += qk.get(k, 0) * F(1, len(hnf(k)))
            Rect[s, d].add((k, H))
            r[k, d, H] += F(w[L] * len(hnf(d)), Z)
    gp = gq = gap = full = coarse = bound = 0
    cases = set()
    for (s, d), C in Rect.items():
        A = {k for k, _ in C}
        B = {H for _, H in C}
        assert len(A) * len(B) == len(C)
        a = sum(pk.get(k, 0) for k in A)
        b = sum(qk.get(k, 0) for k in A)
        ps = sum(p[s, H] for H in B)
        qs = sum(q[s, H] for H in B)
        if a * b and ps == 0:
            cases.add("zero true leaf")
        if a * b == 0:
            cases.add("one side")
        if ps * qs and len(B) > 1:
            cases.add("ambiguous")
        coarse += abs(ps - qs) / 2
        for H in B:
            z = sum(pk.get(k, 0) * r[k, d, H] for k in A)
            assert p[s, H] == z / len(hnf(d)) and q[s, H] == b / len(hnf(d))
            full += abs(p[s, H] - q[s, H]) / 2
            if ps + qs:
                x = (p[s, H] + q[s, H]) / (ps + qs)
                gp += abs(p[s, H] - x * ps) / 2
                gq += abs(q[s, H] - x * qs) / 2
            if a:
                bound += min(a, b) * abs(z / a - 1) / len(hnf(d))
    assert gp == gq and 0 < full - coarse <= 2 * gp <= 2 * bound
    assert len(cases) == 3
    print(len(Rect), "coarse leaves", len(p), "fine leaves", sorted(cases))
    print(
        "TV gain", full - coarse, "each reconstruction TV", gp, "rectangle bound", bound
    )


def example():
    # Conditional experiment at determinant six.
    P, Q = Counter(), Counter()
    for a in range(-3, 4):
        for b in range(-3, 4):
            for c in range(-3, 4):
                for d in range(-3, 4):
                    if a * d - b * c != 6:
                        continue
                    (H,) = [H for H in hnf(6) if inside(a, c, H) and inside(b, d, H)]
                    P[H] += 1
    total = sum(P.values())
    print("determinant 6, box [-3,3] count", total)
    for L in hnf(6):
        Q[L] = F(1, 12)
        P[L] = F(P[L], total)
    assert sum(P.values()) == sum(Q.values()) == 1

    def push(meas):
        d = Counter()
        for H, w in meas.items():
            x = proj(H, 2)
            query = x[0] == 2
            d[query, x, proj(H, 3) if query else None] += w
        return d

    p, q = push(P), push(Q)
    s, t = Counter(), Counter()
    for z in p.keys() | q.keys():
        s[z[0]] += p[z]
        t[z[0]] += q[z]
    dist = lambda p, q: sum(abs(p[z] - q[z]) for z in p.keys() | q.keys()) / 2
    print("full, reduced, gain", dist(p, q), dist(s, t), dist(p, q) - dist(s, t))
    print("stop probabilities", s[False], t[False])
    assert dist(p, q) > dist(s, t)
    h = {}
    for i in [True, False]:
        h[i] = (
            sum(
                abs(p[z] / s[i] - q[z] / t[i]) for z in p.keys() | q.keys() if z[0] == i
            )
            / 2
        )
    print("conditional distances", h[False], h[True])
    zset = {t[i] / (s[i] + t[i]) for i in s}
    err = max(sum(min(z * s[i], (1 - z) * t[i]) * h[i] for i in s) for z in zset)
    print("minimum maximum reconstruction error", err)
    assert 2 * err >= dist(p, q) - dist(s, t)


if __name__ == "__main__":
    check_hnf()
    check_transcript()
    example()
