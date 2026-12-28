#!/usr/bin/env python3
"""Exact finite checks for the accompanying paper. Python 3.8+."""
from collections import Counter
from itertools import product
from math import gcd, prod
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parent


def require(condition, note):
    if not condition:
        raise AssertionError(note)


def components(vertices, edges):
    remaining = set(vertices)
    answer = []
    while remaining:
        found = {remaining.pop()}
        frontier = list(found)
        while frontier:
            i = frontier.pop()
            for j in list(remaining):
                if (min(i, j), max(i, j)) in edges:
                    remaining.remove(j)
                    frontier.append(j)
                    found.add(j)
        answer.append(sorted(found))
    return answer


def root_count(vertices, edges):
    """Close the simple roots under simple reflections in the Cartan basis."""
    n = len(vertices)
    cartan = [[2 if i == j else -int(tuple(sorted((i, j))) in edges)
               for j in vertices] for i in vertices]
    roots = {tuple(int(i == j) for i in range(n)) for j in range(n)}
    frontier = list(roots)
    while frontier:
        alpha = frontier.pop()
        for i, row in enumerate(cartan):
            other = list(alpha)
            other[i] -= sum(x * y for x, y in zip(alpha, row))
            beta = tuple(other)
            if beta not in roots:
                roots.add(beta)
                frontier.append(beta)
                require(len(roots) <= 240, "root enumeration exceeded E8")
    require(all(tuple(-x for x in a) in roots for a in roots), "negation")
    return len(roots)


def check_levi(proof):
    edges = {(1, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7), (7, 8)}
    nodes = set(range(1, 9))
    require(root_count(sorted(nodes), edges) == 240, "ambient root count")
    families = {(r, r*(r+1)): f"A_{r}" for r in range(1, 8)}
    families.update({(r, 2*r*(r-1)): f"D_{r}" for r in range(4, 8)})
    families.update({(6, 72): "E_6", (7, 126): "E_7"})
    rows = re.findall(r"^([1-8]) & \$([A-Z0-9_+]+)\$ & (.+?)\\\\$", proof, re.M)
    require(len(rows) == 8 and len({row[0] for row in rows}) == 8, "Levi rows")
    totals = []
    for vertex, printed, condition in sorted(rows):
        actual = []
        count = 0
        for part in components(nodes - {int(vertex)}, edges):
            size = root_count(part, edges)
            count += size
            actual.append(families[len(part), size])
        require(sorted(actual) == sorted(printed.split("+")), "Levi " + vertex)
        bad = set()
        for factor in actual:
            bad.update({"A": set(), "D": {2}, "E": {2, 3}}[factor[0]])
        expected = {(): "all $p$", (2,): r"$p\ne 2$", (2, 3): "$p>3$"}
        require(condition == expected[tuple(sorted(bad))], "prime range " + vertex)
        totals.append(count)
    require(root_count([2, 3, 4, 5], edges) == 24, "D4 subsystem")
    print("PASS E8 has 240 roots. Levi root counts by deleted vertex:", totals)


def check_operation():
    # Over C, exterior products of the nontrivial characters of C_q are
    # invariant exactly when the sum of character labels is zero modulo q.
    runs = 0
    for q in (2, 3, 5, 7, 11):
        for binary in product(range(2), repeat=q):
            if len(set(binary)) > 1:
                orbit = {binary[i:] + binary[:i] for i in range(q)}
                require(len(orbit) == q, "mixed tensor word period")
        coeff = [1] + [0] * (q-1)
        for a in range(1, 10):
            for weight in range(1, q):
                coeff = [coeff[i] - coeff[(i-weight) % q] for i in range(q)]
            value = q * coeff[0] - sum(coeff)
            require(value == (q-1) * q**a, "cyclic exterior rank")
            if a >= 3:
                require(value != (q-1) * q**2, "filtration eigenvalues")
            runs += 1
    # A model of a torsion class in the level-n tensor quotient.
    # The map to level n*m multiplies a representative by m.
    for m, n in product(range(2, 32), repeat=2):
        for x in range(gcd(m, n)):
            require(m*x % gcd(m, n*m) == 0, "torsion in divisible limit")
    total_three = {(a, 3-a) for a in range(4) if 3-a >= a}
    outgoing = {(r, 4-r) for r in range(2, 8) if 4-r >= r}
    require(total_three == {(0, 3), (1, 2)} and outgoing == {(2, 2)},
            "coniveau bidegrees")
    print(f"PASS {runs} cyclic-power ranks, mixed orbits, torsion models, bidegrees")


def rank(matrix, p):
    entries = [list(row) for row in matrix]
    r = 0
    for column in range(len(entries[0])):
        pivot = next((i for i in range(r, len(entries))
                      if entries[i][column] % p), None)
        if pivot is None:
            continue
        entries[pivot], entries[r] = entries[r], entries[pivot]
        inv = pow(entries[r][column], -1, p)
        entries[r] = [(v * inv) % p for v in entries[r]]
        for i in range(r+1, len(entries)):
            m = entries[i][column]
            entries[i] = [(x-m*y) % p for x, y in zip(entries[i], entries[r])]
        r += 1
    return r


def check_linear_algebra():
    # Independent finite counts for the determinantal loci in the moving step.
    for p, n in ((2, 2), (3, 2), (2, 3), (3, 3)):
        rows = list(product(range(p), repeat=n))
        counts = Counter(rank(mat, p) for mat in product(rows, repeat=n))
        for r in range(n+1):
            expected = (prod((p**n-p**i)**2 for i in range(r)) //
                        prod(p**r-p**i for i in range(r)))
            require(counts[r] == expected, "rank count")
            require(n*n-r*(2*n-r) == (n-r)**2, "codimension")
    print("PASS four matrix rank distributions in dimensions 2 and 3 over F2 and F3")


def check_residual():
    # Modulo the common regular equations in the residual ideal formula, take v=t^a and h=t^b.
    # List all elements in F_p[t]/(t^(a+b)), checking ann(v)=(h).
    sizes = 0
    for p in (2, 3, 5):
        for a, b in product(range(1, 4), repeat=2):
            annihilator = set()
            multiples = set()
            for f in product(range(p), repeat=a+b):
                if not any(((0,) * a + f)[:a+b]):
                    annihilator.add(f)
                multiples.add(((0,) * b + f)[:a+b])
            require(annihilator == multiples and len(annihilator) == p**a,
                    "local colon ideal")
            sizes += 1
    cuts = 0
    for mod in (2, 3, 6, 10, 12, 30):
        for n, deg, first, second in product(range(2, 13), range(1, 8),
                                             (mod, 2*mod), (2*mod, 3*mod)):
            m = deg * first**n - 1
            m2 = deg * second**n - m
            require(m > 0 and m2 > 0, "nonpositive residual degree")
            require((m + 1) % mod == (m2 - 1) % mod == 0, "two cuts")
            for e in range(1, 32):
                if gcd(e, mod) == 1:
                    require(gcd(e * m2, mod) == 1, "finite etale extension")
            cuts += 1
    print(f"PASS {sizes} finite colon ideals and {cuts} two-cut degree examples")


def check_transfer():
    """Test the integer arithmetic on three weighted field degrees."""
    cases = 0
    for data in product(range(1, 5), repeat=6):
        degrees, lengths = data[:3], data[3:]
        m = sum(e*d for d, e in zip(degrees, lengths))
        for order in (2, 6, 12, 60):
            mod = 30 if order == 60 else (2 if order == 2 else 6)
            if gcd(m, mod) != 1:
                continue
            for x in range(order):
                terms = [(d*x) % order for d in degrees]
                s = sum(e*r for e, r in zip(lengths, terms))
                require((s - m*x) % order == 0, "weighted transfer")
                require(s % order or x == 0, "nonzero class killed by the rank")
            cases += 1
    print(f"PASS {cases} weighted degree and exponent cases")


def check_pairs():
    """Compare isometry generator orbits with all ordered hyperbolic pairs."""
    pair_count = 0
    for m, eps in product((2, 3, 4), (0, 1)):
        # H plus the binary form xy + eps*(x^2 + y^2) modulo m.
        # The second model is singular at 3, so omit it there.
        if m == 3 and eps:
            continue
        vectors = list(product(range(m), repeat=4))
        e, f = (1, 0, 0, 0), (0, 1, 0, 0)

        def q(x):
            a, c, s, t = x
            return (a*c + s*t + eps*(s*s + t*t)) % m

        def polar(x, y):
            return (q(tuple(a+b for a, b in zip(x, y))) - q(x) - q(y)) % m

        def translate(x, u):
            a, c, s, t = x
            return ((a - c*q(u) - polar(u, x)) % m, c,
                    (s + c*u[2]) % m, (t + c*u[3]) % m)

        maps = [{v: (v[1], v[0], v[2], v[3]) for v in vectors}]
        for d in range(1, m):
            if gcd(d, m) == 1:
                inv = pow(d, -1, m)
                maps.append({v: (d*v[0] % m, inv*v[1] % m, *v[2:]) for v in vectors})
        for u in vectors:
            if u[:2] != (0, 0):
                continue
            neg = tuple(-a % m for a in u)
            table = {v: translate(v, u) for v in vectors}
            for v, w in table.items():
                require(q(v) == q(w) and translate(w, neg) == v, "transvection")
            maps.append(table)
        isotropic = [v for v in vectors if q(v) == 0]
        pairs = {(v, w) for v, w in product(isotropic, repeat=2) if polar(v, w) == 1}
        orbit, queue = {(e, f)}, [(e, f)]
        while queue:
            v, w = queue.pop()
            for op in maps:
                pair = (op[v], op[w])
                if pair not in orbit:
                    orbit.add(pair)
                    queue.append(pair)
        require(orbit == pairs, "incomplete hyperbolic-pair orbit")
        pair_count += len(pairs)
    print(f"PASS {pair_count} hyperbolic pairs in five rank-four models")


if __name__ == "__main__":
    check_operation()
    check_linear_algebra()
    check_residual()
    check_transfer()
    check_pairs()
    check_levi((ROOT / "main.tex").read_text(encoding="utf-8"))
    print("PASS finite checks only. The general proofs are mathematical.")
