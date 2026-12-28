"""Finite exact cross-checks. No floating point, PDF parser or TeX input."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import comb, factorial, gcd, isqrt, prod

counts = Counter()


def equal(section, got, expected):
    if got != expected:
        raise AssertionError((section, got, expected))
    counts[section] += 1


def mutate(name, got, wrong):
    try:
        equal(name, got, wrong)
    except AssertionError:
        counts["mutations rejected"] += 1
    else:
        raise AssertionError("undetected mutation: " + name)


def multiply(x, y):
    out = Counter()
    for (i, j), a in x.items():
        for (k, l), b in y.items():
            if j == k:
                out[i, l] += a * b
    return out


def bracket(x, y):
    xy = multiply(x, y)
    xy.subtract(multiply(y, x))
    return {key: value for key, value in xy.items() if value}


def dual_basis(kind, n):
    # Complexified algebra with trace pairing. Entries are matrix units.
    if kind == "SO":
        for i, j in combinations(range(n), 2):
            yield {(i, j): 1, (j, i): -1}, {(j, i): F(1, 2), (i, j): -F(1, 2)}
    elif kind == "Sp":
        for i, j in product(range(n), repeat=2):
            yield ({(i, j): 1, (n+j, n+i): -1},
                   {(j, i): F(1, 2), (n+i, n+j): -F(1, 2)})
        for i, j in combinations_with_replacement(range(n), 2):
            b = {(i, n+j): 1, (j, n+i): 1}
            c = {(j, i): 1 for i, j in b}
            for x, y in ((b, c), (c, b)):
                yield x, {key: F(1, len(y)) for key in y}
    else:
        for i, j in product(range(n), repeat=2):
            if kind == "U" or i != j:
                yield {(i, j): 1}, {(j, i): 1}
        if kind == "SU":
            for i in range(n-1):
                yield ({(i, i): 1, (n-1, n-1): -1},
                       {(j, j): int(i == j) - F(1, n) for j in range(n)})


def pairing(x, y):
    return sum(a * y.get((j, i), 0) for (i, j), a in x.items())


def geometry():
    for n in range(2, 10):
        for kind, d, dim, ric, cas in [
            ("U", n, n*n, F(n, 2), n),
            ("SU", n, n*n-1, F(n, 2), F(n*n-1, n)),
            ("SO", n, n*(n-1)//2, F(n-2, 4), F(n-1, 2)),
            ("Sp", 2*n, n*(2*n+1), F(n+1, 2), F(2*n+1, 2)),
        ]:
            basis = list(dual_basis(kind, n))
            equal("dimension", len(basis), dim)
            total = Counter()
            for x, y in basis:
                total.update(multiply(x, y))
            equal("Casimir", total, Counter({(i, i): cas for i in range(d)}))
            # Compute the Killing form by tracing the actual adjoint maps.
            for x, y in basis:
                h = sum(pairing(bracket(x, bracket(y, v)), w) for v, w in basis)
                trace_product = pairing(x, {(i, i): 1 for i in range(d)}) * sum(
                    y.get((j, j), 0) for j in range(d))
                equal("Ricci", F(h, 4), ric * (1 - F(trace_product, d)))
            mutate("wrong metric", total[0, 0], 2*cas)
            equal("Casimir trace", d*cas, dim)
            if kind == "U":
                centre = {(i, i): 1 for i in range(n)}
                equal("flat centre", all(not bracket(centre, x) for x, _ in basis), True)
                mutate("central Ricci", 0, n*ric)
            # Flip complete pairs, preserving the determinant in every case.
            diag = [-1]*(d//2*2) + [1]*(d % 2)
            chord = F(sum((1-v)**2 for v in diag), d)
            equal("normalized chord", chord, 2-2*F(sum(diag), d))
            mutate("extra dimension factor", chord, chord/d)


@lru_cache(None)
def tableaux(row):
    if len(row) == 1:
        return 1
    return sum(tableaux(sub) for sub in product(
        *(range(b, a+1) for a, b in zip(row, row[1:]))))


def dimensions():
    for n in range(2, 8):
        for row in combinations_with_replacement(range(5), n):
            lam = row[::-1]
            dim = prod(F(lam[i]-lam[j]+j-i, j-i)
                       for i, j in combinations(range(n), 2))
            equal("Weyl A", dim, tableaux(lam))
    for r in range(2, 11):
        for kind, d, shift in [("B", 2*r+1, F(1, 2)), ("C", 2*r, 1), ("D", 2*r, 0)]:
            rho = [r-i-1+shift for i in range(r)]
            for k in range(1, r + int(kind != "D")):
                row = [v + (i < k) for i, v in enumerate(rho)]
                dim = prod(F(row[i]**2-row[j]**2, rho[i]**2-rho[j]**2)
                           for i, j in combinations(range(r), 2))
                if kind != "D":
                    dim *= prod(F(u, v) for u, v in zip(row, rho))
                equal("Weyl BCD", dim, comb(d, k) - (comb(d, k-2)
                      if kind == "C" and k >= 2 else 0))
        mutate("symplectic exterior square", comb(2*r, 2)-1, comb(2*r, 2))


def shift(a, i, k):
    return a[:i] + (a[i]+k,) + a[i+1:]


def density(kind, rank):
    # Multiply all linear root factors on the torus, retaining exact integers.
    zero = (0,)*rank
    roots = []
    for i, j in combinations(range(rank), 2):
        roots.append(shift(shift(zero, i, 1), j, -1))
        if kind in "BCD":
            roots.append(shift(shift(zero, i, 1), j, 1))
    if kind in "BC":
        roots.extend(shift(zero, i, 1 if kind == "B" else 2) for i in range(rank))
    poly = Counter({zero: 1})
    for root in roots:
        nxt = Counter()
        for key, c in poly.items():
            nxt[key] += 2*c
            for sign in (-1, 1):
                nxt[tuple(a+sign*b for a, b in zip(key, root))] -= c
        poly = {key: c for key, c in nxt.items() if c}
    return Counter(poly)


def haar():
    for kind in ("U", "SU", "B", "C", "D"):
        for n in range(2 if kind == "SU" else 1, 5):
            poly = density(kind, n)
            zero = (0,)*n
            mass = poly[zero]
            equal("Weyl mass", mass, factorial(n)*(2**(n-(kind == "D"))
                  if kind in "BCD" else 1))
            for k in range(1, 2*n+5):
                if kind == "SU":
                    value = sum(c for key, c in poly.items()
                                if len(set(shift(key, 0, k))) == 1)*n
                else:
                    value = poly[shift(zero, 0, k)]*n
                if kind in "BCD":
                    value = 2*value + (mass if kind == "B" else 0)
                expected = {"U": 0, "SU": (-1)**(n-1)*(k == n),
                            "D": int(k % 2 == 0 and k < 2*n),
                            "C": -int(k % 2 == 0 and k <= 2*n),
                            "B": 1-int(k % 2 == 1 and k < 2*n)}[kind]
                equal("Haar "+kind, F(value, mass), expected)
                if kind == "U":
                    square = sum(poly[shift(shift(zero, i, k), j, -k)]
                                 for i, j in product(range(n), repeat=2))
                    equal("power variance", F(square, mass), min(n, k))
                if k == (n if kind in ("U", "SU") else 2*n):
                    mutate("endpoint "+kind, F(value, mass),
                           {"U": 1, "SU": (-1)**n, "B": 0, "C": 0, "D": 1}[kind])


def witnesses():
    for n in (3, 5):
        # Eliminate the last special-unitary angle before taking marginals.
        joint = Counter()
        for powers, coeff in density("SU", n).items():
            a = tuple(x-powers[-1] for x in powers[:-1])
            if not any(a[2:]):
                joint[a[:2]] += coeff
        mass = joint[0, 0]
        for j in (11, 13, 17):
            # Reweight by 1 + sum_i cos(2*pi*j*x_i)/n.
            for k in range(1, j+n+2):
                same = joint[k-j, 0] + joint[k+j, 0]
                cross = joint[k, -j] + joint[k, j]
                actual = F(same+(n-1)*cross, 2*n*mass)
                target = F(int(k == j), 2*n) + F(int(abs(k-j) == n), 2*n*n)
                equal("SU reweighting", actual, target)
                if abs(k-j) == n:
                    mutate("lost sideband", actual, 0)
    for r in (1, 2, 7, 31):
        # The common endpoint occupies one slot. Some variable slots
        # also move to zero, as in the singular edge witness.
        ref = [F(i, 4*r) for i in range(1, 2*r+1)]
        for moved in (1, r, 2*r):
            observed = [0]*moved + ref[moved:]
            for p in (1, 2, 3):
                bulk = sum(abs(x-y)**p for x, y in zip(ref, observed))/(2*r)
                full = sum(abs(x-y)**p for x, y in zip([0]+ref, [0]+observed))/(2*r+1)
                equal("folded common atom", full, F(2*r, 2*r+1)*bulk)
                mutate("discarded odd mass", full, bulk)


def transport():
    # Integrate squared displacements on successive quantile intervals,
    # optimizing the cut. The Bernoulli polynomial sums both Fourier signs.
    for n in range(1, 8):
        for row in combinations_with_replacement(range(5), n):
            xs = [F(j, 5) for j in row]
            offsets = [x - F(2*i+1, 2*n) for i, x in enumerate(xs)]
            cut = sum(offsets)/n
            cost = F(1, 12*n*n) + sum((y-cut)**2 for y in offsets)/n
            fourier = sum(t*t - t + F(1, 6) for x, y in product(xs, repeat=2)
                          for t in [(x-y) % 1]) / (2*n*n)
            equal("circular transport", cost, fourier)
        mutate("one Fourier sign", cost, fourier/2)
    # Remove the common n*zeta(2) term in the Haar numerator.
    for n, m in product(range(1, 17), range(1, 21)):
        j = n//m
        direct = sum(F(min(m*k, n)-n, k*k) for k in range(1, n+1))
        split = sum(F(m, k)-F(n, k*k) for k in range(1, j+1))
        equal("Haar power split", direct, split)
        if m >= n:
            equal("saturated power", split, 0)
        elif n % m:
            mutate("ceiling cutoff", direct, split+F(m*(j+1)-n, (j+1)**2))


def divide(poly, divisor):
    rem = list(poly)
    quot = [0]*max(0, len(poly)-len(divisor)+1)
    while len(rem) >= len(divisor):
        index = len(rem)-len(divisor)
        c = quot[index] = rem[-1]
        for j, b in enumerate(divisor):
            rem[index+j] -= c*b
        rem.pop()
    return quot, rem


@lru_cache(None)
def cyclotomic(order):
    poly = [-1]+[0]*(order-1)+[1]
    for k in range(1, order):
        if order % k == 0:
            poly, rem = divide(poly, cyclotomic(k))
            if any(rem):
                raise ArithmeticError("nonintegral cyclotomic division")
    return tuple(poly)


def root_sum(order, angles, k, expected):
    coeff = [0]*order
    for x in angles:
        coeff[x*k % order] += 1
    coeff[0] -= expected
    return not any(divide(coeff, cyclotomic(order))[1])


def samples():
    for n in (3, 5):
        f1 = {n: F(13, 24), 2*n: F(1, 8)}
        f2 = {2*n: F(3, 8)}
        for k in range(1, 6*n+1):
            t1 = 2*f1.get(k, 0)+f1.get(2*k, 0)
            # 2*cos(2*pi*k/(4*n)) at the only nonzero pair frequency.
            t2 = f2.get(2*k, 0)
            if k in f2:
                equal("shifted pair", root_sum(4*n, [1, -1], k, -2), True)
                t2 -= 2*f2[k]
            equal("odd triples", F(3*t1+t2, 4), int(k == n))
        mutate("triple shift", 3*f1[2*n]-f2[2*n], 3*f1[2*n]+f2[2*n])
        equal("odd capacity", 320*F(22, 7) < 1024 and 4096*n <= 2**15, True)
    for n in range(1, 10):
        for m in range(1, 18):
            size = n*(m//n+1)
            equal("trace size", size-n <= m < size, True)
            for k in range(1, m+1):
                equal("unitary grid", root_sum(size, range(size), k, 0), True)
            mutate("alias", root_sum(size, range(size), size, 0), True)
    for n in [3, 5, *range(6, 15)]:
        phases = ([0]+[3, 9]*((n-1)//2) if n % 2 else
                  [6, 0, 4, 8, 0, 6]+[3, 9]*((n-6)//2))
        order = 12*n
        phases[0] -= sum(phases)
        rows = [[(x+12*j) % order for x in phases] for j in range(n)]
        for row in rows:
            equal("determinant", sum(row) % order, 0)
        pool = sum(rows, [])
        for k in range(1, 2*n):
            target = n*(-1)**(n-1) if k == n else 0
            equal("special grid", root_sum(order, pool, k, target), True)
        mutate("wrong sign", root_sum(order, pool, n, -n*(-1)**(n-1)), True)
    for n in range(2, 15):
        for m in range(1, 40):
            grid = 8*(m+n)
            equal("character grid", grid > m+max(2*m, 2*n-2), True)
            equal("shift centre", sum(2*j-n-1 for j in range(1, n+1)), 0)
            for j in range(m+1):
                equal("reproduction", 2*(1-F(j, 2*m))-(1-F(j, m)), 1)
            if (n == 4 or n >= 6) and m >= n:
                nodes = (2**14*m+n-1)//n
                pairs = (n-3*(n % 2))*nodes//2
                equal("node margin", pairs >= 160*F(22, 7)*m, True)
                if n % 2:
                    equal("triple margin", 1-F(5, n)-F(24*m, n*nodes) >= F(1, 4), True)
    for size in range(1, 13):
        for k in range(1, 2*size+1):
            # Complex conjugate pairs are not assumed for the triple grid.
            phases = [a*j for j in range(size) for a in (1, 1, -2)]
            target = size*(2*(k % size == 0) + (k % (size//gcd(2, size)) == 0))
            equal("triple alias", root_sum(size, phases, k, target), True)
            if 2*k == size:
                mutate("even grid collapse", root_sum(size, phases, k, 0), True)
    for k in range(1, 25):
        char = Counter(range(-k, k+1, 2))
        char.subtract(range(2-k, k-1, 2))
        equal("SU2 trace character", char, Counter([-k, k]))


def characters():
    # Evaluate the signed alternant expansion of an orbit sum at the
    # identity, and compare its trivial coefficient with direct integration.
    for n in range(2, 5):
        delta = tuple(reversed(range(n)))
        poly = density("U", n)
        for row in combinations_with_replacement(range(-2, 3), n):
            orbit = set(permutations(row))
            degree = sum(map(abs, row))
            terms = Counter()
            for weight in orbit:
                equal("special frequency", max(abs(v-weight[-1]) for v in weight) <= degree, True)
                powers = tuple(a+b for a, b in zip(weight, delta))
                if len(set(powers)) < n:
                    continue
                sign = (-1)**sum(i < j for i, j in combinations(powers, 2))
                lam = tuple(a-b for a, b in zip(sorted(powers, reverse=True), delta))
                equal("absolute degree", sum(map(abs, lam)) <= degree, True)
                terms[lam] += sign
            equal("orbit norm", sum(map(abs, terms.values())) <= len(orbit), True)
            equal("orbit dimension", sum(c*tableaux(lam) for lam, c in terms.items()), len(orbit))
            equal("unitary orbit", terms[(0,)*n]*factorial(n), sum(poly[a] for a in orbit))
            su = sum(c for lam, c in terms.items() if len(set(lam)) == 1)
            total = sum(row)
            integral = (sum(poly[tuple(v-total//n for v in a)] for a in orbit)
                        if total % n == 0 else 0)
            equal("special orbit", su*factorial(n), integral)
            if len(set(row)) == 1 and row[0]:
                mutate("determinant restriction", su, terms[(0,)*n])
        for m in (1, 2*n*n-1, 2*n*n, 4*n*n+1):
            ell = 1+m//(2*n*n)
            equal("squared test degree", 2*n*n*(ell-1) <= m < 2*n*n*ell, True)
            # Reduce the shifts modulo one mesh interval, in units 1/(2nL).
            free = [2*j-n-1 for j in range(1, n)]
            shifts = free + [-sum(free)]
            equal("shifted Weyl grid", min((a-b) % (2*n)
                                          for a, b in permutations(shifts, 2)), 2)
            mutate("unshifted grid", len(set(shifts)), len(set([0]*n)))


def small_fields():
    # In F_9 = F_3[i], i^2 = -1. The quadratic character is the norm
    # followed by the quadratic character of F_3. A repeated factor of a
    # cubic or quintic must have a root in F_9.
    def evaluate(poly, x, y):
        u = v = 0
        for c in reversed(poly):
            u, v = (u*x-v*y+c) % 3, (u*y+v*x) % 3
        return u, v

    for g in (1, 2):
        d = 2*g+1
        sums = []
        for coeffs in product(range(3), repeat=d):
            f = coeffs + (1,)
            derivative = [j*f[j] for j in range(1, d+1)]
            s1 = s2 = 0
            for x, y in product(range(3), repeat=2):
                u, v = evaluate(f, x, y)
                if (u, v) == (0, 0) and evaluate(derivative, x, y) == (0, 0):
                    break
                if y == 0:
                    s1 += (0, 1, -1)[u]
                s2 += (0, 1, -1)[(u*u+v*v) % 3]
            else:
                sums.append((s1, s2))
                if g == 1:
                    equal("nonsplit Newton", s1*s1+s2, 6)
        equal("squarefree family", len(sums), 2*3**(d-1))
        equal("odd mean", sum(a for a, _ in sums), 0)
        if g == 2:
            trace = -F(sum(b for _, b in sums), 3*len(sums))
            eta = F(1, 2) + F(3, 4)
            equal("even mean", abs(trace+1) <= eta, True)
            mutate("Frobenius sign", abs(trace-1) <= eta, True)

    # Sum the first Kloosterman traces over all nonzero parameters.
    # Each independent additive sum on F_q^* equals -1.
    for q in (3, 5):
        n = 7
        phases = [sum(row) for row in product(range(1, q), repeat=n)]
        equal("Kloosterman mean", root_sum(q, phases, 1, -1), True)
        mutate("Kloosterman sign", root_sum(q, phases, 1, 1), True)
        for m in range(1, 6):
            char_bound_sq = F(q, (n*(q-1))**2)
            scaled = char_bound_sq*n**(2*m)/n**2
            equal("Katz normalization", scaled, F(n)**(2*m-4)*q/(q-1)**2)
            mutate("unnormalized transfer", scaled, char_bound_sq*n**(2*m))


def arithmetic():
    # Prime fields with small genus: compare the leading resultant coefficient
    # to q^g using the product over the roots of a split squarefree polynomial.
    for q, g in [(3, 1), (5, 1), (5, 2), (7, 2)]:
        d = 2*g+1
        squares = {x*x % q for x in range(1, q)}
        total = 0
        for a in product(range(q), repeat=d-1):
            res = prod((pow(x, d-1, q)+sum(c*pow(x, i, q)
                        for i, c in enumerate(a))) % q for x in range(d)) % q
            total += 0 if res == 0 else (1 if res in squares else -1)
        equal("resultant", total, q**g)
        mutate("root sign", total, -q**g)
    for g in range(1, 40):
        d = 2*g+1
        for q in (3, 5, 7, 11):
            for k in range(1, g+1):
                exponent = k-2-2*((d-k)//2)
                equal("sieve", exponent <= -2 and k*k <= 4*q**(k-1), True)
        for q in ((10*d)**2, (10*d+1)**2-1, (25*d+1)**2+5):
            t = isqrt(q)
            b = t+10*d
            equal("point count", t*(q+b+d*t) < (q-g)*(b+1-g), True)
            equal("twist bound", (d*t+q-1+q*b-q*t)**2 <= (32*d*t)**2*q, True)


def constants():
    equal("local smoothing", 2**56*6*7**2 + 32 + 2**47*4 <= 2**65, True)
    # Square the cost a^p (r^2 t^2)^(1-p) t at p=3/2.
    # It must be invariant from shell to shell, yielding logarithmic growth.
    for r in (1, 2, 7, 31):
        b = F(1, r*2**10)
        a = r*r*b**3
        for j in range(10):
            t = b*2**j
            square = a**3*t*t/(r*r*t*t)
            equal("critical shells", square, b**3*a*a)
            mutate("lost shell width", square, square/(t*t))
    equal("edge mass", F(1, 2*20**2*2**12) >= F(1, 2**22), True)
    equal("sine lower", F(2, 1)**3*F(22, 7)**6 <= 2**15, True)
    equal("bulk positivity", 24*40*2**12 <= 2**24, True)
    equal("edge inverse", F(256*4, 2**16) < F(1, 8), True)
    equal("tail budget", 2**34 * 2**10 * 2**7 * 2 <= 2**56, True)
    equal("power bulk mass", F(1, 2**20*16*3*32) >= F(1, 2**31), True)
    equal("power edge mass", F(2, 2**27*3*64**3) >= F(1, 2**47), True)
    equal("power edge tail", F(128*8, 3*2**10) <= 1, True)
    for beta in range(1, 10):
        for r in range(1, 81):
            scale = F(1, r)
            budget = scale**(beta+1)
            equal("power crossing", scale**(beta+3), budget/(r*r))
        mutate("edge exponent", F(1, 2)**(beta+3), F(1, 2)**(beta+2))
    mutate("critical power", 3-2*F(3, 2), 1)
    for r in range(1, 81):
        for j in range(1, 10):
            b = F(1, r*j)
            a = b**3*r*r
            equal("edge scale", (r*a)*j**3, 1)
            equal("critical scale", b**3*a**2, a**3/r**2)
            equal("local cutoff", a/(r*r*b*b), b)


if __name__ == "__main__":
    for test in (geometry, dimensions, haar, witnesses, transport, samples, characters,
                 small_fields, arithmetic, constants):
        test()
    for section, count in sorted(counts.items()):
        print(f"{section}: {count}")
    print(f"PASS {sum(counts.values())} checks including {counts['mutations rejected']} rejected mutations")
