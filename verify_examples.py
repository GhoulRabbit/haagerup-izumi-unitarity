#!/usr/bin/env python3
"""Finite checks for the examples in version 2. Run with Python 3.10+.

All calculations use exact integers. The script is self-contained and reads
no data files. Its stdout is the complete transcript in examples.txt.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import gcd, isqrt, lcm

if not __debug__:
    raise SystemExit("Run without -O: the tests use assertions.")


@cache
def primes(n):
    """Distinct primes dividing a positive integer."""
    p, out = 2, []
    while p*p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0:
                n //= p
        p += 1
    return tuple(out + ([n] if n > 1 else []))


def divisors(n):
    return [x for x in range(1, n+1) if n % x == 0]


def square_divisors(n):
    return [x for x in range(1, isqrt(n)+1) if n % (x*x) == 0]


def jacobi(u, n):
    assert n % 2 and gcd(u, n) == 1
    sign = 1
    for p in primes(n):
        while n % p == 0:
            sign *= 1 if pow(u, (p-1)//2, p) == 1 else -1
            n //= p
    return sign


def scalings(n):
    """One CRT representative for each vector of local square classes."""
    choices = []
    for p in primes(n):
        m = n
        while m % p == 0:
            m //= p
        unit = m*pow(m, -1, p)
        nonsquare = next(i for i in range(2, p) if jacobi(i, p) < 0)
        choices.append((unit, unit*nonsquare))
    for parts in product(*choices):
        yield sum(parts) % n


# All 2-by-2 matrices are stored in row-major order.
def mul(X, Y):
    a, b, c, d = X
    e, f, g, h = Y
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def shift(X, i):
    a, b, c, d = X
    return a+i, b, c, d+i


def smith(X):
    a, b, c, d = X
    g = gcd(a, b, c, d)
    return g, abs(a*d-b*c)//g


def matrix(s, A, C):
    # First Smith entries A for gamma-I and C for gamma+I.
    d = -1 + C*(2*pow(C, -1, A) % A)
    a, c = s+2-d, A*C
    b, rem = divmod(a*d-1, c)
    assert rem == 0 and b % c == 0
    return a, b, c, d


def quadratic(gamma, X):
    # Numerator of the self-pairing from GRW (61), on a row vector.
    a, b, c, d = gamma
    x, y = X
    return (a*x+c*y)*y-(b*x+d*y)*x


def blocks(s, A, C):
    """Return diagonal coefficients (unit, cyclic order) of H+ and H-."""
    B, mu = s//A, s+4
    G = matrix(s, A, C)
    a, b, c, d = G
    assert a*d-b*c == 1 and a+d == s+2
    assert smith(shift(G, -1)) == (A, B)
    assert smith(shift(G, 1)) == (C, mu//C)
    G2 = mul(G, G)
    assert smith(shift(G2, -1)) == (A*C, B*(mu//C))

    # On coker(G-I) the positive block is the inverse central form.
    def plus(x, y):
        return quadratic(G, (C*y, x+(d-1)//A*y)) % s

    assert [plus(1, 0), plus(0, 1), plus(1, 1)] == [
        C*A % s, -C*B % s, C*(A-B) % s]

    # Map coker(G+I) into coker(G^2-I) by right multiplication by G-I.
    # The quadratic value is half the self-pairing, at odd order.
    def minus(x, y):
        u, v = A*y, x+(d+1)//C*y
        X = (u*(a-1)+v*c, u*b+v*(d-1))
        k, rem = divmod(quadratic(G2, X), s)
        assert rem == 0
        return k*pow(2, -1, mu) % mu

    q, r = minus(1, 0), minus(0, 1)
    assert minus(1, 1) == (q+r) % mu
    assert (gcd(q, mu), gcd(r, mu)) == (C, mu//C)
    return ((C, B), (-C, A)), ((q//C, mu//C), (r//(mu//C), C))


def spectra(pair):
    """Full twist histograms on the group, grouped by normalized Gauss phase."""
    (u, a), (v, b) = pair
    values = Counter((u*x*x*b+v*y*y*a) % (a*b)
                     for x in range(a) for y in range(b))
    assert lcm(*(a*b//gcd(j, a*b) for j in values)) == a
    out = set()
    for h in scalings(a*b):
        # The odd cyclic Gauss sum has phase Jacobi(u,n) times 1 or i.
        phase = (a % 4 == 3)+(b % 4 == 3)
        phase += 2*(jacobi(h*u, a)*jacobi(h*v, b) == -1)
        hist = tuple(sorted((h*j % (a*b), m) for j, m in values.items()))
        out.add((phase % 4, hist))
    return out


def matrix_counts():
    squares = [t*t for t in range(3, 40, 2)]
    sizes = sorted(set(range(3, 226, 2)) | set(squares))
    count = total = 0
    examples = {}
    for s in sizes:
        mu = s+4
        by_A = {}
        for A in square_divisors(s):
            data = set()
            for C in square_divisors(mu):
                P, N = blocks(s, A, C)
                count += 1
                # The positive and negative block Gauss sums are opposite.
                # Since gcd(s,mu)=1 their changes of roots are independent.
                for (p, x), (n, y) in product(spectra(P), spectra(N)):
                    if (p-n) % 4 == 2:
                        data.add((x, y))
            assert len(data)*2 == (1 << len(primes(s//(A*A))))*len(divisors(mu))
            by_A[A] = len(data)
        num = sum(by_A.values())
        assert 2*num == len(divisors(s))*len(divisors(mu))
        total += num
        if s in squares:
            t = isqrt(s)
            examples[t] = {o: by_A[t//o] for o in divisors(t)}
    assert examples[9] == {1: 2, 3: 4, 9: 4}
    assert examples[15] == {1: 1, 3: 2, 5: 2, 15: 4}
    print(f"Smith forms and paired spectra: {count} matrices, {len(sizes)} sizes, {total} data sets.")
    print("  Range: odd 3 <= s <= 225 and s=t^2 for odd 3 <= t <= 39.")
    print("  Cyclic construction, pointed order -> number of distinct paired spectra:")
    for t in (9, 11, 15, 27, 29, 39):
        row = examples[t]
        print(f"    t={t}: {row}, total {sum(row.values())}")


def multiples(g, B, A):
    x, y = g
    return {(i*x % B, i*y % A) for i in range(lcm(B//gcd(x, B), A//gcd(y, A)))}


def mark_checks():
    tested = 0
    forced = set()
    for s in range(3, 226, 2):
        for A in square_divisors(s):
            B = s//A
            E = list(product(range(B), range(A)))
            # Numerator of -q_N from the Smith construction with C=1.
            def q(z):
                x, y = z
                return (x*x-(B//A)*y*y) % B

            found, seen = set(), set()
            for x, y in E:
                if q((x, y)):
                    continue
                L = frozenset(multiples((x, y), B, A))
                if L in seen:
                    continue
                seen.add(L)
                t, n = len(L), s//len(L)
                perp = {(u, v) for u, v in E if (u*x-(B//A)*v*y) % B == 0}
                assert L <= perp and len(perp) == n and n % t == 0
                # Search for a generator of E/L without using the predicted order o.
                def in_L(z, i):
                    return (i*z[0] % B, i*z[1] % A) in L

                z = next((g for g in E if all(not in_L(g, n//p)
                                               for p in primes(n))), None)
                if z is None:
                    continue
                assert in_L(z, n)
                u, rem = divmod(n*n*q(z), B)
                assert rem == 0
                o = n//gcd(n, u)
                assert (A, B) == (t//o, n*o) and gcd(n//t, t//o) == 1
                assert all(n*(q((z[0]+i, z[1]+j))-q(z)) % B == 0 for i, j in L)
                # The cyclic carry product has r*k/n carries for an element r
                # of order k. Compare it to the conductor on every subgroup.
                for r in range(1, n):
                    k = n//gcd(n, r)
                    lifted = q((r*z[0], r*z[1]))
                    assert (B*u*r*(r*k//n)-n*k*lifted) % (n*B) == 0
                found.add((t, o))
                tested += 1
                if (n, n//t) == (9, 3):
                    forced.add(o)
            predicted = {(t, t//A) for t in square_divisors(s) if t % A == 0
                         and any((s//(t*t)*v*v-1) % A == 0 for v in range(A))}
            assert found == predicted
    assert forced == {3}
    print(f"Cyclic quotients: {tested} isotropic markings for odd 3 <= s <= 225.")
    print("  G=C9, |H|=3: only pointed order 3. All cyclic restrictions match.")

    # Partial markings of the hyperbolic group of order 225.
    for t in (3, 5):
        u = 15//t
        L = {(0, u*j) for j in range(t)}
        F = list(product(range(15), repeat=2))
        perp = [(x, y) for x, y in F if all((x*j) % 15 == 0 for _, j in L)]
        def quotient_exp(S):
            return next(r for r in divisors(15)
                        if all((r*x % 15, r*y % 15) in L for x, y in S))
        assert len(perp)//t == u*u and quotient_exp(perp) == u
        assert len(F)//t == 15*u and quotient_exp(F) == 15
    print("  Partial markings at N=15: (G,H)=(C15 x Cu, Cu x Cu), u=5 and 3.")

    # E=C9 x C9, L=3E, q_N(x,y)=e((x^2-y^2)/9).
    L = set(product(range(0, 9, 3), repeat=2))
    assert len(L) == 9 and all((x*x-y*y) % 9 == 0 for x, y in L)
    assert all((-3*((1+x)**2-y*y)) % 9 == 6 for x, y in L)
    print("  E=C9 x C9, L=3E: C3 x C3 quotient, conductor e(-1/3) on the first axis.")

    # All Lagrangians in the two order-729 examples. A subgroup of a
    # two-generator finite abelian group has at most two generators.
    for o in (3, 9):
        A, B = 27//o, 27*o
        E = list(product(range(B), range(A)))
        def val(z):
            return (z[0]**2-o*o*z[1]**2) % B
        cyclic = {frozenset(multiples(z, B, A)) for z in E if not val(z)}
        lag = set()
        for U, V in product(cyclic, repeat=2):
            if len(U) < len(V) or len(U)*len(V) != 27:
                continue
            L = frozenset(((x+r) % B, (y+s) % A) for x, y in U for r, s in V)
            if len(L) == 27 and not any(map(val, L)):
                lag.add(L)
        types = set()
        for L in lag:
            def exponent(z):
                return next(k for k in (1, 3, 9, 27)
                            if (k*z[0] % B, k*z[1] % A) in L)
            k = max(map(exponent, E))
            order = lcm(*(B//gcd(B, exponent(z)*val(z)) for z in E))
            types.add((k, 27//k, order))
        assert types == ({(27, 1, 3), (9, 3, 9)} if o == 3 else {(27, 1, 9)})
        print(f"  t=27, initial order {o}: {len(lag)} Lagrangians, (k,j,class order)={sorted(types)}.")


def powers_and_signs():
    checks = 0
    for t in range(3, 100, 2):
        mu = t*t+4
        for C in square_divisors(mu):
            a = t*pow(2, -1, C) % C
            d = t-a
            b, rem = divmod(a*d+1, C)
            assert not rem and b % C == 0
            M = a, b, C, d
            G = mul(M, M)
            assert smith(shift(G, -1)) == (t, t)
            assert smith(shift(G, 1)) == (C, mu//C)
            # L is the row image of I+M^{-1} mod t.
            L = {((i*(1-d)+j*C) % t, (i*b+j*(1-a)) % t)
                 for i, j in product(range(t), repeat=2)}
            assert len(L) == t and any(gcd(t, x, y) == 1 for x, y in L)
            assert all(((a*x+C*y-x) % t, (b*x+d*y-y) % t) == (0, 0) for x, y in L)
            assert all(quadratic(G, z) % (t*t) == 0 for z in L)
            checks += 1
    print(f"Determinant -1 square construction: {checks} matrices, odd 3 <= t <= 99.")

    M = 2, 1, 1, 1
    X = 1, 0, 0, 1
    fib, luc = [0, 1], [2, 1]
    for _ in range(128):
        for seq in (fib, luc):
            seq.append(seq[-1]+seq[-2])
    count = 0
    for i in range(1, 65):
        X = mul(X, M)
        if i == 1 or i % 3 == 0:
            continue
        P, N = (luc[i], luc[i]), (fib[i], 5*fib[i])
        if i % 2 == 0:
            P, N = N, P
        assert X[0]+X[3] == luc[2*i]
        assert (smith(shift(X, -1)), smith(shift(X, 1))) == (P, N)
        # A row lies in the lattice iff its product with the adjugate
        # is zero modulo the determinant. Test the permutation order.
        a, b, c, d = shift(X, -1)
        Y = 1, 0, 0, 1
        for h in range(1, i+1):
            Y = mul(Y, M)
            Z = mul(shift(Y, -1), (d, -b, -c, a))
            assert all(x % (a*d-b*c) == 0 for x in Z) == (h == i)
        if i >= 4 and i & (i-1) == 0:
            assert luc[i//2] % (2*i) == i-1
        count += 1
    print(f"Fibonacci-Lucas powers: {count} permutation orders, 2 <= i <= 64, 3 does not divide i.")

    # Lift 2 mod mu to a unit that fixes all t^2-th roots.
    t, mu = 39, 1525
    ell = 1+t*t*pow(t*t, -1, mu)
    assert ell % mu == 2 and ell % (t*t) == 1
    assert primes(mu) == (5, 61) and mu == 5**2*61
    assert [jacobi(ell, p) for p in primes(mu)] == [-1, -1]
    assert jacobi(ell, mu) == -1
    allowed = sorted(tuple(p for p in primes(mu) if jacobi(h, p) < 0)
                     for h in scalings(mu) if jacobi(h, mu) == 1)
    assert allowed == [(), (5,)]
    # Independently check the action on the actual unnormalized Gauss sum.
    ring, _ = roots(mu)

    def gauss(h):
        counts = Counter(h*x*x % mu for x in range(mu))
        return ring(counts[j] for j in range(mu))

    g = gauss(1)
    assert (g*g-mu).zero() and (gauss(ell)+g).zero()
    print(f"t=39: mu=5^2*61, ell={ell}. Both local signs -1, Jacobi sign -1.")
    print("  Admissible prime sets: empty and {5}. G(1)^2=1525 and G(ell)=-G(1).")


def roots(n):
    """Group-ring arithmetic. No approximation of a root of unity is used."""
    class R(tuple):
        def __add__(x, y):
            if isinstance(y, int):
                y = y*e(0)
            return R(a+b for a, b in zip(x, y))

        __radd__ = __add__

        def __neg__(x):
            return R(-a for a in x)

        def __sub__(x, y):
            return x+(-y)

        def __mul__(x, y):
            if isinstance(y, int):
                return R(a*y for a in x)
            c = [0]*n
            for i, a in enumerate(x):
                if a:
                    for j, b in enumerate(y):
                        c[(i+j) % n] += a*b
            return R(c)

        __rmul__ = __mul__

        def zero(x):
            # Multiplying by prod_{p|n}(1-X^(n/p)) kills precisely the
            # nonprimitive characters. What remains is zero iff the
            # original polynomial vanishes at a primitive nth root.
            for p in primes(n):
                x = R(a-x[i-n//p] for i, a in enumerate(x))
            return not any(x)

    def e(k):
        return R(int(i == k % n) for i in range(n))
    return R, e


def modular_checks():
    # Full center for n=3. Both q and u have coefficient 1.
    # Use 2 times the unnormalized matrix to keep integer coefficients.
    _, e = roots(21)
    g3 = sum(e(7*x*x) for x in range(3))
    g7 = sum(e(3*x*x) for x in range(7))
    assert (g3*g3+3).zero() and (g7*g7+7).zero()
    B = 5+(-g3*g7)  # twice b
    dims = [2*e(0), B, B+2, B-2, B-2, B-2]
    scale = 3*(B+2)
    labels = list(product(range(3), range(6)))

    def entry(X, Y, old=False):
        a, i = X
        b, j = Y
        if i > j:
            i, j = j, i
        if i == 0:
            v = dims[j]
        elif i == 1:
            v = dims[0] if j == 1 else dims[2] if j == 2 else -dims[3]
        elif i == 2:
            v = -dims[2] if j == 2 else 0*e(0)
        else:
            k = (1 if old else 2)*3*(i-2)*(j-2)
            v = -dims[3]*(e(k)+e(-k))
            if old:
                return e(-7*a*b)*v
        return e(-14*a*b)*v

    def dot(x, y):
        return sum(a*b for a, b in zip(x, y))

    def times(X, Y):
        cols = list(zip(*Y))
        return [[dot(row, col) for col in cols] for row in X]

    S = [[entry(x, y) for y in labels] for x in labels]
    T = [e(7*a*a+[0, 0, -7, 3, 12, 27][i]) for a, i in labels]
    ST = [[v*t for v, t in zip(row, T)] for row in S]
    for matrix_, norm in ((times(S, S), scale*scale),
                          (times(times(ST, ST), ST), scale*scale*scale)):
        for row, (a, i) in zip(matrix_, labels):
            for value, (b, j) in zip(row, labels):
                assert (value-norm*int((a+b) % 3 == 0 and i == j)).zero()

    # Complex conjugation negates the pointed coordinate.
    old_row = [entry((2, 3), y, old=True) for y in labels]
    defect = dot(S[labels.index((1, 0))], old_row)
    assert (7*defect+scale*scale).zero() and not defect.zero()
    assert not (e(3)+e(-3)-e(6)-e(-6)).zero()
    print("n=3: exact 18 by 18 checks S^2=(ST)^3=charge conjugation after normalization.")
    print("  Half-pairing row product -1/7. Corrected row product 0.")

    # Rank twelve. Form the numerator directly using N_B, with scale 2
    # on every dimension. The four positive twists have cube one.
    _, e = roots(13)
    r = sum(e(i*i) for i in range(13))
    assert (r*r-13).zero()
    B = 11+3*r
    dims = [2*e(0), B]+[B+2]*4+[B-2]*6
    cubes = [0]*6+[3*z*z for z in range(1, 7)]
    num = 0
    for i, x in enumerate(dims):
        for j, y in enumerate(dims):
            mult = int(i+j == 1) if min(i, j) == 0 else 1
            if i == j and i >= 2:
                mult += 1 if i < 6 else -1
            num += mult*x*y*e(cubes[i]-cubes[j])
    den = sum(x*x for x in dims)
    assert (den-234*B).zero() and (num-4*den).zero()
    print("Rank twelve: direct third-indicator numerator / global dimension = 4.")


if __name__ == "__main__":
    print("Version 2: finite arithmetic and modular-data checks")
    matrix_counts()
    mark_checks()
    powers_and_signs()
    modular_checks()
    print("PASS. These finite tests do not certify categorical existence or the general proofs.")
