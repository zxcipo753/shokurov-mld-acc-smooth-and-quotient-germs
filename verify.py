"""Finite checks for minimal log discrepancies and simultaneous contacts.

Run with python3 -I -B verify.py. All computations use the standard library.
The tests illustrate individual steps and limitations of the argument.
They do not certify the general geometric or model-theoretic claims.
"""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd
from random import Random


if not __debug__:
    raise RuntimeError("This verifier requires assertions")


def dot(a, b):
    assert len(a) == len(b)
    return sum(x*y for x, y in zip(a, b))


def rank(rows):
    """Gaussian elimination over Q, using fraction-free pivot elimination."""
    a = [list(r) for r in rows if any(r)]
    if not a:
        return 0
    k = 0
    for j in range(len(a[0])):
        i = next((i for i in range(k, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[i], a[k] = a[k], a[i]
        for p in range(k+1, len(a)):
            if a[p][j]:
                a[p] = [a[k][j]*x-a[p][j]*y for x, y in zip(a[p], a[k])]
                g = gcd(*a[p])
                if g > 1:
                    a[p] = [x//g for x in a[p]]
        k += 1
        if k == len(a):
            break
    return k


def linear_jet_cost(n, variables, equations):
    """Each equation is sum c*t^a*X_j = rhs mod t^M, in coefficient rows."""
    rows = []
    for M, terms, rhs in equations:
        assert n >= M
        for i in range(M):
            r = [0]*(n*variables)
            for c, a, j in terms:
                if i >= a:
                    r[j*n+i-a] += c
            rows.append(r+[rhs.get(i, 0)])
    codim = rank([r[:-1] for r in rows])
    return codim if rank(rows) == codim else None


def projection_and_specialization():
    fibers = special = drops = empty = 0
    # Dense projection versus vertical fiber, with a free leading coefficient.
    # Select the branch Y = t^p X modulo t^n or X = Y = 0 modulo t^q.
    for n in range(1, 12):
        for p, q in product(range(n+1), repeat=2):
            graph = [(n, [(1, 0, 1), (-1, p, 0)], {})]
            small = [(q, [(1, 0, i)], {}) for i in (0, 1)]
            c = linear_jet_cost(n, 2, graph)
            d = linear_jet_cost(n, 2, small)
            assert (c, d) == (n, 2*q)
            # If q>0 the dense part of the projection has cost c. Over
            # ord X>=q the fiber acquires the second branch.
            projected = min(c, q+min(q, c))
            assert min(c, d) == projected
            fibers += 1
    # Resolving coefficients and one point together. X=t^p, Y=0
    # gives a section after multiplying the first diagnostic by lam.
    for n in range(2, 11):
        for a, b, p in product(range(n), repeat=3):
            def cost(lam):
                return linear_jet_cost(n, 2, [
                    (n, [(lam, a, 0), (1, b, 1)], {a+p: lam}),
                    (n, [(1, b+1, 1)], {}),
                ])
            c0, c1, c2 = cost(0), cost(1), cost(-3)
            assert c0 <= c1 == c2
            assert c1 == n-min(a, b)+max(0, n-(a+b+1-min(a, b)))
            drops += c0 < c1
            special += 1
            # Changing only the multiplier can destroy every solution.
            if a+p < n:
                assert linear_jet_cost(n, 1, [(n, [(0, a, 0)], {a+p: 1})]) is None
                empty += 1
    # (lambda X - 1)(Y,Z) = 0 has a large component that escapes.
    for lam in (1, -1, 2, 17):
        assert rank([[lam, 0, 0], [0, 0, 0]]) == 1
        assert rank([[0, -1, 0], [0, 0, -1]]) == 2
        assert lam*F(1, lam) == 1
    assert drops > 0 and empty > 0
    print("projection and specialization", fibers, special, "drops", drops,
          "empty after a wrong specialization", empty)


def mul(p, q):
    """Sparse polynomials in t and a residue indeterminate U."""
    result = defaultdict(int)
    for (i, j), a in p.items():
        for (k, l), b in q.items():
            result[i+k, j+l] += a*b
    return {d: a for d, a in result.items() if a}


def leading(p):
    n = min(i for i, j in p)
    return n, {j: a for (i, j), a in p.items() if i == n}


def eval_u(p, u):
    return sum(a*pow(u, j) for j, a in p.items())


def root_and_residue_tests():
    first = second = fractional = tied = 0
    # P is a product of ((z-p)^2 - c*t^s) with s odd. The two
    # conjugate Puiseux roots average to p. The generic ball order is
    # computed both by factor distances and by actual polynomial expansion.
    for s, w in product(range(1, 16, 2), repeat=2):
        for q in range(11):
            p = mul({(2*q, 2): 1, (s, 0): -1},
                    {(2*q, 2): 1, (w, 0): -3})
            n, ang = leading(p)
            want = 2*min(q, F(s, 2))+2*min(q, F(w, 2))
            assert n == want and len(ang) == 1
            if q and n > min(2*q-2, s)+min(2*q-2, w):
                assert max(s, w) > 2*(q-1)
                first += 1
                fractional += max(s, w) == 2*q-1
    # At depth j-1, leading residues can be isolated by a residue test.
    # No root is closer. With z=p+t^q U the angular polynomial is U^b.
    for q, b, u0 in product(range(10), range(1, 8), (-5, -2, 1, 3)):
        p = {(q*b, b): 1, (q*b+2, 0): -1}
        n, a = leading(p)
        assert n == q*b and eval_u(a, u0) == pow(u0, b) != 0
        assert eval_u(a, 2*u0) != pow(u0, b)
        # The angular equation has b simple roots in characteristic zero.
        assert b*pow(u0, b-1) != 0
        for h in (-1, 0, 4):
            # Expanding (u0+t*h)^b changes nothing at the critical order.
            poly = {(q*b+i, 0): comb(b, i)*pow(u0, b-i)*pow(h, i)
                    for i in range(b+1) if pow(h, i)}
            assert leading(poly) == (n, {0: pow(u0, b)})
        second += 1
    # Leading terms of equal order must be combined as polynomials.
    for q, c, u0 in product(range(9), (1, 4, 9, 16), range(-5, 6)):
        n, a = leading({(2*q, 2): 1, (2*q, 0): -c})
        assert (eval_u(a, u0) == 0) == (u0*u0 == c)
        tied += u0*u0 == c
    assert first and second and fractional and tied
    print("prefix alternatives", first, second, "fractional distances",
          fractional, "root ties", tied)


def residue_lifting():
    preserved = changed = bad_degree = crossing = 0
    # Roots alpha_i + u*beta_i of residue polynomials, tracked over Q((u)).
    # Equal degree alone fails when the number of distinct roots drops.
    lines = list(product(range(-2, 3), repeat=2))
    for a, b, c in combinations(lines, 3):
        factors = [{a, b}, {b, c}]
        generic = set.union(*factors)
        special = {v[0] for v in generic}
        assert len(special) <= len(generic)
        if len(special) == len(generic):
            for r in generic:
                old = [r in p for p in factors]
                new = [r[0] in {x[0] for x in p} for p in factors]
                assert old == new
            preserved += 1
        else:
            # Some distinct linear factors acquire a common zero.
            assert any(u[0] == v[0] for u, v in combinations(generic, 2))
            changed += 1
    # Monic root family z^2=t^(2q)+u*t^p. A fixed discriminant order
    # excludes exactly the p<2q cases, where the first u-expansion term
    # of sqrt(1+u*t^(p-2q)) has a negative exponent.
    for p, q in product(range(20), range(1, 10)):
        generic_order, special_order = min(p, 2*q), 2*q
        assert (generic_order == special_order) == (p >= 2*q)
        crossing += p < 2*q
    # A root of u*U-c escapes upon specialization if the degree is dropped.
    for c in range(1, 14):
        assert all(0*u-c != 0 for u in range(-10, 11))
        bad_degree += 1
    assert preserved and changed
    print("residue labels", preserved, "collisions", changed,
          "degree drops", bad_degree, "discriminant jumps", crossing)


def resolution_weights():
    good = cancellations = wrong = 0
    # Resolved orders (n,2n+r,r) and ray (1,2,0).
    # The third coordinate has sublinear order and must survive.
    monomials = list(product(range(4), repeat=3))
    for r in range(1, 6):
        n = 40*r+7
        h, k, bad = (n, 2*n+r, r), (1, 2, 0), (1, 1, 0)
        for m, m2 in combinations(monomials, 2):
            same = dot(m, h) == dot(m2, h)
            if same:
                assert dot(m, k) == dot(m2, k)
                wrong += dot(m, bad) != dot(m2, bad)
            # Compare the polynomial in the reparametrizing scalar mu.
            for c in (-1, 2):
                before, after = defaultdict(int), defaultdict(int)
                for v, u in [(m, 1), (m2, c)]:
                    before[dot(v, h)] += u
                    after[dot(v, h)] += u*pow(-3, dot(v, k))
                assert any(before.values()) == any(after.values())
                cancellations += not any(after.values())
                good += 1
    # New weights can preserve the polynomial in mu without preserving
    # its value at the single choice mu=1.
    assert pow(1, 2)-1 == 0 and pow(3, 2)-1 != 0
    assert wrong and cancellations
    print("weight tests", good, "cancellations", cancellations,
          "failures of unstabilized weights", wrong)


def prefix_induction():
    """Closed monomial contact loci, including h=5,6 and positive prefixes."""
    rng = Random(83)
    counts = positive = strict = 0
    for h in range(1, 7):
        for _ in range(9):
            limit = 4 if h <= 4 else 3
            # Two lists, each forcing a vertical cutoff.
            lists = []
            for l in range(2):
                data = [(limit, (0,)*h)]
                data += [(rng.randrange(2), tuple(rng.randrange(3)
                          for i in range(h))) for _ in range(3)]
                if not l:
                    data += [(0, tuple(int(i == a) for i in range(h)))
                             for a in range(h)]
                lists.append(data)
            boxes = list(product(range(limit+1), repeat=h))
            values = {x: tuple(min(s+dot(v, x) for s, v in group)
                               for group in lists) for x in boxes}
            # Independent contact computation as union of coordinate subspaces.
            graph = {}
            for m in product(range(limit+1), repeat=2):
                possible = [x for x in boxes if all(a >= b
                            for a, b in zip(values[x], m))]
                if possible:
                    graph[m] = min((sum(x), x) for x in possible)
            for threshold, is_strict in product(range(4), (False, True)):
                b = (h+1, 2)
                def success(value):
                    return value > threshold if is_strict else value >= threshold
                options = [(e, sum(m), m, x) for m, (e, x) in graph.items()
                           if success(dot(m, b)-e)]
                if not options:
                    continue
                e, _, m, x = min(options)
                L = min(x)
                axis = x.index(L)
                assert all(n <= 1+(threshold+e)//min(b) for n in m)
                fixed = [v for v in boxes if v[axis] == L and min(v) >= L]
                # In a generic frozen series the first free coefficient is a unit.
                possible = [sum(v)-h*L for v in fixed
                            if success(dot(values[v], b)-sum(v))]
                assert min(possible) == e-h*L
                if L:
                    D = max(1, (max(m)+L-1)//L)
                    assert all(D*q >= max(m) for q in x)
                    # A truncated monomial may be discarded only when one
                    # of its exponents is at least D and the powers are tested.
                    for l, group in enumerate(lists):
                        for a, exp in group:
                            if max(exp) >= D:
                                assert a+dot(exp, x) >= m[l]
                    positive += 1
                strict += is_strict
                counts += 1
    assert positive and strict
    print("least-cost prefix projections", counts, "positive length", positive,
          "strict successes", strict)


def presburger_periods():
    """Check gain changes by recomputing thresholds and costs separately."""
    nonpositive = added = zero = equalities = 0
    successes = [0, 0]
    choices = [((0, 0), 1), ((1, 2), 2), ((2, 2), 1),
               ((3, 0), 2), ((0, 3), 2), ((2, 1), 4)]
    for base, pair, k, A, strict in product(range(6), combinations(choices, 2),
                                            range(1, 10), range(6), [0, 1]):
        b = (F(k, k+1), F(1, 2))
        cost = 2*base+1
        changes = [dot(m, b)-a for m, a in pair]
        zero += any(d == 0 for d in changes)

        def ok(g):
            return g > A if strict else g >= A

        if max(changes) <= 0:
            nonpositive += 1
            # Vary the second threshold so the larger point can succeed.
            # Recompute the full point with seven copies of each period.
            for shift in (0, 8, 20, 24, 48, 80):
                start = (base, base+1+shift)
                full = tuple(x+7*sum(m[j] for m, a in pair)
                             for j, x in enumerate(start))
                full_cost = cost+7*sum(a for m, a in pair)
                before = dot(full, b)-full_cost
                after = dot(start, b)-cost
                assert before == after+7*sum(changes)
                if ok(before):
                    assert after >= before and ok(after)
                    successes[strict] += 1
                    equalities += before == A
        else:
            delta = max(changes)
            m, a = pair[changes.index(delta)]
            steps = (A+cost)//delta+1
            start = (base, base+1)
            full = tuple(x+steps*y for x, y in zip(start, m))
            gain = dot(full, b)-(cost+steps*a)
            assert gain == dot(start, b)-cost+steps*delta
            assert gain > A and ok(gain)
            added += 1
    # X^2 with a decreasing sequence of exponents. Weak success at
    # target one first costs q. Strict success first costs q+1.
    for q in range(1, 65):
        b = F(q+1, 2*q)
        tests = [((M+1)//2, b*M-(M+1)//2) for M in range(2*q+3)]
        assert min(cost for cost, gain in tests if gain >= 1) == q
        assert min(cost for cost, gain in tests if gain > 1) == q+1
    assert nonpositive and added and zero and all(successes) and equalities
    assert successes[0] == successes[1]+equalities
    print("nonpositive period pairs", nonpositive, "positive directions", added,
          "ties", zero, "non-DCC examples", 64)
    print("successful deletions, weak and strict", *successes,
          "weak equalities", equalities)


def sector_cost(r, alpha, beta, p, q, target):
    """Target is in 1/r units. Ignore two unused free coordinates.

    For x^p-y^q, a contact comes either from two inequalities or from
    a tied pair of smaller orders with unit cancellation.
    """
    def shift(v, b):
        return max(0, (target-v*b + v*r-1)//(v*r))
    nx, ny = shift(p, alpha), shift(q, beta)
    cost = nx+ny
    extra = []
    for i in range(nx):
        delta = p*(alpha+r*i)-q*beta
        if delta >= 0 and delta % (r*q) == 0:
            j = delta//(r*q)
            left = target-p*(alpha+r*i)
            assert 0 <= j < ny and left > 0 and left % r == 0
            # Units: the coefficient of x_n in x^p has nonzero diagonal.
            extra.append((i+j+left//r, i, j, left//r))
    if extra:
        cost = min(cost, min(extra)[0])
    return cost, nx+ny, extra


def sectors_and_determinants():
    profiles = cancellations = strict_drop = determinants = 0
    # Quotients of dimension four with two further eigenweights 1 and -1.
    # In r-scaled units p*alpha == q*beta (mod r).
    rng = Random(128)
    for r in range(2, 20):
        for p, q in product(range(1, 6), repeat=2):
            poss = [(a, b) for a, b in product(range(1, r+1), repeat=2)
                    if (p*a-q*b) % r == 0]
            alpha, beta = rng.choice(poss)
            a = (alpha, beta, 1, r-1)
            amb = sum(a)
            gamma = p*alpha % r
            for M in range(9):
                target = r*M+gamma
                c, simple, choices = sector_cost(r, alpha, beta, p, q, target)
                assert 0 <= c <= simple
                cancellations += bool(choices)
                strict_drop += c < simple
                # Independently enumerate all depth pairs including the
                # cost of exact cancellation. A tie fixes one coefficient
                # per subsequent order by the derivative on the unit torus.
                best = simple
                for i, j in product(range(simple+1), repeat=2):
                    v, w = p*(alpha+r*i), q*(beta+r*j)
                    if min(v, w) >= target:
                        best = min(best, i+j)
                    elif v == w:
                        best = min(best, i+j+(target-v)//r)
                assert best == c
                for b in (F(0), F(1, 3), F(1)):
                    score = F(amb, r)+c-b*F(target, r)
                    for cost, i, j, add in choices:
                        base = F(amb, r)+i+j-b*F(target-add*r, r)
                        exact = F(amb, r)+cost-b*F(target, r)
                        assert exact == base+(1-b)*add and exact >= base
                        assert score <= exact
                profiles += 1
            for v in product(range(3), repeat=3):
                # Monomial source y1=s^w1, yj=s^wj*zj, s=T*V.
                w = (a[0],)+(tuple(a[i+1]+r*v[i] for i in range(3)))
                jac_T = 1+(sum(w)-1)-amb
                assert jac_T == r*sum(v)
                n = 4
                # Jet determinant after quotienting coordinate powers.
                row = []
                for i, vi in enumerate((0,)+v):
                    for k in range(n-vi):
                        out = [0]*(4*n)
                        out[k] = w[i]
                        if i:
                            out[i*n+k] += 1
                        row.append(out)
                assert 4*n-rank(row) == jac_T//r
                determinants += 1
    assert strict_drop and cancellations
    print("binomial quotient sectors", profiles, "cancellation options",
          cancellations, "strict drops", strict_drop, "jet ranks", determinants)


def transfer_and_cutoff():
    transfers = old_terms = retained = dropped = 0
    # At index j use the cyclic weights (1,j-1,1,j-1)/j.
    # A persistent term of weight p is (xy)^p. The term x^j has old
    # weight 1 but new weight floor(j/i) and disappears from every row.
    for i, M, off in product(range(3, 17), range(2, 8), (0, 1, 2)):
        for j in (i*(M+2), i*(M+3)+1, i*(M+5)+2):
            k = j//i
            old = (1, j-1, 1, j-1)
            new = (k, j-k, k, j-k)
            assert all((b-k*a) % j == 0 for a, b in zip(old, new))
            assert abs(F(k, j)-F(1, i)) < F(1, j)
            L, L2 = M*j+off, M*j+off*k
            stable = [(u+off, u, 0, 0) for u in range(1, M+2)]
            transient = [(j+off, 0, 0, 0), (off, 0, j, 0)]
            rows = defaultdict(set)
            for beta in stable+transient:
                diff1, diff2 = L-dot(old, beta), L2-dot(new, beta)
                assert diff1 % j == diff2 % j == 0
                assert (diff2 > 0) == (beta in stable and diff1 > 0)
                for p in range(1, diff1//j+1):
                    exp = dot(tuple(b-a for a, b in zip(old, new)), beta)+L-L2
                    assert exp == diff1-diff2 >= 0
                    if exp == 0:
                        assert beta in stable
                        rows[p].add((beta, diff1//j-p))
                        retained += 1
                    else:
                        assert beta in transient and diff2 <= 0
                        dropped += 1
                    old_terms += 1
            target = defaultdict(set)
            for beta in stable+transient:
                deficit = (L2-dot(new, beta))//j
                for p in range(1, deficit+1):
                    target[p].add((beta, deficit-p))
            assert rows == target
            transfers += 1
    signs = endpoints = 0
    for D, b in product(range(1, 15), [F(1, 4), F(2, 3), F(1), F(5, 3)]):
        N = D//b+1
        for val, m in product(range(N+4), range(1, 5)):
            trunc = min(val, N*m)
            assert (val*b > D) == (trunc*b > D)
            if val*b <= D:
                assert val == trunc
            if (N-1)*b == D and val > N-1 and m == 1:
                assert min(val, (N-1)*m)*b == D < val*b
                endpoints += 1
            signs += 1
    assert dropped and retained and endpoints
    print("sector transfers", transfers, "row terms", old_terms, "kept",
          retained, "removed", dropped, "cutoffs", signs, "strict endpoints", endpoints)


def toric_cartier_example():
    """Compute the two linear interpolations on the square cone."""
    rays = ((0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
    boundary = (1, 0, 0, 0)
    target = (1, 1, 2)

    def determinant(a, b, c):
        return (a[0]*(b[1]*c[2]-b[2]*c[1])
                - a[1]*(b[0]*c[2]-b[2]*c[0])
                + a[2]*(b[0]*c[1]-b[1]*c[0]))

    assert all(dot(r, (0, 0, 1)) == 1 for r in rays)
    assert boundary[0]+boundary[2] != boundary[1]+boundary[3]
    results = []
    for diagonal in ((0, 2), (1, 3)):
        values = []
        for extra in sorted(set(range(4))-set(diagonal)):
            cone = diagonal+(extra,)
            basis = [rays[i] for i in cone]
            det = determinant(*basis)
            assert abs(det) == 1
            weights = []
            for j in range(3):
                rows = basis[:]
                rows[j] = target
                weights.append(F(determinant(*rows), det))
            assert weights == [1, 1, 0] and sum(weights) == 2
            order = dot(weights, [boundary[i] for i in cone])
            values.append(sum(weights)-order)
        assert values[0] == values[1]
        results.append(values[0])
    assert results == [1, 2]
    print("toric square cone, discrepancies on the two models", *results)


def limiting_examples():
    escapes = prime_examples = sectors = monomial = 0
    for k in range(1, 81):
        # A factor of order j reduces the two remaining thresholds to k-j.
        strata = [(j+2*(k-j), j) for j in range(k+1)]
        assert min(strata) == (k, k)
        assert min(c for c, j in strata if j < k) > k
        assert strata[0][0] == 2*k
        escapes += 1
    for r in range(2, 302):
        if any(r % k == 0 for k in range(2, r)):
            continue
        # The identity uses the least positive representatives r, not 0.
        lifts = []
        for a in range(r):
            rep = [((a*u-1) % r)+1 for u in (1, -1, 1, -1)]
            assert sum(rep) == (2*r if a else 4*r)
            inertia = r//gcd(a, r)
            if sum(rep) == 2*r:
                lifts.append(inertia*2)
            sectors += 1
        assert len(lifts) == r-1 and set(lifts) == {2*r}
        prime_examples += 1
    # Multiplicity q is needed in the inequality from resolution contacts.
    for x, y, b in product(range(1, 18), range(1, 18),
                           [F(0), F(1, 2), F(1), F(5, 4)]):
        q = gcd(x, y)
        u, v = x//q, y//q
        assert gcd(u, v) == 1 and q*(u+v) == x+y
        assert q*(u+v-b*u) == x+y-b*x
        if b <= 1:
            assert x+y-b*x >= u+v-b*u >= 2-b
        monomial += 1
    print("escaping components", escapes, "prime orders", prime_examples,
          "sectors", sectors, "primitive divisors", monomial)


if __name__ == "__main__":
    projection_and_specialization()
    root_and_residue_tests()
    residue_lifting()
    resolution_weights()
    prefix_induction()
    presburger_periods()
    sectors_and_determinants()
    transfer_and_cutoff()
    limiting_examples()
    toric_cartier_example()
    print("PASS. All finite checks passed. General theorems require the arguments in the paper.")

