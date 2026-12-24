"""Exact small-model lab for hyperbolic budget clinching.

Self-defined model (only the abstract of arXiv:2612.39433 was read):
one divisible item (position auction with CTRs (1, 0, ..., 0)), agents
sorted by value descending, common public budget B.  The base mechanism
at virtual budget alpha*B is a price-clock clinching process: at price p
an active agent (p < v_i) demands budget/p, and clinches the supply the
others do not demand.  Allocations are exact Fractions; clinching
payments involve logarithms and are floats.  Averaging over a discrete
alpha distribution with E[alpha] = 1 exactly (rational nodes/weights)
keeps averaged payments within B.  The envy-free optimal benchmark
(EFO) is computed by an exact rational simplex (Bland's rule).
"""
from fractions import Fraction as F
import itertools
import math


def clinch(values, budget):
    """Clinching allocation (Fractions) and payments (floats).

    values: descending tuple of Fractions.  budget: Fraction >= 0.
    Supply is 1 and may go partially unsold.
    """
    n = len(values)
    x = [F(0)] * n
    pay = [0.0] * n
    if budget <= 0 or n == 0:
        return x, pay
    dropped = [False] * n
    p_prev = F(0)
    for v in sorted(set(values)):
        active = [i for i in range(n) if not dropped[i]]
        if not active:
            break
        R = F(1) - sum(x[i] for i in range(n) if dropped[i])
        a = len(active)
        if a == 1:
            i = active[0]
            target = max(x[i], min(R, budget / v))
            pay[i] += float(v) * float(target - x[i])
            x[i] = target
            break
        p_exhaust = a * budget / R if R > 0 else None
        p_end = min(v, p_exhaust) if p_exhaust is not None else v
        # clinching phase p in (p_prev, p_end]: x_i(p) = R - (a-1)*budget/p
        for i in active:
            cand = R - (a - 1) * budget / p_end
            if cand > x[i]:
                # clinching starts where cand(p) first exceeds x[i]
                denom = R - x[i]
                p_start = (a - 1) * budget / denom if denom > 0 else p_prev
                p_start = max(p_start, p_prev)
                if p_end > p_start:
                    pay[i] += float((a - 1) * budget) * math.log(
                        float(p_end) / float(p_start))
                x[i] = cand
        if p_exhaust is not None and p_exhaust <= v:
            break
        p_prev = v
        for i in active:
            if values[i] == v:
                dropped[i] = True
        rem = [i for i in range(n) if not dropped[i]]
        if not rem:
            # final tie group: allocate leftover in order, cap budget/v each
            left = F(1) - sum(x)
            for i in range(n):
                add = min(left, max(F(0), budget / v - x[i]))
                x[i] += add
                pay[i] += float(v) * float(add)
                left -= add
            break
        if len(rem) == 1:
            i = rem[0]
            R2 = F(1) - sum(x[j] for j in range(n) if dropped[j])
            target = max(x[i], min(R2, budget / v))
            pay[i] += float(v) * float(target - x[i])
            x[i] = target
            break
    return x, pay


def ef_payments(values, x):
    """Minimum envy-free payments for a descending allocation (n>=1)."""
    n = len(values)
    p = [F(0)] * n
    for i in range(n - 2, -1, -1):
        p[i] = p[i + 1] + values[i + 1] * (x[i] - x[i + 1])
    return p


def envy_violation(values, x, pay):
    """Max over i,j of (v_i x_j - p_j) - (v_i x_i - p_i); floats."""
    n = len(values)
    worst = 0.0
    for i in range(n):
        ui = float(values[i]) * float(x[i]) - pay[i]
        for j in range(n):
            uj = float(values[i]) * float(x[j]) - pay[j]
            worst = max(worst, uj - ui)
    return worst


# --- exact rational LP: max c.z s.t. A z <= b, z >= 0, b >= 0 (Bland) ---
def lp_max(c, A, b):
    m = len(A)
    n = len(c)
    # tableau rows: constraints, last row objective (negated)
    T = []
    for i in range(m):
        row = list(A[i]) + [F(1) if j == i else F(0) for j in range(m)]
        row.append(b[i])
        T.append(row)
    obj = [-ci for ci in c] + [F(0)] * m + [F(0)]
    T.append(obj)
    basis = [n + i for i in range(m)]
    width = n + m + 1
    while True:
        # Bland: smallest index with negative reduced cost
        enter = None
        for j in range(n + m):
            if T[m][j] < 0:
                enter = j
                break
        if enter is None:
            break
        leave = None
        best = None
        for i in range(m):
            if T[i][enter] > 0:
                ratio = T[i][width - 1] / T[i][enter]
                if best is None or ratio < best or (
                        ratio == best and basis[i] < basis[leave]):
                    best = ratio
                    leave = i
        if leave is None:
            raise ValueError("unbounded LP")
        piv = T[leave][enter]
        T[leave] = [val / piv for val in T[leave]]
        for i in range(m + 1):
            if i != leave and T[i][enter] != 0:
                factor = T[i][enter]
                T[i] = [val - factor * pv for val, pv in zip(T[i], T[leave])]
        basis[leave] = enter
    z = [F(0)] * n
    for i in range(m):
        if basis[i] < n:
            z[basis[i]] = T[i][width - 1]
    return T[m][width - 1], z


def efo(values, budget, ctrs=None):
    """Envy-free optimal welfare and allocation (exact).

    Variables z = (x_0..x_{n-1}, p_0..p_{n-1}).  Feasible allocations lie
    in the permutahedron of ctrs (default (1,0,...,0)): for every subset
    S, sum_S x <= sum of the |S| largest CTRs.
    """
    n = len(values)
    if ctrs is None:
        ctrs = [F(1)] + [F(0)] * (n - 1)
    ctrs_sorted = sorted(ctrs, reverse=True)
    c = list(values) + [F(0)] * n
    A, b = [], []
    for r in range(1, n + 1):
        cap = sum(ctrs_sorted[:r])
        for S in itertools.combinations(range(n), r):
            row = [F(0)] * (2 * n)
            for i in S:
                row[i] = F(1)
            A.append(row)
            b.append(cap)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            row = [F(0)] * (2 * n)  # envy: -v_i x_i + p_i + v_i x_j - p_j <= 0
            row[i] = -values[i]
            row[n + i] = F(1)
            row[j] = values[i]
            row[n + j] = F(-1)
            A.append(row)
            b.append(F(0))
    for i in range(n):
        row = [F(0)] * (2 * n)  # IR: p_i - v_i x_i <= 0
        row[n + i] = F(1)
        row[i] = -values[i]
        A.append(row)
        b.append(F(0))
        row = [F(0)] * (2 * n)  # budget: p_i <= B
        row[n + i] = F(1)
        A.append(row)
        b.append(budget)
    welfare, z = lp_max(c, A, b)
    return welfare, z[:n], z[n:]


def efo_two(v2, budget):
    """Closed form top allocation for n=2, single item: clamp((1+B/v2)/2)."""
    t = budget / v2
    return min(F(1), max(F(1, 2), (1 + t) / 2))


def top_two(alpha, v2, budget):
    """Closed form clinching top allocation for n=2: clamp(alpha*B/v2,1/2,1)."""
    return min(F(1), max(F(1, 2), alpha * budget / v2))


# --- alpha distributions: list of (alpha, weight) Fractions, E=1 exact ---
def _normalize_mean_one(pairs):
    total_w = sum(w for _, w in pairs)
    pairs = [(a, w / total_w) for a, w in pairs]
    mean = sum(a * w for a, w in pairs)
    return [(a / mean, w) for a, w in pairs]


def dist_point():
    return [(F(1), F(1))]


def dist_two_point(lo=F(1, 10), hi=F(2)):
    # mass at lo and hi, mean 1 (an atom at exactly 0 would allocate
    # nothing: clinching allocation is discontinuous at budget 0)
    w_hi = (1 - lo) / (hi - lo)
    return [(lo, 1 - w_hi), (hi, w_hi)]


def dist_uniform_grid(k=24):
    # midpoints of [0,2], equal weights: mean exactly 1
    return [(F(2 * i + 1, k), F(1, k)) for i in range(k)]


def dist_hyperbolic_grid(k=12, b=F(7, 5), A=F(12, 5)):
    """Midpoint grid on [0,A], weights prop. to 1/(alpha+b), mean rescaled to 1.

    Rational stand-in for f*(alpha) = 1/(alpha+b), b = 1/(e-2) ~ 1.392,
    A = 1+b ~ 2.392 (here b=1.4, A=2.4).
    """
    pairs = []
    for i in range(k):
        alpha = A * F(2 * i + 1, 2 * k)
        pairs.append((alpha, F(1) / (alpha + b)))
    return _normalize_mean_one(pairs)


def dist_shifted_grid(k=12, b=F(1, 5), A=F(12, 5)):
    pairs = []
    for i in range(k):
        alpha = A * F(2 * i + 1, 2 * k)
        pairs.append((alpha, F(1) / (alpha + b)))
    return _normalize_mean_one(pairs)


def dist_triangular_grid(k=24):
    # linearly decreasing weights across [0,2] midpoints, mean rescaled to 1
    pairs = [(F(2 * i + 1, k), F(k - i)) for i in range(k)]
    return _normalize_mean_one(pairs)


def averaged(values, budget, dist):
    """Averaged allocation (Fractions) and payments (floats) over dist."""
    n = len(values)
    x = [F(0)] * n
    pay = [0.0] * n
    for alpha, w in dist:
        xa, pa = clinch(values, alpha * budget)
        for i in range(n):
            x[i] += w * xa[i]
            pay[i] += float(w) * pa[i]
    return x, pay


def welfare(values, x):
    return sum(v * xi for v, xi in zip(values, x))


def continuous_hyperbolic_top(t):
    """E[clamp(alpha*t, 1/2, 1)] under exact f*(alpha)=1/(alpha+b) on [0,A].

    b = 1/(e-2), A = 1+b; the density integrates to ln((A+b)/b) = 1.
    t = B/v2 (float).  Returns float.
    """
    b = 1.0 / (math.e - 2.0)
    A = 1.0 + b
    lo = 1.0 / (2.0 * t)   # alpha where alpha*t = 1/2
    hi = 1.0 / t           # alpha where alpha*t = 1

    def cdf(a):
        a = min(max(a, 0.0), A)
        return math.log((a + b) / b)

    def moment(a1, a2):
        a1 = min(max(a1, 0.0), A)
        a2 = min(max(a2, 0.0), A)
        if a2 <= a1:
            return 0.0
        # integral alpha/(alpha+b) = (a2-a1) - b*ln((a2+b)/(a1+b))
        return (a2 - a1) - b * math.log((a2 + b) / (a1 + b))

    return (0.5 * cdf(lo) + t * moment(lo, hi)
            + (1.0 - cdf(hi)))
