"""Benchmark tables for hyperclinch-lab (exact Fractions unless noted)."""
from fractions import Fraction as F
import itertools
import math

from hyperclinch.core import (
    averaged, clinch, continuous_hyperbolic_top, dist_hyperbolic_grid,
    dist_point, dist_shifted_grid, dist_triangular_grid, dist_two_point,
    dist_uniform_grid, efo, efo_two, envy_violation, top_two, welfare,
)

from functools import lru_cache
_efo = efo
efo = lru_cache(maxsize=None)(lambda values, B: _efo(values, B))

DISTS = [("point a=1", dist_point()), ("two-point .1/2", dist_two_point()),
         ("uniform[0,2]", dist_uniform_grid()),
         ("hyperbolic b=1.4", dist_hyperbolic_grid()),
         ("shifted b=0.2", dist_shifted_grid()),
         ("triangular", dist_triangular_grid())]


def census(n, vals, budgets):
    for combo in itertools.combinations_with_replacement(vals, n):
        values = tuple(reversed(combo))
        for B in budgets:
            yield values, B


def table1():
    print("== 1. n=2 top allocation vs t=B/v2 (v1 >> v2 limit) ==")
    print("t      point  hyperbolic(cont)  EFO    ratio_point ratio_hyp")
    for t in [0.1, 0.25, 0.5, 0.75, 1.0, 1.5]:
        point = min(1.0, max(0.5, t))
        hyp = continuous_hyperbolic_top(t)
        e = min(1.0, (1 + t) / 2)
        print(f"{t:<6} {point:.4f} {hyp:.4f}          {e:.4f} "
              f"{point/e:.4f}      {hyp/e:.4f}")
    ts = [i / 400 for i in range(1, 800)]
    worst = min((continuous_hyperbolic_top(t) / min(1.0, (1 + t) / 2), t)
                for t in ts)
    print(f"continuous hyperbolic worst ratio {worst[0]:.4f} at t={worst[1]}; "
          f"point worst ratio {2/3:.4f} at t=1/2")


def table2():
    print("\n== 2. alpha distributions (all E[alpha]=1 exact) ==")
    for name, d in DISTS:
        print(f"{name:<18} nodes={len(d):<3} max_alpha="
              f"{float(max(a for a, _ in d)):.4f} P(alpha>1)="
              f"{float(sum(w for a, w in d if a > 1)):.4f} "
              f"E[alpha]={sum(a * w for a, w in d)}")


def table3():
    print("\n== 3. n=2 census welfare/EFO by distribution ==")
    cases = list(census(2, [F(1), F(2), F(3), F(5), F(8), F(13)],
                        [F(1, 4), F(1, 2), F(1), F(2), F(4)]))
    base = {}
    for values, B in cases:
        ew, _, _ = efo(values, B)
        base[(values, B)] = ew
    point_ratios = {}
    for name, d in DISTS:
        ratios = []
        for values, B in cases:
            x, _ = averaged(values, B, d)
            r = welfare(values, x) / base[(values, B)]
            ratios.append(r)
            if name == "point a=1":
                point_ratios[(values, B)] = r
        better = sum(1 for (values, B), r in zip(cases, ratios)
                     if r > point_ratios[(values, B)])
        worse = sum(1 for (values, B), r in zip(cases, ratios)
                    if r < point_ratios[(values, B)])
        print(f"{name:<18} worst={float(min(ratios)):.4f} "
              f"mean={float(sum(ratios) / len(ratios)):.4f} "
              f"better_than_point={better}/{len(cases)} worse={worse}")


def table4():
    print("\n== 4. Jensen gap: E[x1(alpha)] - x1(1), n=2, by t=B/v2 ==")
    for t in [F(1, 10), F(1, 4), F(1, 2), F(3, 4), F(1), F(3, 2)]:
        row = []
        for name, d in DISTS[1:]:
            ex = sum(w * top_two(a, F(1), t) for a, w in d)
            row.append(f"{name.split()[0]}={float(ex - top_two(F(1), F(1), t)):+.4f}")
        print(f"t={float(t):<5} " + " ".join(row))


def table5():
    print("\n== 5. t-dependent optimal averaging vs fixed hyperbolic ==")
    print("mix alpha~0 (x1=1/2) with alpha=1/t (x1=1), mean 1 -> x1=(1+t)/2=EFO")
    for t in [0.25, 0.5, 0.75, 1.0]:
        print(f"t={t:<5} optimal={(1 + t) / 2:.4f} "
              f"hyperbolic={continuous_hyperbolic_top(t):.4f} "
              f"point={min(1.0, max(0.5, t)):.4f}")


def table6():
    print("\n== 6. n=3,4 census: point vs hyperbolic ==")
    for n in (3, 4):
        cases = list(census(n, [F(1), F(2), F(3), F(5), F(8)],
                            [F(1, 4), F(1, 2), F(1), F(2)]))
        for name, d in [DISTS[0], DISTS[3]]:
            ratios, maxpay, maxenvy, unsold = [], 0.0, 0.0, 0
            for values, B in cases:
                ew, _, _ = efo(values, B)
                x, pay = averaged(values, B, d)
                ratios.append(welfare(values, x) / ew)
                maxpay = max(maxpay, max(pay) / float(B))
                maxenvy = max(maxenvy, envy_violation(values, x, pay))
                unsold += sum(x) < 1
            print(f"n={n} {name:<18} worst={float(min(ratios)):.4f} "
                  f"mean={float(sum(ratios) / len(ratios)):.4f} "
                  f"maxpay/B={maxpay:.4f} max_envy_viol={maxenvy:.4f} "
                  f"unsold={unsold}/{len(cases)}")


def table7():
    print("\n== 7. top-j allocation share vs EFO allocation (n=4 census) ==")
    cases = list(census(4, [F(1), F(2), F(3), F(5), F(8)],
                        [F(1, 4), F(1, 2), F(1), F(2)]))
    for name, d in [DISTS[0], DISTS[3]]:
        for j in (1, 2, 3):
            shares = []
            for values, B in cases:
                _, ex, _ = efo(values, B)
                x, _ = averaged(values, B, d)
                if sum(ex[:j]) > 0:
                    shares.append(sum(x[:j]) / sum(ex[:j]))
            print(f"{name:<18} j={j} worst_share={float(min(shares)):.4f} "
                  f"mean_share={float(sum(shares) / len(shares)):.4f} "
                  f"(1-1/e={1 - 1 / math.e:.4f})")


def table8():
    print("\n== 8. budget headroom and mean misspecification ==")
    values, B = (F(13), F(1)), F(1, 2)
    for name, d in DISTS:
        _, pay = averaged(values, B, d)
        print(f"{name:<18} max_avg_payment/B={max(pay) / float(B):.4f}")
    d = dist_hyperbolic_grid()
    for scale in [F(9, 10), F(1), F(11, 10)]:
        scaled = [(a * scale, w) for a, w in d]
        _, pay = averaged(values, B, scaled)
        print(f"hyperbolic scaled x{float(scale)}: E[alpha]={float(scale)} "
              f"max_avg_payment/B={max(pay) / float(B):.4f}")


def table9():
    print("\n== 9. grid refinement and shift b sensitivity (t=1/2) ==")
    for k in (4, 8, 12, 24, 48):
        d = dist_hyperbolic_grid(k=k)
        ex = sum(w * top_two(a, F(1), F(1, 2)) for a, w in d)
        print(f"k={k:<3} E[x1]={float(ex):.6f} "
              f"(continuous {continuous_hyperbolic_top(0.5):.6f})")
    for b in [F(1, 5), F(1, 2), F(1), F(7, 5), F(3), F(10)]:
        d = dist_hyperbolic_grid(b=b)
        ex = sum(w * top_two(a, F(1), F(1, 2)) for a, w in d)
        ex1 = sum(w * top_two(a, F(1), F(1)) for a, w in d)
        print(f"b={float(b):<5} E[x1]@t=1/2={float(ex):.4f} "
              f"E[x1]@t=1={float(ex1):.4f} max_alpha="
              f"{float(max(a for a, _ in d)):.4f}")


if __name__ == "__main__":
    table1(); table2(); table3(); table4(); table5()
    table6(); table7(); table8(); table9()
