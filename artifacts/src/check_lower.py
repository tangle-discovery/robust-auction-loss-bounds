"""Executable test of the key step of the lower bound (proof.md, Section 3,
Proposition L1).  EVIDENCE ONLY; the step is proved in proof.md.

Claim tested: against N independent bidders whose values follow the
equal-revenue law F_x (P(V >= p) = min(1, x/p), atom x at 1), NO
dominant-strategy, ex-post IR mechanism earns more than 1 - (1-x)^N  (<= N*x).

Test: on a geometric value grid {0} + {x*r^k} (top point 1) with
P(V >= x r^k) = r^{-k}, the program solves the linear program

    max  E[ sum_i t_i(v) ]  over all DSIC, ex-post IR mechanisms on the grid

(anonymous mechanisms; the objective and constraints are symmetric, so this
loses nothing) and compares the optimum with 1 - (1-x)^N.  It could fail: the
same program must return MORE than the bound for a law that is not
equal-revenue (ruler test: all mass on the top point gives revenue 1).

Run: python3 src/check_lower.py
"""
import itertools
import math
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def max_revenue(N, g, prob):
    """g: sorted grid values; prob: probabilities of the grid values (iid)."""
    K = len(g)
    others = list(itertools.combinations_with_replacement(range(K), N - 1))
    oidx = {o: n for n, o in enumerate(others)}
    O = len(others)
    nvar = K * O

    def var(k, o):
        return k * O + oidx[o]

    def mult(p):  # number of orderings of the multiset p times its probability
        cnt = math.factorial(len(p))
        for k in set(p):
            cnt //= math.factorial(p.count(k))
        return cnt * math.prod(prob[k] for k in p)

    rows, cols, vals, rhs = [], [], [], []
    r = 0
    for o in others:
        for k in range(K - 1):
            rows += [r, r]; cols += [var(k, o), var(k + 1, o)]; vals += [1.0, -1.0]
            rhs.append(0.0); r += 1
    cost = np.zeros(nvar)
    for p in itertools.combinations_with_replacement(range(K), N):
        w = mult(p)
        for i in range(N):
            o = p[:i] + p[i + 1:]
            rows.append(r); cols.append(var(p[i], o)); vals.append(1.0)
        rhs.append(1.0); r += 1
        for i in range(N):  # revenue-maximal payment of bidder i at this profile
            o = p[:i] + p[i + 1:]
            k = p[i]
            cost[var(k, o)] -= w * g[k]
            for j in range(k):
                cost[var(j, o)] += w * (g[j + 1] - g[j])
    A = coo_matrix((vals, (rows, cols)), shape=(r, nvar)).tocsr()
    res = linprog(cost, A_ub=A, b_ub=np.array(rhs), bounds=[(0.0, 1.0)] * nvar, method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return -res.fun


def equal_revenue_grid(x, points):
    """Grid {0} + {x r^k, k=0..points-1} with top point 1; P(V >= x r^k) = r^-k."""
    r = (1.0 / x) ** (1.0 / (points - 1))
    g = [0.0] + [x * r ** k for k in range(points)]
    g[-1] = 1.0
    surv = [1.0] + [r ** (-k) for k in range(points)] + [0.0]
    prob = [surv[j] - surv[j + 1] for j in range(points + 1)]
    return g, prob


def main():
    ok = True
    print(" N   x          grid points   LP max revenue   1-(1-x)^N     N*x          LP <= 1-(1-x)^N ?")
    cases = [(2, math.exp(-2), 40), (3, math.exp(-3), 14), (4, math.exp(-4), 8),
             (2, 0.5, 40), (2, 0.9, 40), (3, 0.1166, 14), (4, 0.0275, 8)]
    for N, x, points in cases:
        g, prob = equal_revenue_grid(x, points)
        assert abs(sum(prob) - 1) < 1e-12
        val = max_revenue(N, g, prob)
        bound = 1 - (1 - x) ** N
        good = val <= bound + 1e-9
        ok &= good
        print(f"{N:2d}   {x:.6f}   {points + 1:5d}         {val:.8f}       {bound:.8f}    {N * x:.8f}   {'yes' if good else 'NO'}")
    # ruler test: a degenerate law (all mass at 1) must break the bound
    x = math.exp(-3)
    g, prob = equal_revenue_grid(x, 14)
    prob = [0.0] * (len(g) - 1) + [1.0]
    val = max_revenue(3, g, prob)
    bound = 1 - (1 - x) ** 3
    broke = val > bound + 1e-6
    ok &= broke
    print(f"ruler test (all mass at 1, N=3): LP max revenue {val:.6f} > 1-(1-x)^N = {bound:.6f}: "
          f"{'bound correctly fails for a non-equal-revenue law' if broke else 'TEST IS VACUOUS'}")
    print("LOWER-BOUND STEP CONFIRMED ON GRIDS" if ok else "CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
