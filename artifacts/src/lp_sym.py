"""Symmetric grid LP (finer grids than lp_grid.py).  EVIDENCE ONLY.

Same linear program as lp_grid.py, restricted to anonymous mechanisms
q(own value; multiset of the other values).  Symmetrising a mechanism does
not raise its loss (proof.md, Lemma 1'), so the optimal value is
the same eps_G(N) <= eps*_N, with far fewer variables.

Usage:  python3 src/lp_sym.py N kind points depth [method] [standard]
        method = highs (default) | highs-ds | highs-ipm
        standard: restrict to standard mechanisms (Proposition 3 predicts
                  values below, and approaching, 1/(N-1))
        kind in {geo, mixed, short}
        geo:   0 and `points` values e^{-depth},...,1 equally spaced in log
        mixed: geo plus its mirror image 1 - x near 1
        short: values 1 - r^j / r^(points-1), j = 0..points-1, and 1, with
               r = depth (a geometric grid of shortfalls 1 - v; includes 0)
"""
import itertools
import math
import sys
import time

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import mechanism as M  # noqa: E402
from lp_grid import geometric_grid, mixed_grid, lower_bound  # noqa: E402


METHOD = "highs"
STANDARD = False  # True: only standard mechanisms (no sale to a non-highest bidder)


def solve_sym(N, grid, return_solution=False):
    g = sorted(grid)
    K = len(g)
    others = list(itertools.combinations_with_replacement(range(K), N - 1))
    oidx = {o: n for n, o in enumerate(others)}
    O = len(others)
    nvar = K * O + 1
    EPS = K * O

    def var(k, o):
        return k * O + oidx[o]

    rows, cols, vals, rhs = [], [], [], []
    r = 0
    for o in others:  # monotone in own value
        for k in range(K - 1):
            rows += [r, r]; cols += [var(k, o), var(k + 1, o)]; vals += [1.0, -1.0]
            rhs.append(0.0); r += 1
    profiles = list(itertools.combinations_with_replacement(range(K), N))
    for p in profiles:
        mean = sum(g[k] for k in p) / N
        # feasibility
        for i in range(N):
            o = p[:i] + p[i + 1:]
            rows.append(r); cols.append(var(p[i], o)); vals.append(1.0)
        rhs.append(1.0); r += 1
        # revenue
        for i in range(N):
            o = p[:i] + p[i + 1:]
            k = p[i]
            if g[k] != 0.0:
                rows.append(r); cols.append(var(k, o)); vals.append(-g[k])
            for j in range(k):
                rows.append(r); cols.append(var(j, o)); vals.append(g[j + 1] - g[j])
        rows.append(r); cols.append(EPS); vals.append(-(1.0 - mean))
        rhs.append(-mean); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nvar)).tocsr()  # duplicates are summed
    cost = np.zeros(nvar); cost[EPS] = 1.0
    bounds = [(0.0, 1.0)] * (K * O) + [(0.0, None)]
    if STANDARD:
        for o in others:
            for k in range(max(o)):  # own value strictly below the highest other
                bounds[var(k, o)] = (0.0, 0.0)
    res = linprog(cost, A_ub=A, b_ub=np.array(rhs), bounds=bounds, method=METHOD)
    if res.status != 0:
        raise RuntimeError(res.message)
    if return_solution:
        return res.fun, res, g, others, profiles
    return res.fun


def main():
    global METHOD, STANDARD
    N = int(sys.argv[1]); kind = sys.argv[2]; points = int(sys.argv[3]); depth = float(sys.argv[4])
    if len(sys.argv) > 5:
        METHOD = sys.argv[5]
    if len(sys.argv) > 6 and sys.argv[6] == "standard":
        STANDARD = True
    if kind == "geo":
        grid = geometric_grid(points, depth)
    elif kind == "mixed":
        grid = mixed_grid(points, depth)
    else:
        r = depth
        grid = sorted(set([1.0] + [max(0.0, 1.0 - r ** j / r ** (points - 1)) for j in range(points)]))
    t0 = time.time()
    val = solve_sym(N, grid)
    if STANDARD:
        best = 1.0 / (N - 1)
        print(f"N={N} STANDARD-ONLY grid={kind} points={points} depth={depth} |G|={len(grid)} "
              f"eps_G={val:.6f} proved_value_for_standard=1/(N-1)={best:.6f} "
              f"below_it={'yes' if val <= best + 1e-7 else 'NO'} time={time.time() - t0:.1f}s")
    else:
        print(f"N={N} grid={kind} points={points} depth={depth} |G|={len(grid)} "
              f"eps_G={val:.6f} proved_lower={lower_bound(N):.6f} proved_upper={M.eps_bound(N):.6f} "
              f"consistent_with_upper={'yes' if val <= M.eps_bound(N) + 1e-7 else 'NO'} "
              f"e^N*eps_G={math.exp(N) * val:.4f} time={time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
