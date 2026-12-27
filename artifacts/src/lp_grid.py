"""Grid linear program: a falsification test for the two proved bounds.

EVIDENCE ONLY.  Nothing in proof.md depends on this program.

For a finite value grid G (containing 0 and 1) and N bidders the program
solves exactly

    eps_G(N) = min eps  s.t.  q_i(v) >= 0, sum_i q_i(v) <= 1,
               q_i nondecreasing in v_i,
               sum_i t_i(v) >= mean(v) - eps (1 - mean(v))   for all v in G^N,

with the revenue-maximal payments of a DSIC, ex-post IR mechanism on the
type space G:  t_i(v) = v_i q_i(v) - sum_{g < v_i} (g^+ - g) q_i(g, v_-i)
(g^+ = next grid point).  Restricting any DSIC, ex-post IR mechanism on
[0,1]^N to G^N (after symmetrising it, proof.md Lemma 2) gives a feasible
point, so
        eps_G(N) <= eps*_N          for every grid G.
Hence, up to solver tolerance, the proved upper bound requires
        eps_G(N) <= exp(-Lambda_N)/(N-1)   for every grid,
and a single grid violating it would refute the mechanism's proof.
The lower bound is not implied by a grid value; it is printed for
comparison.

Run:  python3 src/lp_grid.py        (about 2-4 minutes)
"""
import itertools
import math
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import mechanism as M  # noqa: E402


def solve(N, grid):
    g = sorted(grid)
    K = len(g)
    profiles = list(itertools.product(range(K), repeat=N))
    pidx = {p: n for n, p in enumerate(profiles)}
    P = len(profiles)
    nvar = N * P + 1
    EPS = N * P

    def var(i, p):
        return i * P + pidx[p]

    rows, cols, vals, rhs = [], [], [], []
    r = 0
    for p in profiles:  # feasibility
        for i in range(N):
            rows.append(r); cols.append(var(i, p)); vals.append(1.0)
        rhs.append(1.0); r += 1
    for p in profiles:  # monotonicity: q(k) - q(k+1) <= 0
        for i in range(N):
            if p[i] + 1 < K:
                p2 = p[:i] + (p[i] + 1,) + p[i + 1:]
                rows += [r, r]; cols += [var(i, p), var(i, p2)]; vals += [1.0, -1.0]
                rhs.append(0.0); r += 1
    for p in profiles:  # revenue:  -sum t_i - eps (1-mean) <= -mean
        mean = sum(g[k] for k in p) / N
        for i in range(N):
            k = p[i]
            if g[k] != 0.0:
                rows.append(r); cols.append(var(i, p)); vals.append(-g[k])
            for j in range(k):
                pj = p[:i] + (j,) + p[i + 1:]
                rows.append(r); cols.append(var(i, pj)); vals.append(g[j + 1] - g[j])
        rows.append(r); cols.append(EPS); vals.append(-(1.0 - mean))
        rhs.append(-mean); r += 1
    A = coo_matrix((vals, (rows, cols)), shape=(r, nvar)).tocsr()
    cost = np.zeros(nvar); cost[EPS] = 1.0
    bounds = [(0.0, 1.0)] * (N * P) + [(0.0, None)]
    res = linprog(cost, A_ub=A, b_ub=np.array(rhs), bounds=bounds, method="highs")
    if res.status != 0:
        raise RuntimeError(res.message)
    return res.fun


def geometric_grid(points, depth):
    """0, and `points` values e^{-depth}, ..., 1 equally spaced in log."""
    return [0.0] + [math.exp(-depth * (1 - j / (points - 1))) for j in range(points)]


def mixed_grid(points, depth):
    """Geometric grid plus its mirror image near 1 (values 1 - e^{-t})."""
    base = geometric_grid(points, depth)
    mirror = [1.0 - x for x in base if 0.0 < x < 0.5]
    return sorted(set(base + mirror))


def lower_bound(N):
    return math.exp(-N) / (1 - (N + 1) * math.exp(-N))


def main():
    cases = [
        (2, "geometric, 30 points, depth 4", geometric_grid(30, 4.0)),
        (2, "mixed, 16+ points, depth 4", mixed_grid(16, 4.0)),
        (3, "geometric, 12 points, depth 5", geometric_grid(12, 5.0)),
        (3, "mixed, 8+ points, depth 5", mixed_grid(8, 5.0)),
        (4, "geometric, 8 points, depth 6", geometric_grid(8, 6.0)),
        (5, "geometric, 5 points, depth 6", geometric_grid(5, 6.0)),
    ]
    ok = True
    print("N  grid                               |G|   eps_G(N)     proved lower   proved upper   eps_G <= upper?")
    for N, name, grid in cases:
        val = solve(N, grid)
        up = M.eps_bound(N)
        lo = lower_bound(N)
        good = val <= up + 1e-7
        ok &= good
        print(f"{N}  {name:34s} {len(grid):3d}   {val:.6f}     {lo:.6f}       {up:.6f}       {'yes' if good else 'NO'}")
        sys.stdout.flush()
    print()
    print("GRID LP CONSISTENT WITH UPPER BOUND" if ok else "GRID LP REFUTES UPPER BOUND")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
