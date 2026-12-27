"""Cone LP: the scaling limit of the problem near the profile (1,...,1).
EVIDENCE ONLY.

Write values as v_i = 1 - D*a_i with shortfalls a_i >= 0 and let D -> 0.
Selling with total probability below 1 then costs order 1 against an allowed
loss of order D, so sum_i q_i = 1, and the first-order revenue condition is

   sum_i [ a_i q_i(a) + int_{a_i}^{inf} q_i(s, a_-i) ds ]  <=  (1+eps) mean(a).

On a finite shortfall grid 0 = g_0 < g_1 < ... (anonymous mechanisms) this is
the linear program solved here.  Its value eps_cone(N; grid) is, heuristically,
a lower bound on eps*_N (grid restriction and truncation relax the problem;
the passage D -> 0 is proved in proof.md only for N = 2).

Usage: python3 src/lp_cone.py N points ratio [method]
       grid = {0} + {ratio^j : j = 0..points-1}
       method = highs (default) | highs-ds | highs-ipm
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


METHOD = "highs"


def solve_cone(N, g, want_solution=False):
    K = len(g)
    others = list(itertools.combinations_with_replacement(range(K), N - 1))
    oidx = {o: n for n, o in enumerate(others)}
    O = len(others)
    nvar = K * O + 1
    E = K * O  # variable 1+eps

    def var(k, o):
        return k * O + oidx[o]

    ru, cu, vu, bu = [], [], [], []
    re_, ce, ve, be = [], [], [], []
    r = 0
    for o in others:  # allocation nonincreasing in own shortfall index
        for k in range(K - 1):
            ru += [r, r]; cu += [var(k + 1, o), var(k, o)]; vu += [1.0, -1.0]
            bu.append(0.0); r += 1
    profiles = list(itertools.combinations_with_replacement(range(K), N))
    e = 0
    for p in profiles:
        mean = sum(g[k] for k in p) / N
        for i in range(N):
            o = p[:i] + p[i + 1:]
            re_.append(e); ce.append(var(p[i], o)); ve.append(1.0)
        be.append(1.0); e += 1
        for i in range(N):
            o = p[:i] + p[i + 1:]
            k = p[i]
            if g[k] != 0.0:
                ru.append(r); cu.append(var(k, o)); vu.append(g[k])
            for j in range(k + 1, K):
                ru.append(r); cu.append(var(j, o)); vu.append(g[j] - g[j - 1])
        ru.append(r); cu.append(E); vu.append(-mean)
        bu.append(0.0); r += 1
    A_ub = coo_matrix((vu, (ru, cu)), shape=(r, nvar)).tocsr()
    A_eq = coo_matrix((ve, (re_, ce)), shape=(e, nvar)).tocsr()
    cost = np.zeros(nvar); cost[E] = 1.0
    bounds = [(0.0, 1.0)] * (K * O) + [(0.0, None)]
    res = linprog(cost, A_ub=A_ub, b_ub=np.array(bu), A_eq=A_eq, b_eq=np.array(be),
                  bounds=bounds, method=METHOD)
    if res.status != 0:
        raise RuntimeError(res.message)
    if want_solution:
        return res.fun - 1.0, res, others, profiles
    return res.fun - 1.0


def main():
    global METHOD
    N = int(sys.argv[1]); points = int(sys.argv[2]); ratio = float(sys.argv[3])
    if len(sys.argv) > 4:
        METHOD = sys.argv[4]  # "highs" (default), "highs-ds" or "highs-ipm"
    g = [0.0] + [ratio ** j for j in range(points)]
    t0 = time.time()
    val = solve_cone(N, g)
    print(f"N={N} cone grid: 0 and {points} points with ratio {ratio}: eps_cone={val:.6f} "
          f"mechanism eps_N={M.eps_bound(N):.6f} ratio={val / M.eps_bound(N):.4f} time={time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
