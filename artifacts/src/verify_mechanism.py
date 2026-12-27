"""Brute-force checks of the lead-markup lottery mechanism (src/mechanism.py).

Nothing here uses the proof's payment or revenue formulas.  For a realisation
(U, sigma) the program only asks the allocation rule "does bidder i win with
bid s?" and derives everything else:

  CHECK A (monotone, per realisation): the set of winning bids of each bidder
           is an up-set (tested on a dense bid grid plus all breakpoints).
  CHECK B (DSIC + ex-post IR, per realisation): with the threshold payment,
           truthful utility >= utility of every misreport on the grid, and
           the winner's payment <= his value, losers pay 0.
  CHECK C (feasible): exactly one winner per realisation.
  CHECK D (revenue): R(v) = E_{U,sigma}[threshold of winner] is computed by
           exact enumeration of sigma-classes and Gauss-Legendre quadrature
           in U on each smooth piece (pieces are located by bisection on the
           rule itself), and compared with
               mean(v) - eps_N * (1 - mean(v)),  eps_N = exp(-Lambda_N)/(N-1).
  CHECK E (tight): on the profile (1, y, ..., y) the loss ratio equals eps_N.
  CHECK F (ruler test): the same revenue check must FAIL for a degraded
           mechanism (plain second-price auction) at the same eps_N.

Run:  python3 src/verify_mechanism.py            (about 1-2 minutes)
"""
import itertools
import math
import random
import sys

import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import mechanism as M  # noqa: E402

GL_X, GL_W = np.polynomial.legendre.leggauss(24)


def threshold(i, v, U, sigma, iters=60):
    """Infimum of winning bids of bidder i (bisection on the rule).
    Assumes monotonicity (checked separately in CHECK A).  Returns None if
    i does not win even with bid 1."""
    if not M.wins(i, 1.0, v, U, sigma):
        return None
    if M.wins(i, 0.0, v, U, sigma):
        return 0.0
    lo, hi = 0.0, 1.0  # lo loses, hi wins
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if M.wins(i, mid, v, U, sigma):
            hi = mid
        else:
            lo = mid
    return hi


def revenue_at(v, U, sigma):
    i = M.winner(v, U, sigma)
    t = threshold(i, v, U, sigma)
    return t


def breakpoints_U(v, N):
    """Points of (0,1] where the outcome can change with U: the interval ends
    k/N and, inside each interval with m >= 3, the single U at which the lead
    event switches (found by bisection on the rule, zeta is increasing)."""
    pts = [0.0, 2.0 / N] + [k / N for k in range(3, N + 1)]
    o = M.order(v)
    a, b = v[o[0]], v[o[1]]
    extra = []
    for m in range(3, N + 1):
        lo, hi = (m - 1) / N, m / N
        ev = lambda U: a - b >= M.zeta(N, U) * (1.0 - b)
        e_lo = ev(lo + 1e-13)
        e_hi = ev(hi)
        if e_lo and not e_hi:
            x, y = lo + 1e-13, hi
            for _ in range(70):
                mid = 0.5 * (x + y)
                if ev(mid):
                    x = mid
                else:
                    y = mid
            extra.append(0.5 * (x + y))
    return sorted(set(pts + extra))


def expected_revenue(v):
    """R(v) = E_{U,sigma}[winner's threshold].

    sigma only matters through who has the highest priority among the top
    m-1 ranked bidders; that bidder is uniform on those m-1.  We therefore
    enumerate, for each U-node, the m-1 choices of the favoured bidder
    (a sigma that puts him first), each with weight 1/(m-1)."""
    N = len(v)
    o = M.order(v)
    pts = breakpoints_U(v, N)
    total = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        if hi - lo < 1e-14:
            continue
        half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
        for x, wgt in zip(GL_X, GL_W):
            U = mid + half * x
            m = M.m_of_U(N, U)
            if m == 2:
                sig = list(range(N))
                total += wgt * half * revenue_at(v, U, sig)
            else:
                acc = 0.0
                for fav in o[: m - 1]:
                    sig = [1] * N
                    sig[fav] = 0
                    # the remaining order is irrelevant for who wins, but it
                    # matters for thresholds only through "fav has priority
                    # over the other top-ranked bidders", which holds.
                    acc += revenue_at(v, U, sig)
                total += wgt * half * acc / (m - 1)
    return total


def expected_revenue_full_sigma(v, nU=40, seed=0):
    """Independent cross-check of expected_revenue: Monte Carlo free
    enumeration over ALL N! priority orders (small N only), midpoint rule in
    U on each smooth piece."""
    N = len(v)
    pts = breakpoints_U(v, N)
    perms = list(itertools.permutations(range(N)))
    total = 0.0
    for lo, hi in zip(pts[:-1], pts[1:]):
        if hi - lo < 1e-14:
            continue
        half, mid = 0.5 * (hi - lo), 0.5 * (hi + lo)
        for x, wgt in zip(GL_X, GL_W):
            U = mid + half * x
            acc = 0.0
            for p in perms:
                acc += revenue_at(v, U, list(p))
            total += wgt * half * acc / len(perms)
    return total


def random_profile(N, rng):
    kind = rng.random()
    if kind < 0.2:
        return [rng.random() for _ in range(N)]
    if kind < 0.4:  # log-uniform scales
        return [math.exp(-rng.random() * (N + 2)) for _ in range(N)]
    if kind < 0.55:  # one leader over a flat crowd
        y = rng.random()
        x = y + (1 - y) * math.exp(-rng.random() * (N + 2))
        vv = [x] + [y] * (N - 1)
        rng.shuffle(vv)
        return vv
    if kind < 0.7:  # leader exactly 1, flat crowd
        y = rng.random()
        vv = [1.0] + [y] * (N - 1)
        rng.shuffle(vv)
        return vv
    if kind < 0.85:  # few distinct values, many ties
        vals = [rng.choice([0.0, 0.25, 0.5, 1.0, rng.random()]) for _ in range(3)]
        return [rng.choice(vals) for _ in range(N)]
    # leader with a lead close to the smallest lead threshold
    y = rng.random()
    z = math.exp(-M.Lambda(N)) * (1 - y) * math.exp(rng.uniform(-1.5, 1.5))
    x = min(1.0, y + z)
    vv = [x] + [y * rng.random() ** 0.3 for _ in range(N - 1)]
    vv[1] = y
    rng.shuffle(vv)
    return vv


def check_realisation_properties(N, rng, n_profiles, n_real, grid):
    """CHECKS A, B, C on random profiles and realisations."""
    worst_gain = 0.0
    n_cases = 0
    for _ in range(n_profiles):
        v = random_profile(N, rng)
        for _ in range(n_real):
            U = rng.random() or 1.0
            sigma = list(range(N))
            rng.shuffle(sigma)
            # C: exactly one winner (winner() returns one index by construction;
            # confirm consistency with wins()).
            win = M.winner(v, U, sigma)
            assert sum(M.wins(i, v[i], v, U, sigma) for i in range(N)) == 1
            for i in range(N):
                others = [v[j] for j in range(N) if j != i]
                bids = sorted(set(grid + others + [v[i]] +
                                  [min(1.0, x + d) for x in others for d in (1e-9, -1e-9) if 0 <= x + d]))
                pattern = [M.wins(i, s, v, U, sigma) for s in bids]
                # A: once winning, always winning for higher bids.
                first = pattern.index(True) if True in pattern else None
                if first is not None:
                    assert all(pattern[first:]), ("not monotone", N, v, U, sigma, i)
                t = threshold(i, v, U, sigma)
                # B: truthful utility vs every misreport on the grid.
                def util(bid):
                    if M.wins(i, bid, v, U, sigma):
                        return v[i] - t
                    return 0.0
                u_true = util(v[i])
                assert u_true >= -1e-9, ("IR violated", N, v, U, sigma, i, u_true)
                for s in bids:
                    gain = util(s) - u_true
                    worst_gain = max(worst_gain, gain)
                    assert gain <= 1e-9, ("DSIC violated", N, v, U, sigma, i, s, gain)
                if i == win:
                    assert t is not None and t <= v[i] + 1e-9
                n_cases += 1
    return n_cases, worst_gain


def loss_ratio(v, R):
    mean = sum(v) / len(v)
    if 1 - mean < 1e-12:
        return 0.0 if abs(R - mean) < 1e-9 else float("inf")
    return (mean - R) / (1 - mean)


def spa_revenue(v):
    return sorted(v)[-2]


def main():
    rng = random.Random(20261215)
    ok = True
    print("N  Lambda_N   eps_N=exp(-Lambda_N)/(N-1)   e^N*eps_N")
    for N in range(2, 13):
        print(f"{N:2d} {M.Lambda(N):9.5f}  {M.eps_bound(N):.6e}   {math.exp(N) * M.eps_bound(N):.4f}")
    print()

    grid = [k / 40 for k in range(41)]
    for N in (3, 4, 5, 6):
        n_cases, worst = check_realisation_properties(
            N, rng, n_profiles=60, n_real=12, grid=grid)
        print(f"CHECK A/B/C N={N}: {n_cases} (profile, realisation, bidder) cases; "
              f"monotone, one winner, IR ok; largest misreport gain {worst:.2e}")

    print()
    for N, n_prof in ((3, 400), (4, 300), (5, 200), (6, 120), (8, 60)):
        eps = M.eps_bound(N)
        worst_ratio = -1e9
        worst_v = None
        min_slack = 1e9
        for _ in range(n_prof):
            v = random_profile(N, rng)
            R = expected_revenue(v)
            mean = sum(v) / N
            slack = R - (mean - eps * (1 - mean))
            min_slack = min(min_slack, slack)
            r = loss_ratio(v, R)
            if r > worst_ratio:
                worst_ratio, worst_v = r, v
        passed = min_slack >= -1e-9
        ok &= passed
        print(f"CHECK D N={N}: {n_prof} profiles; min slack R - (mean - eps(1-mean)) = {min_slack:.3e}; "
              f"largest loss ratio {worst_ratio:.6e} vs eps_N {eps:.6e}  -> {'PASS' if passed else 'FAIL'}")

    print()
    for N in (3, 4, 5, 6, 8):
        eps = M.eps_bound(N)
        worst = 0.0
        for y in (0.0, 0.3, 0.9, 0.999):
            v = [1.0] + [y] * (N - 1)
            R = expected_revenue(v)
            worst = max(worst, abs(loss_ratio(v, R) - eps))
        passed = worst < 1e-9
        ok &= passed
        print(f"CHECK E N={N}: loss ratio on (1,y,...,y) equals eps_N to {worst:.1e} -> {'PASS' if passed else 'FAIL'}")

    print()
    for N in (3, 4):
        worst = 0.0
        for _ in range(12):
            v = random_profile(N, rng)
            worst = max(worst, abs(expected_revenue(v) - expected_revenue_full_sigma(v)))
        passed = worst < 1e-9
        ok &= passed
        print(f"CROSS-CHECK N={N}: favoured-bidder enumeration vs all N! priority orders, max diff {worst:.1e} -> {'PASS' if passed else 'FAIL'}")

    print()
    for N in (3, 5, 8):
        eps = M.eps_bound(N)
        v = [1.0] + [0.5] * (N - 1)
        mean = sum(v) / N
        slack = spa_revenue(v) - (mean - eps * (1 - mean))
        degraded_fails = slack < -1e-9
        ok &= degraded_fails
        print(f"CHECK F N={N}: degraded mechanism (second-price) slack {slack:.3e} "
              f"-> ruler {'rejects it (as it must)' if degraded_fails else 'WRONGLY ACCEPTS'}")

    print()
    print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
