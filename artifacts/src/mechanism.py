"""The lead-markup lottery mechanism for N >= 2 bidders (proof.md, Section 3).

Everything here is the *allocation rule only*.  Payments are never written
as formulas in this file: verify_mechanism.py derives them from the rule by
the threshold-price definition, so the checks do not reuse the proof's algebra.

Randomness of the mechanism: U uniform on (0,1] and a uniformly random
priority order sigma of the bidders (sigma[i] smaller = higher priority).

Rule at a realisation (U, sigma) and a bid profile v in [0,1]^N:
  * rank bidders by value, ties broken in favour of the smaller index;
  * m = 2 if U <= 2/N, else m = ceil(N*U)  (so m in {2,...,N});
  * if m == 2: the top bidder wins;
  * if m >= 3: let a = value of rank 1, b = value of rank 2.
      - if a - b >= zeta(U) * (1 - b)  ("lead event"): the top bidder wins;
      - otherwise the bidder with the highest priority among the m-1
        top-ranked bidders wins.
  * the winner pays his threshold: the infimum of the bids with which he
    would still win, holding (U, sigma) and the other bids fixed.
"""
import math


def harmonic(n):
    return sum(1.0 / k for k in range(1, n + 1))


def c(m):
    """Fraction of the item the top bidder gains at his lead threshold."""
    return (m - 2.0) / (m - 1.0)


def Lambda(N):
    """Lambda_N = sum_{m=3}^N (m-2)/(m-1) = N - 1 - H_{N-1}."""
    return sum(c(m) for m in range(3, N + 1))


def eps_bound(N):
    """Loss proved for the mechanism: exp(-Lambda_N)/(N-1)."""
    return math.exp(-Lambda(N)) / (N - 1)


def m_of_U(N, U):
    if U <= 2.0 / N:
        return 2
    m = int(math.ceil(N * U - 1e-15))
    return min(max(m, 3), N)


def zeta(N, U):
    """Lead factor.  Defined for U in (2/N, 1]; increasing; zeta(1) = 1;
    zeta(2/N +) = exp(-Lambda_N); on ((m-1)/N, m/N] it solves
    zeta' = N * c(m) * zeta."""
    m = m_of_U(N, U)
    if m == 2:
        raise ValueError("zeta is not used for U <= 2/N")
    tail = sum(c(k) for k in range(m + 1, N + 1))
    return math.exp(-tail - N * c(m) * (m / N - U))


def order(v):
    """Indices sorted by rank (value descending, smaller index wins ties)."""
    return sorted(range(len(v)), key=lambda i: (-v[i], i))


def winner(v, U, sigma):
    """Index of the winning bidder at realisation (U, sigma)."""
    N = len(v)
    o = order(v)
    m = m_of_U(N, U)
    if m == 2:
        return o[0]
    a, b = v[o[0]], v[o[1]]
    if a - b >= zeta(N, U) * (1.0 - b):
        return o[0]
    return min(o[: m - 1], key=lambda i: sigma[i])


def wins(i, s, v, U, sigma):
    """Does bidder i win when he bids s and the others bid v_{-i}?"""
    w = list(v)
    w[i] = s
    return winner(w, U, sigma) == i
