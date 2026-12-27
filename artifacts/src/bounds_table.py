"""Table of the proved bounds of Theorem 1 (proof.md).

closed_N = e^{-N}/(1-(N+1)e^{-N})                              (Theorem L2 (a))
sharp_N  = max over a log-grid of x of Phi_N(x),
           Phi_N(x) = (x(1+ln(1/x)) - 1 + (1-x)^N)/(1 - x(1+ln(1/x)))
           (every Phi_N(x) is a proved lower bound; the grid maximum is
            therefore a proved lower bound, slightly below l_N = sup_x Phi_N)
upper_N  = exp(-Lambda_N)/(N-1), Lambda_N = N-1-H_{N-1}         (Theorem 8)

Run: python3 src/bounds_table.py
"""
import math
import sys

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import mechanism as M  # noqa: E402


def closed(N):
    return math.exp(-N) / (1 - (N + 1) * math.exp(-N))


def phi(N, x):
    ev = x * (1 - math.log(x))
    # 1 - (1-x)^N computed stably for tiny x
    sold = -math.expm1(N * math.log1p(-x))
    return (ev - sold) / (1 - ev)


def sharp(N):
    best, arg = phi(N, math.exp(-N)), math.exp(-N)  # always try x = e^-N
    steps = 200000
    for k in range(1, steps):
        x = math.exp(-(N + 8.0) * k / steps)  # log-grid on (e^-(N+8), 1)
        v = phi(N, x)
        if v > best:
            best, arg = v, x
    return best, arg


print(" N   closed form    sharper bound  at x          x*e^N    upper bound    upper/sharper  N-ln(1/upper)")
for N in list(range(2, 13)) + [15, 20, 30, 50, 100]:
    lo, up = closed(N), M.eps_bound(N)
    sh, x = sharp(N)
    assert lo * (1 - 1e-9) <= sh <= up * (1 + 1e-9), (N, lo, sh, up)
    print(f"{N:3d}  {lo:.6e}   {sh:.6e}   {x:.6e}  {x * math.exp(N):7.4f}  {up:.6e}   {up / sh:8.4f}      {N + math.log(up):7.4f}")
print()
print("N = 2: Phi_2(x) -> 1 as x -> 1:", ", ".join(f"Phi_2({x}) = {phi(2, x):.6f}" for x in (0.9, 0.99, 0.999, 0.9999)))
print("limit of upper/closed form: e^(1+gamma) =", math.exp(1 + 0.5772156649015329))
