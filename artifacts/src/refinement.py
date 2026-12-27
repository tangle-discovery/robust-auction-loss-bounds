"""Midpoint integration on the lottery interval, without splitting at the override."""
from itertools import permutations
from math import exp, fsum

from verify_mechanism import revenue_at


def main():
    y = 0.2
    delta = exp(-1 / 3)
    bids = [y + (1 - y) * delta, y, y]
    priorities = list(permutations(range(3)))
    exact = y + (1 - y) * (delta - exp(-0.5)) / 3
    second_price = revenue_at(bids, 1 / 3, priorities[0])
    print(f"analytic revenue {exact:.12f}")
    print("panels   midpoint revenue   signed error")
    for panels in [128, 256, 512, 1024]:
        def payment(j):
            u = (2 + (j + 0.5) / panels) / 3
            return fsum(revenue_at(bids, u, order) for order in priorities) / 6

        revenue = 2 * second_price / 3 + fsum(map(payment, range(panels))) / (3 * panels)
        print(f"{panels:6d}   {revenue:.12f}   {revenue - exact:+.6e}")


if __name__ == "__main__":
    main()
