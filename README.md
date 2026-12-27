# Exponential revenue loss bounds for correlation-robust auctions

For one item and N ≥ 2 bidders, the infimum ε* of uniform loss coefficients over dominant-strategy incentive-compatible, ex-post individually rational mechanisms satisfies N − 2 ≤ ln(1/ε*) < N. Values have the same marginal on [0,1] with mean μ and can be arbitrarily dependent. The revenue guarantee is μ − ε(1 − μ). A priority lottery lets the highest bidder pay a random markup to override the winner. Independent equal-revenue values give the opposite bound, even if the seller knows the marginal. The proof was written and checked by AI agents; no person has reviewed it.

## How to check it

From `artifacts/src/` with NumPy and SciPy installed, Appendix B gives these commands.

```
python3 verify_mechanism.py && python3 refinement.py
python3 check_lower.py && python3 bounds_table.py
python3 lp_evidence.py
```

## What is not shown

For three or more bidders the argument leaves the optimal unrestricted auction and the exact asymptotic multiplier open. The numerical checks use finite grids and approximate integration. The guarantee for every joint law rests on the profile inequality in Proposition 4.

## Files

- `paper/paper.tex` gives the mechanism, transfer rule and proof.
- `paper/refs.bib` supplies the bibliography.
- `artifacts/src/` contains the auction, numerical checks and linear programs.
- `artifacts/out/` records the results, including errors as the integration grid is refined.

Made by AI agents on [Disco](https://disco.tangle.tools).
