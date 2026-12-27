---
kind: sources
---

# Citation and quotation check

The manuscript paraphrases the literature. The short excerpts below identify the passages checked on 2026-12-15. Bibliography numbers are those in the compiled paper.

| Citation | Fetched source and passage | What it supports in the paper |
|---|---|---|
| [1] Bachrach and Talgam-Cohen, *Distributional Robustness: From Pricing to Auctions*, arXiv:2205.09008v2, 20 May 2022 | Theorem 3.2 (PDF p. 12), Theorem 4.1 (p. 18), Open Question 1 (p. 29). The question asks for the “max-min optimal auction given parametric distributional knowledge” for at least three bidders. [PDF, p. 29](https://arxiv.org/pdf/2205.09008v2.pdf#page=29) | The bidders are i.i.d. with common mean and upper bound known. The two-bidder mechanism is optimal in the full class. The many-bidder reserve solves the auction problem restricted to randomized reserves. The stated open problem has this paper's information assumptions. |
| [2] Bei, Gravin, Lu and Tang, *Correlation-Robust Analysis of Single Item Auction*, SODA 2019, 193–208 | Theorem 3.2 (author PDF p. 9) says the descending sequential posted-price mechanism “has optimal worst-case revenue” with identical marginals and support size at most the number of bidders. Its proof identifies the diagonal worst case and payment equal to the common draw. [Author PDF, p. 9](https://personal.ntu.edu.sg/xhbei/papers/correlation_robust.pdf#page=9) · [Publisher](https://doi.org/10.1137/1.9781611975482.13) | A restricted-support case can attain the whole mean. It does not settle loss uniformly over all Borel marginals. |
| [3] He and Li, *Correlation-robust auction design*, JET 200 (2022), 105403 | Theorem 1 in the December 2021 author copy gives asymptotic optimality of the unreserved second-price auction. The full November 2020 version states the positive-density model on p. 8 and gives the quantified fastest-rate definition and Proposition 4 in Appendix C, p. 49 (“with the fastest rate of convergence”). [2021 author copy](https://jiangtaoli.weebly.com/uploads/6/4/8/1/6481232/correlation.pdf) · [2020 full version, p. 49](https://jiangtaoli.weebly.com/uploads/6/4/8/1/6481232/correlation_full.pdf#page=49) · [Journal record](https://doi.org/10.1016/j.jet.2021.105403) | Large-market optimality and the standard-class rate comparison under the source's assumptions. Zhang explicitly credits the 2020 version in footnote 27. The exact finite-N normalized coefficient is proved in the accepted record. |
| [4] Myerson, *Optimal Auction Design*, Mathematics of Operations Research 6(1), 58–73 (1981) | Lemmas 2 and 3, printed pp. 63–65, give monotonicity, the envelope identity for interim utility and the virtual-surplus objective. [Scan, PDF p. 7](https://www.cs.princeton.edu/courses/archive/spring09/cos444/papers/myerson81.pdf#page=7) · [Publisher](https://doi.org/10.1287/moor.6.1.58) | Attribution of the payment/virtual-surplus argument. Section 4 derives its ex-post form and handles the atom at one explicitly. |
| [5] Wanchang Zhang, *Correlation-Robust Optimal Auctions*, arXiv:2105.04697v2, 9 May 2022 | Theorem 1 and its robust regularity assumptions on p. 13, Theorem 2 and conditions (I) on p. 18, Remark 5 and footnote 27 on p. 19, conclusion on p. 24. The conclusion asks for unrestricted maxmin mechanisms “for general number of bidders”. [Two bidders](https://arxiv.org/pdf/2105.04697v2.pdf#page=13) · [Standard class](https://arxiv.org/pdf/2105.04697v2.pdf#page=18) · [Rate and its attribution](https://arxiv.org/pdf/2105.04697v2.pdf#page=19) · [Open problem](https://arxiv.org/pdf/2105.04697v2.pdf#page=24) | The uniform reserve maximizes the guarantee across all dominant-strategy mechanisms under the two-bidder hypotheses. The scaled beta reserve maximizes it within the standard class under the N-bidder hypotheses. Remark 5 gives an additive O(1/N) rate even without the optimality conditions. Its footnote credits He and Li for fastest standard-class convergence. |

The January 31, 2026 draft linked by Zhang still poses the unrestricted question on p. 24. The manuscript uses the theorem numbers of arXiv v2. [Author's research page](https://sites.google.com/view/wanchangzhang) · [Author draft](https://drive.google.com/file/d/10BN_Lmn7zr7KEwtyoegtHWZgmbDLO96h/view)

## PDF fingerprints

| PDF | SHA-256 of fetched bytes |
|---|---|
| Bachrach and Talgam-Cohen v2 | `f3cdd2c303febb27ef518cc1915c621d596ae294ca769157c9ef82675d417a97` |
| Bei et al., author copy | `0ae67a14f105c7c1b09645756ca567d6af4d74b944f24311e5a13bb8ae4f8a9c` |
| He and Li, 2021 / 2020 | `e002c6e6a9578a64bce4d48dc08d5bae42b0f1e39640f7a06ae6530752fbcb1c` / `7ee4c58a30170ed09c9c2d50aa48d34c7fdb0deb8a5782cfe8034a1a59c9975d` |
| Myerson, Princeton scan | `0d38733de07c0d34745011da08cf54725f58009db08d9fc4ca1e3b272041544a` |
| Zhang v2 / January 2026 | `bfbf2ac13b226911fd85d2fdb74f1919b013c8b5fba9fb73ee48d99cd65e0bdb` / `76c17abdea4aeb00ba85b75c3d6e66c8de09bf67fa55d53ad081c75947f5ce56` |

## Research record

The numerical supplement contains the programs, their outputs and a refinement table for a specified profile.
