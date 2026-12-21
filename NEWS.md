# OverTools 0.2.0

* `WOS()` and `WalkOv()` accept a correlation matrix of the items as `X`,
  together with the sample size (`n`), instead of the item responses.

# OverTools 0.1.0

* Initial CRAN submission.
* `Qorm()` computes the Overlap-Reward Modularity.
* `WOS()` implements the Walktrap-Guided Overlap Search.
* `WalkOv()` implements the Walktrap with overlapping symptoms algorithm.
* `plotOverlap()` plots networks with overlapping communities. By default,
  the nodes are placed with the force model for clustered graphs of Eades and
  Huang (2000) (`layout = "clustered"`; `internal`, `virtual`), or with the
  spring layout (`layout = "spring"`), and colours can be matched to another
  community assignment (`reference`).
