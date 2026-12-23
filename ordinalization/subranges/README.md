# Scoring every contiguous subrange

[Project overview](../../README.md) · [Proofs](THEORY.md) · [Audit and priority](AUDIT.md) · [Tests](check.py) · [June 2019 posts](../history/june-2019/)

On a finite ordered scale, score the forecast probability of each contiguous block against whether the observation falls inside it. Uniform weighting has a surprising limit. The fraction of blocks touching an outer boundary vanishes. On a closed interval, the limiting score sees all distributional differences except moving mass between the two endpoints.

| Question | Answer |
| --- | --- |
| When is the limit strictly proper for every law? | Every nonempty finite union of half-open cut intervals must have positive weight crossing to its complement, including the exterior vertex. |
| How can strictness fail? | Two finite empirical distributions with alternating supports always suffice as witnesses. |
| When does separation persist uniformly? | At each fixed bound on the number of pieces and positive minimum total length, crossing weight must stay bounded away from zero. See Theorem 2 for the loss and mass assumptions. |
| How can the uniform limit be repaired? | Keep positive threshold weight. A single threshold suffices for identification, while a uniform threshold component also controls Wasserstein distance. |

Run `python3 ordinalization/subranges/check.py` from the repository root.
