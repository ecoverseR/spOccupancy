Saved results for the factorInitialization website article.

The comparison fits sfMsPGOcc to one simulated dataset with 12 species,
5000 sites and three factors. Four chains per strategy compare random
loadings/zero scores with data-based loading/score starts. Other starts,
priors and sampler RNG states match within chain. Both strategies use
positive loading diagonals, site-wise score updates and the original PG
generator. Reference values are the simulated parameters.

traces.rds contains:
- iteration: 0 through 25000, every 20 iterations, including warmup.
- parameters: loading/decay labels and simulated truth (33 loadings, 3 decays).
- jobs: strategy and chain labels; "paired" denotes data-based starts.
- values: iteration-by-parameter-by-chain draws.
- summary: loading mean absolute errors over the second half of each strategy.

Rendering the article reads these saved results and does not run MCMC.
