# recgain

A minimal agent-based model of how a recommendation rule changes the exposure and the likes of
content sources at different positions.

![recgain overview](man/figures/overview.png)

Users sit on a line from 0 to 1. Each day every user posts, a rule weights the day's articles for
each reader, each reader is shown `n_read` of them, and likes each with a probability that falls
with distance. The day is split into six replaceable components (post, pool, recommend, read,
like, update), so mechanisms can be swapped or added one at a time.

- **Exact expected counts** for static models (`exact()`), with no simulation noise.
- **Simulation** of any model (`simulate_model()`); runs with the same seed are paired across rules.
- **Readouts** that work for both: each source's exposure gain, like-rate gain and likes gain
  (`gains()`), and a decomposition of the like-rate gain into who the source's readers are and how
  the rule shifts impressions among them (`source_gains()`). `source_gains()` also takes plain
  reader x source matrices, for example impressions from an experiment's logs.
- **Ready-made extensions:** articles that stay in the pool for several days (`pool_lifetime()`,
  with `like_once()`), saturation (`like_saturating()`), selectivity that varies with position,
  estimated positions (`add_position_error()`), separate readers and posting accounts
  (`separate_roles()`), and test articles placed anywhere on the line (`exact(test_at = z)`,
  `test_gains()`).

## Install

```r
# install.packages("remotes")
remotes::install_github("<owner>/recgain", build_vignettes = TRUE)
```

## Example

```r
library(recgain)
pop  <- two_group(mu = 0.2, seed = 1)          # two groups of users; sources at 0, 0.5 and 1
new  <- minimal_model(pop)                     # proximity-based rule, weight exp(-4 d)
base <- set_rule(new, rec_random())            # baseline: random recommendation
gains(exact(base), exact(new))                 # exposure, like rate and likes: center vs extremes
source_gains(n0 = exact(base), n1 = exact(new))
```

`vignette("getting-started", package = "recgain")` walks through this;
`vignette("adding-components", package = "recgain")` shows how to change components and write new ones.

## Limits

- Articles do not spread between readers (no sharing or reposting).
- `exact()` covers models whose weights and like probabilities depend only on reader and author
  and do not change over days; anything else must be simulated.
- The cost of `exact()` grows roughly with N^2 * n_read: about 5 s per rule at N = 500 and
  n_read = 100 on two cores.

## License

MIT
