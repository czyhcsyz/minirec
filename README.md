# minirec

![minirec](man/figures/hero.png)

A minimal agent-based model of how a feed's ranking rule changes the views and likes of sources
at different positions.

![minirec overview](man/figures/overview.png)

Users sit on a line from 0 to 1. Three sources post often; everyone else posts once a day. Each
day a rule weights the day's articles for every reader, each reader is shown `n_read` of them,
and likes each with a chance that falls with distance. Compare a rule with a baseline (random
recommendation by default) to see how each source's views and likes change.

## Features

- 🧩 **Replaceable parts.** Each step of the day (post, pool, recommend, read, like, update) is a
  component: swap one, or write your own with `component()`.
- 🎯 **Exact or simulated.** For fixed rules, `exact()` gives expected counts with no noise;
  `simulate_model()` runs any model, with paired runs across rules.
- 🔍 **Why likes move.** `source_gains()` splits a source's change in like rate into who its
  readers are and how the rule shifts views among them.

## Quick start

```r
# install.packages("remotes")
remotes::install_github("<owner>/minirec", build_vignettes = TRUE)

library(minirec)
pop  <- two_group(mu = 0.2, seed = 1)    # two groups of users; sources at 0, 0.5 and 1
new  <- minimal_model(pop)               # rank by closeness, weight exp(-4 d)
base <- set_rule(new, rec_random())      # baseline: random feed
gains(exact(base), exact(new))
#>  source      a     g      l
#>    left 0.6767 1.756 1.1884
#>  center 0.8657 1.050 0.9088
#>   right 0.6993 1.777 1.2430
#>
#> center against left+right:  A_E = 1.2583   G = 0.5939   A_L = 0.7473
```

`a`, `g` and `l` are each source's change in views, like rate and likes. Here the center loses
fewer views than the extremes (`A_E > 1`) but gains far less in like rate, so its share of likes
falls (`A_L < 1`).

## Learn more

- `vignette("getting-started", package = "minirec")`
- `vignette("adding-components", package = "minirec")`
- Ready-made components: articles that stay several days (`pool_lifetime()`, `like_once()`),
  saturation (`like_saturating()`), estimated positions (`add_position_error()`), separate readers
  and posting accounts (`separate_roles()`), and test articles (`exact(test_at = z)`).

## License

MIT
