# minirec

![minirec: a minimal model of a feed, its pieces, and what you get](man/figures/minirec.png)

A minimal agent-based model of a social media feed. Change how the feed ranks posts, and see which
sources (the accounts that post the most), at which positions, gain views, which gain likes, and
whether the two move together.

## ✨ Features

- 🧩 **A minimal model in pieces.** A population of users, and the six steps of the feed's day:
  post, pool, recommend, read, like, update.
- 🔁 **Swap or stack any piece.** Replace a piece, wrap one in another, or write your own with
  `component()`.
- 📊 **Views and likes, per source.** Views, likes and like rate for each source, and their ratios
  between any two models.
- 🎯 **Exact or simulated.** `exact()` gives expected counts with no simulation noise;
  `simulate_model()` runs any model.
- 🔍 **Why likes move.** `source_gains()` splits a source's change in like rate into who its readers
  are and how the feed shifts views among them.

## ⚙️ The model

Users sit on a line from 0 to 1. Three sources, at 0, 0.5 and 1, post 100 articles a day; every
other user posts one. Each day:

1. **post**: everyone posts;
2. **pool**: the day's articles form the pool;
3. **recommend**: a rule weights every article in the pool for each reader, by default
   `exp(-4 d)`, with `d` the distance between reader and author;
4. **read**: each reader is shown 100 articles, drawn by weight, never their own and never the
   same one twice;
5. **like**: each reader likes each article shown with probability `exp(-4 d)`;
6. **update**: positions stay where they are.

By default, `two_group()` places 497 ordinary users in two groups, around 0.2 and 0.8, with no one
between 0.35 and 0.65; `population(x)` takes any positions.

## 🚀 Quick start

```r
# install.packages("remotes")
remotes::install_github("czyhcsyz/minirec", build_vignettes = TRUE)

library(minirec)
pop  <- two_group(seed = 1)
new  <- minimal_model(pop)               # the model above
base <- set_rule(new, rec_random())      # the same, with a random feed
```

`outcomes()` gives each source's views (how many readers are shown each of its articles), likes
and like rate (likes per view):

```r
outcomes(exact(new))
```

`gains()` compares two models, baseline first:

```r
gains(exact(base), exact(new))
```

For each source it gives `a`, `g` and `l`: the ratios, new over baseline, of views, like rate and
likes (`l = a * g`). A last line compares the center source with the other two: `A_E` for views,
`G` for like rate, `A_L` for likes, above 1 when the center does better; `focal` and `vs` choose
other groups.

## 🔧 Change a piece

```r
mine <- set_components(new,
  pool_lifetime(3),                                   # articles stay 3 days
  rec_mix(0.8, rec_proximity()),                      # mix in some random articles
  like_once(like_saturating(0.03, like_distance())))  # fewer likes for more of one
                                                      # author; none twice
s <- simulate_model(mine, days = 20, seed = 1)
outcomes(s)
gains(exact(new), s)                                  # against the model above
```

`print(mine)` lists a model's pieces. `gains_runs()` repeats a comparison over several seeds with
paired random numbers; `check_against_exact()` checks a simulation against expected counts.

## 🗂️ Pieces

| Piece | Built in |
|---|---|
| people | `two_group()`, `uniform_population()`, `polarized_population()`, `population()`, `read_population()`, `separate_roles()` (readers and posting accounts apart), `add_position_error()` (rank by estimated positions) |
| post | `post_fixed()` |
| pool | `pool_today()`, `pool_lifetime()` |
| recommend | `rec_proximity()`, `rec_random()`, `rec_mix()`, `rec_matrix()`; weight shapes `exp_weight()`, `linear_shape()`, `logistic_shape()` |
| read | `read_weighted()` |
| like | `like_distance()`, `like_matrix()`, `like_once()`, `like_saturating()`; like shapes `exp_like()`, `exp_like_by_position()` |
| update | `update_none()` |

The [adding-components](vignettes/adding-components.Rmd) vignette has pieces written from scratch:
users who post at different rates, and positions that drift toward liked articles. `rec_matrix()`
and `like_matrix()` take any reader-by-author matrix, such as a follow graph or distances in several
dimensions. `exact()` works for any model whose pieces all have an exact form; any model can be
simulated.

## 📚 Learn more

- `vignette("getting-started", package = "minirec")`
- `vignette("adding-components", package = "minirec")`

## ⚖️ License

MIT

Figures use [Microsoft Fluent Emoji](https://github.com/microsoft/fluentui-emoji) and [Phosphor Icons](https://phosphoricons.com) (MIT).
