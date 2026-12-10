# codasim <img src="man/figures/logo.svg" align="right" height="139" alt="codasim logo" />

The `codasim` package provides tools for creating simulations of compositional data, with a particular focus on
cross-sectional and longitudinal microbiome sequencing data. Simulated abundance tables are returned as both read counts
and transformed compositional data, alongside the true expected log-abundance values. This makes it straightforward to compare compositional and
non-compositional methods on the same simulated microbial community, or to run simulation-based sample size and power
calculations.

`codasim` partitions taxa into baseline abundance classes (low, medium, and high abundance by default) to capture both the
high sparsity of rare taxa and the presence of high-abundance core taxa. Within each sample, overdispersed latent abundances are
generated from a log-normal Gamma mixture, with an optional correlated presence/absence layer for modelling structural zeros and
persistent colonisation across visits, and observed read counts are drawn via multinomial sampling at an independent sample-specific
sequencing depth so that the resulting tables are genuinely compositional. For longitudinal studies, each individual
follows a correlated trajectory over time combining a persistent individual-level random effect with a stationary
first-order autoregressive process on the log-abundance scale, with optional shared temporal trends, group differences,
and individual-level covariates.

## Installation

You can install the development version of `codasim` like so:

``` r
pak::pak("luhann/codasim")
```

## Examples

### Single time point

By default, `sim_microbiome()` simulates 100 individuals and 500 taxa at a single time point using parameters calibrated
to low-biomass nasopharyngeal microbiome sequencing data, and applies a centred log-ratio (`"clr"`) transformation to
the simulated counts:

``` r
library(codasim)

sim = sim_microbiome(n = 100, taxa = 500)
```

### Longitudinal data and group differences

Setting `time > 1` simulates longitudinal count and compositional tables across repeated visits. Group differences can
be added to selected taxa via `effect` (`"level"` for a constant log fold-change, or `"shape"` for a diverging
trajectory over time), `effect_taxa`, and `effect_size`:

``` r
# Two groups of 50 individuals over 6 time points, with 2-fold shifts in high-abundance taxa
sim_long = sim_microbiome(
  n = c(50, 50),
  taxa = 500,
  time = 6,
  effect = "level",
  effect_taxa = 496:500,
  effect_size = log(2),
  transform = "ilr"
)
```

Applying differential abundance or covariate effects (`covar` and `beta`, via `covar_taxa`) to selected medium- and
high-abundance taxa avoids shifting all rare taxa simultaneously, which would otherwise artificially inflate species
richness and alpha diversity. Shared temporal succession trends across all individuals can also be added via
`trend_taxa` and `trend_size`.

For convenience, `codasim` also provides two pre-calibrated longitudinal wrappers around `sim_microbiome()`:

- `sim_cohort()` simulates a full sparse longitudinal nasopharyngeal microbiome cohort (102 individuals across 13 monthly
  visits, 1860 latent taxa yielding roughly 1009 observed ASVs across transient, coloniser, common, and core classes)
  using correlated presence/absence (`presence`, `rho_presence`, `subject_presence`) to reproduce empirical zero rates,
  conditional abundances, and multi-month colonisation persistence:

``` r
cohort = sim_cohort()
```

- `sim_trajectories()` simulates filtered community trajectories (75 individuals across two groups, 100 taxa, and 12
  monthly time points) suited to longitudinal compositional trajectory and functional data analyses:

``` r
traj = sim_trajectories(effect = "shape", effect_taxa = 96:100, effect_size = 1)
```

### Calibrating to an empirical dataset

`calibrate_cohort()` estimates `sim_microbiome()` parameters directly from an empirical count matrix (or a `phyloseq` /
`SummarizedExperiment` object), and `sim_calibrated()` simulates new cross-sectional or longitudinal studies from the
fitted community with optional sample-size or differential-abundance overrides:

``` r
cal = calibrate_cohort(counts, subject = meta$subject_id, time = meta$visit_day, step = 30)
sim_power = sim_calibrated(
  cal,
  n = c(200, 200),
  time = 1,
  effect = "level",
  effect_taxa = which(cal$class == "core"),
  effect_size = log(2)
)
```
