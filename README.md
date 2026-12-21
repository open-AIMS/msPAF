
<!-- README.md is generated from README.Rmd. Please edit that file -->

# msPAF with ssdtools

`msPAF` is an R package for predicting additive toxicity effects on
species or communities under multiple stressors. Joint toxicity from two
or more contaminants and/or stressors is estimated with either of the
two mixture models of de Zwart and Posthuma (2005 Environmental
Toxicology and Chemistry 24(10), 2665-2676), chosen with the `model`
argument of each additive function. Independent Action, or response
addition (`model = "ia"`, the default), multiplies the unaffected
fractions of the stressors, and applies where they do not interact and
act by different modes of action. Concentration addition
(`model = "ca"`) takes the joint concentrations at a proportion affected
`p` to be those whose toxic units sum to one, each stressor’s toxic unit
being its concentration divided by its own hazard concentration at `p`,
and applies where the stressors share a mode of action. Which model
applies is a property of the stressors rather than of the fitted
objects, and `msPAF` checks neither condition.

The two models differ in a second respect. Concentration addition reads
the same percentile of every distribution, which is a single species
only where species tolerance is completely positively correlated across
the stressors. The product Independent Action takes instead assumes that
the species rankings are independent. Concentration addition also
requires every stressor to be fitted on a concentration scale on which
zero means absence, because a toxic unit scales potency from zero;
temperature in degrees has no such origin, and only Independent Action
applies to it.

While `ms` originally referred to `multi-substance`, we adopt the
broader interpretation of `multi-stressor` as outlined Negri, et
al. 2020 (Environmental Science and Technology, 54(2), pp.1102-1110),
reflecting the packages applicability to both chemical and non-chemical
stressors . The term `PAF` refers to the
`Potentially Affected Fraction`, derived from models predicting joint
toxicity based on 2 or more Species Sensitivity Distributions (SSD).
SSDs are cumulative probability distributions fitted to toxicity data
across multiple species, used to estimate either the concentration
hazardous to no more than x% of species or the proportion of species
affected at a given concentration (Fox et al. 2021 Environmental
Toxicology and Chemistry 40(2), 293-308). Thus `msPAF` estimates the
proportion of a community (represented by the SSD) potentially affected
by the combined stressors.

The current version of msPAF accepts SSDs fitted with the `ssdtools`
package (Thorley et al. 2025 Journal of Open Source Software 10(105),
7492), which uses Maximum Likelihood to fit distributions such as the
gamma, log-logistic, log-normal and Weibull to censored and/or weighted
data, and returns a model averaged SSD.

We have extended the `msPAF` methodology estimate the Potentially
Affected Fraction for individual species, calculated as the percentage
effect relative to the control under the assumption of additive
toxicity. Here, `Fraction` refers to the proportional or percentage
effect, analogous to the `x` in an `ECx` estimate. The package currently
supports concentration response curves fitted by the package `bayesnec`,
which uses Hamiltonian Monte Carlo to fit a range of non-linear models
to concentration response data using Bayesian methods.

## Installation

To install the latest version of `ssdtools` from
[CRAN](https://CRAN.R-project.org/package=ssdtools)

``` r
install.packages("ssdtools")
```

To install the latest development version of `msPAF` from
[GitHub](https://github.com/open-AIMS/msPAF)

``` r
if (!requireNamespace("remotes")) {
  install.packages("remotes")
}
remotes::install_github("open-aims/msPAF", ref = "main")
```

## Introduction

`ssdtools` accesses examples SSD data from the
[ssddata](https://CRAN.R-project.org/package=ssddata) package for a
range of chemicals. We will use the Boron and Cadmium datasets here as a
two component mixture example.

``` r
library(ssdtools)
ssddata::ccme_boron
#> # A tibble: 28 × 6
#>    Chemical Species                  Conc Group        Units Medium    
#>    <chr>    <chr>                   <dbl> <fct>        <chr> <chr>     
#>  1 Boron    Oncorhynchus mykiss       2.1 Fish         mg/L  Freshwater
#>  2 Boron    Ictalurus punctatus       2.4 Fish         mg/L  Freshwater
#>  3 Boron    Micropterus salmoides     4.1 Fish         mg/L  Freshwater
#>  4 Boron    Brachydanio rerio        10   Fish         mg/L  Freshwater
#>  5 Boron    Carassius auratus        15.6 Fish         mg/L  Freshwater
#>  6 Boron    Pimephales promelas      18.3 Fish         mg/L  Freshwater
#>  7 Boron    Daphnia magna             6   Invertebrate mg/L  Freshwater
#>  8 Boron    Opercularia bimarginata  10   Invertebrate mg/L  Freshwater
#>  9 Boron    Ceriodaphnia dubia       13.4 Invertebrate mg/L  Freshwater
#> 10 Boron    Entosiphon sulcatum      15   Invertebrate mg/L  Freshwater
#> # ℹ 18 more rows
ssddata::ccme_cadmium
#> # A tibble: 36 × 6
#>    Chemical Species                   Conc Group Units Medium    
#>    <chr>    <chr>                    <dbl> <fct> <chr> <chr>     
#>  1 Cadmium  Oncorhynchus mykiss       0.23 Fish  ug/L  Freshwater
#>  2 Cadmium  Salvelinus confluentus    0.83 Fish  ug/L  Freshwater
#>  3 Cadmium  Cottus bairdi             0.96 Fish  ug/L  Freshwater
#>  4 Cadmium  Salmo salar               0.99 Fish  ug/L  Freshwater
#>  5 Cadmium  Acipenser transmontanus   1.14 Fish  ug/L  Freshwater
#>  6 Cadmium  Prosopium williamsoni     1.25 Fish  ug/L  Freshwater
#>  7 Cadmium  Salmo trutta              1.36 Fish  ug/L  Freshwater
#>  8 Cadmium  Salvelinus fontinalis     2.23 Fish  ug/L  Freshwater
#>  9 Cadmium  Oncorhynchus tshawytscha  2.29 Fish  ug/L  Freshwater
#> 10 Cadmium  Pimephales promelas       2.36 Fish  ug/L  Freshwater
#> # ℹ 26 more rows
```

We start by fitting the default `ssdtools` distributions are fit using
`ssd_fit_dists()`, to create a named list of `ssdtools` `fitdists`
objects for the chemicals for which we want to explore additive
toxicity.

``` r
fits <- list(boron = ssd_fit_dists(ssddata::ccme_boron), 
             cadmium = ssd_fit_dists(ssddata::ccme_cadmium))
             
```

The resulting fitted distributions can be quickly plotted using
`autoplot`

``` r
library(ggplot2)
library(ggpubr)

theme_set(theme_bw())

plot_list <- lapply(fits, FUN = function(p){
  autoplot(p) +
    scale_colour_ssd()  
})

ggarrange(plotlist = plot_list, common.legend = TRUE, labels = names(plot_list))
```

![](man/figures/README-unnamed-chunk-5-1.png)<!-- --> We can obtain
predictions of the additive proportion of species affected across both
chemicals using

``` r
library(msPAF)
plot_dat <- additive_predict(fits)
head(plot_dat)
#>       boron    cadmium additive_proportions censored
#> 1 0.2672578 0.04869861               0.0199    FALSE
#> 2 0.5310847 0.04869861               0.0298    FALSE
#> 3 0.7829869 0.04869861               0.0397    FALSE
#> 4 1.0239697 0.04869861               0.0496    FALSE
#> 5 1.2567784 0.04869861               0.0595    FALSE
#> 6 1.4843001 0.04869861               0.0694    FALSE
```

For two contaminants, these can be visualized as a surface.

``` r
library(plotly)
z=plot_dat$additive_proportions
y=plot_dat$boron
x=plot_dat$cadmium
dat <- data.frame(z,y,x)
plot_ly(z = ~xtabs(z ~ x + y), data = dat) |> 
  add_surface() 
```

The model-averaged additive 1, 5, 10 and 20% hazard concentration can be
estimated via `additive_hc`. Note that for two contaminants, these form
a curve.

``` r
hc_vals_out <- additive_hc(fits)
hc_vals_out
#> # A tibble: 734 × 4
#>      boron cadmium additive_proportions proportion
#>      <dbl>   <dbl>                <dbl> <fct>     
#>  1 0        0.0487                 0.01 0.01      
#>  2 0.00227  0.0484                 0.01 0.01      
#>  3 0.00232  0.0484                 0.01 0.01      
#>  4 0.00492  0.0481                 0.01 0.01      
#>  5 0.00500  0.0481                 0.01 0.01      
#>  6 0.00763  0.0477                 0.01 0.01      
#>  7 0.00773  0.0477                 0.01 0.01      
#>  8 0.0104   0.0474                 0.01 0.01      
#>  9 0.0105   0.0474                 0.01 0.01      
#> 10 0.0131   0.0471                 0.01 0.01      
#> # ℹ 724 more rows
```

For only two contaminants, these co-dependence curves can easily be
visualized. Each curve ends on both axes, where one contaminant is
absent and the other is at its own hazard concentration. The rows of
each curve are ordered from one axis to the other, so `geom_path()`
draws it directly. If you use `scale_x_log10()` or `scale_y_log10()`,
keep only rows with positive concentrations in the column plotted on
that axis.

``` r
hc_vals_out |>
  ggplot(aes(x=boron, y=cadmium, colour = proportion)) +
  geom_path() +
  theme_bw()
```

![](man/figures/README-unnamed-chunk-9-1.png)<!-- -->

Concentration addition is chosen with `model = "ca"`. The target is then
met wherever the toxic units sum to one, which is solved exactly rather
than searched, so `n_prop` sets how many points are returned along the
curve. For two stressors the curve is the straight line between the two
axis points.

``` r
additive_hc(fits, proportion = c(0.05, 0.1), n_prop = 6, model = "ca")
#> # A tibble: 12 × 4
#>    boron cadmium additive_proportions proportion
#>    <dbl>   <dbl>                <dbl> <fct>     
#>  1 0      0.148                  0.05 0.05      
#>  2 0.251  0.118                  0.05 0.05      
#>  3 0.503  0.0886                 0.05 0.05      
#>  4 0.754  0.0590                 0.05 0.05      
#>  5 1.01   0.0295                 0.05 0.05      
#>  6 1.26   0                      0.05 0.05      
#>  7 0      0.276                  0.1  0.1       
#>  8 0.476  0.221                  0.1  0.1       
#>  9 0.953  0.165                  0.1  0.1       
#> 10 1.43   0.110                  0.1  0.1       
#> 11 1.91   0.0552                 0.1  0.1       
#> 12 2.38   0                      0.1  0.1
```

The model-averaged additive hazard proportion values can be obtained via
`additive_hp` by providing the list of fitted SSDs and a named list of
concentrations for each contaminant.

``` r
hp_vals_out <- additive_hp(fits, 
                           fixed_conc = list(boron = c(1, 5, 10), 
                                       cadmium = c(0.1, 0.2)))
hp_vals_out
#>   boron cadmium additive_proportions
#> 1     1     0.1           0.06779069
#> 2     5     0.1           0.23094237
#> 3    10     0.1           0.38846537
#> 4     1     0.2           0.10759568
#> 5     5     0.2           0.26378084
#> 6    10     0.2           0.41457767
```

## Further Information

`bayesnec` is provided by the [Australian Institute of Marine
Science](https://www.aims.gov.au/) under the GPL-2 License
([GPL-2](https://opensource.org/license/gpl-2-0)).
