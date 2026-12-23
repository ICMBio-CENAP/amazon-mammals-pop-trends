# Amazon mammals population trends

Data and codes of the analysis used in Carvaho Jr, E.A.R. *et al.* A decade of mammal abundance trends in Amazonian Protected Areas: evidence from Brazil’s National Biodiversity Monitoring Programme (in review.)

## Directory structure

``` bash
├───data
├───scripts
|   ├───fit_model
|   ├───nmix_model
|   ├───compute_lpi
└───results
```

### Description

```fit_model.R``` Code to read the input data and run the hierarchical Bayesian N-mixture model with time-for-space substitution.

```nmix_model.txt``` JAGS model file required by the script fit_model.R.

```compute_lpi``` Code for computing the Living Planet Index - LPI from the MCMC posterior draws of latent abundance estimates.


<img src="results/trend_rank_plot.jpeg" title="Abundance trends" width="700">

## Note to reviewers

The scripts may be updated to include explanatory comments or aesthetic adjustments, but without any changes to the code used in the Bayesian model or to the results included in the manuscript.

# Contact Us
If you have any questions please contact <elildojr@gmail.com>
