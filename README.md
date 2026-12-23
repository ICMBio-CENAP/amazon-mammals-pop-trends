# Amazon mammals population trends

Data and codes of the analysis used in Carvaho Jr, E.A.R. *et al.* A decade of mammal abundance trends in Amazonian Protected Areas: evidence from Brazil’s National Biodiversity Monitoring Programme (in review.)

## Directory structure

``` bash
├───data
├───scripts
|   ├───fit_model
|   ├───compute_lpi
|   ├───nmix_model
└───results
```

### Description

```fit_model.R``` contains the code to read input data, define parameters to monitor, initial values and MCMC parameters.

```nmix_model.txt``` contains the JAGS model required by fit_model.R.

```compute_lpi``` contains the code for computing the Living Planet Index - LPI from the MCMC posterior draws.

<img src="results/trend_rank_plot.jpeg" title="Abundance trends" width="700">


# Contact Us
If you have any questions please contact <elildojr@gmail.com>
