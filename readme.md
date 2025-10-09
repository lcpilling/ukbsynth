
# ukbsynth

**Synthetic UK Biobank Phenotype Generator**

Automatically extract, model, and simulate UK Biobank variables from their public data showcase field pages.


## Overview

`ukbsynth` provides tools to automatically extract metadata, summary statistics, and category codings from official UK Biobank field pages and to generate realistic synthetic phenotypes for simulation, method development, and reproducible demonstrations.

It uses a headless Chromium browser (via `chromote`) to render and parse JavaScript-generated field information, including variable descriptions, type, units, quantiles, and tail statistics. Continuous and integer variables are modeled using parametric or mixture distributions; categorical variables are simulated according to observed category codes.

This package is intended for:

- Developing and testing statistical or machine-learning pipelines without access to UKB data (outside the RAP).  
- Teaching and demonstration using synthetic data.  
- Benchmarking algorithms on somehwat representative UKB-like variable distributions.



## Feature Roadmap

| Feature | Status | Description |
|----------|---------|-------------|
| Correlated variables | In design | Simulate multivariate variables reflecting empirical correlations among UKB traits observed in prior studies. |
| Missingness patterns | Planned | Implement field-specific missingness patterns based on UKB study design metadata (e.g., by visit or assessment center). |
| Genotype simulations | Exploratory | Add genotype simulation functionality (0/1/2 dosage or allele frequency based), with realism to be evaluated. |



## Installation

You can install the development version of **ukbsynth** directly from GitHub:

```r
# install.packages("devtools")
devtools::install_github("michelnivard/ukbsynth")
````

Required dependencies include:
`chromote`, `rvest`, `dplyr`, `stringr`, `purrr`, `ggplot2`, `patchwork`, `extraDistr`, `truncdist`, and `httr`.

Ensure you have a working installation of **Chromium** or **Google Chrome**, which `chromote` uses to render the UKB field pages.



## Basic Example

```r
library(ukbsynth)

# Simulate a continuous UKB field (e.g. Field 30710: Testosterone)
sim <- simulate_ukb_field(30710, N = 100000)

# Inspect results
summary(sim$data)
summarize_ukb_simulation_ukbstyle(sim, bins = 60)
```

This automatically:

1. Fetches field metadata and summary statistics from the public UKB Crystal interface.
2. Fits a distributional model (Normal, Lognormal, Gamma, or count mixture).
3. Simulates a synthetic dataset of the requested size `N`.
4. Provides a UKB-style histogram and quantile comparison summary.



## Core Functions

| Function                              | Description                                                                                          |
| ------------------------------------- | ---------------------------------------------------------------------------------------------------- |
| `extract_ukb_field()`                 | Downloads and parses field metadata, including type, description, units, and summary statistics.     |
| `simulate_ukb_field()`                | Generates synthetic data based on extracted field information (continuous, integer, or categorical). |
| `make_synth_auto()`                   | Fits spike-and-slab mixture models for continuous data with automated family selection.              |
| `count_make_synth_auto()`             | Generates integer/count-like variables using Poisson, Negative Binomial, or zero-inflated analogues. |
| `simulate_categorical()`              | Simulates categorical fields according to coding tables.                                             |
| `summarize_ukb_simulation_ukbstyle()` | Produces a histogram and quantile comparison in UKB field-page style.                                |


## Example Workflow

```r
# 1. Extract field metadata only
info <- extract_ukb_field(21001)  # Body Mass Index
str(info)

# 2. Simulate matching data
sim <- simulate_ukb_field(21001, N = 50000)

# 3. Visualize results
summarize_ukb_simulation_ukbstyle(sim)
```



## Requirements

* **R ≥ 4.1**
* **Chromote** for rendering UKB field pages.
* Internet connection (the package retrieves field information from the public UK Biobank data showcase interface).


## Citation

If you use `ukbsynth` in research or teaching materials, please cite it as:

> Nivard, M. (2025). *ukbsynth: Synthetic UK Biobank Phenotype Generator*.
> GitHub repository: [https://github.com/michelnivard/ukbsynth](https://github.com/michelnivard/ukbsynth)

---

## License

This package is released under the MIT License.
See the [LICENSE](LICENSE) file for details.


## Contact

Maintainer: Michel Nivard
Email: [m.nivard@ybristol.ac.uk](mailto:m.nivard@bristol.ac.uk)
Project repository: [https://github.com/michelnivard/ukbsynth](https://github.com/michelnivard/ukbsynth)


