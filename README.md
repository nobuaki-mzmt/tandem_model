# README
## Article Information
This repository provides access to the data and source code used for the manuscript    
**Body-like coordination emerges in paired termite locomotion**  
**Sayomi Kamimoto, Nobuaki Mizumoto**  
**Paper DOI:** [TBA](XXX)

This study compares the movement coordination between different body parts of single termites and that between leader and followers of paired tandem running, using both empicrical data analysis and mathematical modeling.  
This repository includes R/Python/C++ scripts for the data and model analysis.  

## Table of Contents
* `README.md` - this file
* [code](./code) - folder containing code.
  * `distance_comp.R`: R scripts for empirical comparison of movement trajectories.

* [data_raw](./data_raw) - folder containing code.
* [data_fmt](./data_fmt) - folder containing code.
* [model](./model) - folder containing code.
* [trajectory_visualization](./trajectory_visualization) - folder containing code.


  * [data](./analytical_model/data): - add data generated from computations
  * [output](./analytical_model/output) - folder containing outputs
* [evolutionary_simulation](./evolutionary_simulation)
  * [`sim_fast.R`](./evolutionary_simulation/sim_fast.R): R scripts for running evolutionary simulations.
  * [`sim_plot.R`](./evolutionary_simulation/sim_plot.R): R scripts for visualizing the results of evolutionary simulations.
  * [`aid.cpp`](./evolutionary_simulation/aid.cpp): C++ scripts for main functions of simulations.
  * [output_data](./evolutionary_simulation/output_data): - add data generated from computations
  * [output_plot](./evolutionary_simulation/output) - folder containing outputs

* [analytical_model](./analytical_model)
  * [`model.R`](./analytical_model/model.R): R scripts for calcurating the analytical solutions, summarizing the outputs, and visualizations.
  * [data](./analytical_model/data): - add data generated from computations
  * [output](./analytical_model/output) - folder containing outputs
* [evolutionary_simulation](./evolutionary_simulation)
  * [`sim_fast.R`](./evolutionary_simulation/sim_fast.R): R scripts for running evolutionary simulations.
  * [`sim_plot.R`](./evolutionary_simulation/sim_plot.R): R scripts for visualizing the results of evolutionary simulations.
  * [`aid.cpp`](./evolutionary_simulation/aid.cpp): C++ scripts for main functions of simulations.
  * [output_data](./evolutionary_simulation/output_data): - add data generated from computations
  * [output_plot](./evolutionary_simulation/output) - folder containing outputs

## Setup & Dependencies
The scripts of this project is written in R and Python, tested on Windows 11 (64-bit). Following is the environments.

### R Session Info
R version 4.5.2 (2025-10-31 ucrt)  
Packages: patchwork, progressr, future.apply, future, Rcpp, viridis, viridisLite, data.table, lubridate, forcats, stringr, dplyr, purrr, readr, tidyr, tibble, ggplot2, tidyverse, cowplot
```r
packages <- c(patchwork="1.3.2", progressr="0.18.0", future.apply="1.20.1", future="1.69.0", Rcpp="1.1.0", viridis="0.6.5", viridisLite="0.4.2", data.table="1.18.2.1", lubridate="1.9.5", forcats="1.0.1", stringr="1.6.0", dplyr="1.1.4", purrr="1.2.0", readr="2.1.6", tidyr="1.3.2", tibble="3.3.0", ggplot2="4.0.1", tidyverse="2.0.0", cowplot="1.2.0")
for (pkg in names(packages)) remotes::install_version(pkg, version = packages[pkg])
```

## Citation
TBA

## License
This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## Contact
Nobuaki Mizumoto: nzm0095@auburn.edu
