Code for the paper "Eusocial Reproduction selects for longevity", by Rafael D'Andrea, Charles D. Kocher, Bonnie Skienna, and Bruce Futcher.

This repository contains two folders. One contains files for the Gompertz Mortality Model, and the other contains files for the Health Points Model.


**Gompertz-Mortality-Model**

This folder contains three R files: Functions.R, Design.R, and Simulations.R. The code requires R 4.1 or later and no additional packages.

To reproduce the simulation results for Figure 6, run Simulations.R from the command line, specifying the batch number and population treatment. For example:

Rscript Simulations.R 1 linear

Run batches 1–6 for linear, 1–3 for exponential, and 1–3 for matched_exp. The latter treatment matches the exponential population's demography to that of the linear population. To run a small validation batch before launching production simulations, add check to the command.

The script supports parallel execution on Windows, macOS, Linux and single-node HPC jobs. Results are saved as RDS files in results/local/ or, on Slurm, results/<array job ID>/. The output directory and number of workers can be specified using the environment variables WILLIAMS_OUT and WILLIAMS_CORES, respectively.


**Health-Points-Model**

This folder contains a makefile that controls a series of Python scripts running the Health Points simulation.

To reproduce the simulation results, run the makefile with the command make. To change the experimental parameters, follow the instructions in the makefile. Outputs will be saved in the folders config_files, csv, data, and graphs.
