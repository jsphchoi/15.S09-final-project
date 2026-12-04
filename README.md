# 15.S09-final-project
This repository contains the scripts for reproducing the benchmark results in my final project for 15.S09 Energy Systems Optimization - Fall 2026.

## How to run the benchmark
The following hardware/software/licenses are required to run the benchmark:
* an NVIDIA GPU
* [julia](https://julialang.org/downloads/) v1.13.3: we recommend [juliaup](https://github.com/JuliaLang/juliaup)
* [libHSL](https://licences.stfc.ac.uk/product/libhsl): a library for sparse linear algebra. After downloading, install `HSL_jll` into the benchmark project with
```
$ make -C benchmark hsl HSL=/full/path/to/HSL_jll.jl
```

Run the benchmark with
```
$ make -C benchmark
```
The results table is written to `benchmark/results_table.txt`.

## Issues
For support, contact [@jsphchoi](https://github.com/jsphchoi).
