Contains the multi-period multi-conductor distribution ACOPF problem data

## Distribution grid simulation data
Single period distribution grid simulation test cases from the Electricity North West (ENWL) low voltage networks, in the three-wire form of [PMDlab.jl](https://github.com/hei06j/PMDlab.jl/tree/fe436a1887c892a131188abefaeb192226ac7af7/data/three-wire-modified-json), licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

* (small) `network_23_feeder_3`, ENWL network 23 feeder 3, 4 buses and 2 loads

* (medium) `network_20_feeder_2`, ENWL network 20 feeder 2, 78 buses and 26 loads

* (large) `network_8_feeder_2`, ENWL network 8 feeder 2, 1,355 buses and 302 loads

## Generator decisions
The grid data test cases are for simulation and do not contain free variables for optimization.
We adopt the dispatchable generator resource additions to these simulation test cases from [PMDlab.jl](https://github.com/hei06j/PMDlab.jl), developed by IEEE PES Task Force Leader on Benchmarking Multicondctor OPF, Prof. Frederik Geth:

* (small) 1 three-phase 12 kW generator, at 1 of the 2 load buses

* (medium) 7 three-phase 12 kW generators, at 7 of the 26 load buses

* (large) 76 three-phase 12 kW generators, at 76 of the 302 load buses

## Adding multi-periodicity
We use the IEEE RTS-96 summer weekday load multiplier [(Table 4)](https://doi.org/10.1109/59.780914) for 15-minute periods over 24 hour time horizon.
We introduce time coupling between periods by adding a battery storage model to the bus of the largest load, following the flexible storage model and storage parameters of [Geth, Coffrin and Fobes (2020)](https://arxiv.org/abs/2004.14768), scaled to the feeder peak load.
