# PC-2628. Interaction of creep and fatigue during neutron irradiation of fusion blanket steels

Cyclic holds with variable dimensionless defect source and creep. Rows list cycle, stress extrema, accumulated dose, dissipation, cumulative creep and a heuristic damage sum. The unit crossing is a sensitivity indicator only, with no engineering lifetime interpretation. Reduced 12-slip-system model in dimensionless units. Taylor forest resistance and power-law flow couple to dislocation storage, recovery and backstress. Coefficients are hypotheses for sensitivity studies and require external calibration.

Dimensions and model parameters are recorded with the independent replicas. The small-grid execution check is available in continuation/glass/2628.json. Compile with g++ -O3 -march=znver3 -std=c++17 -fopenmp solve.cpp -o solve.

See run.sbatch for all parameters. Each task writes results_<index>.json with separate Slurm logs. Check convergence and run length before using any estimates. These are exploratory calculations.
