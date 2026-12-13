# Inputs for the worked example

| File | What it holds |
| --- | --- |
| [circuit.toml](circuit.toml) | The genes A, B, and G in declaration order, the reporter G, and the three regulatory edges. |
| [circuit.txt](circuit.txt) | The same circuit in sentences for the CHEME 5800 text compiler. |
| `grammar.toml` | The practicum's parse table for reading those sentences, included in the worked-example ZIP. |
| [parameters.toml](parameters.toml) | The shared reaction values, the translation half-life, the gene and edge parameters, and the starting values for the feedback fit. |
| [run.toml](run.toml) | The duration, solver steps, and initial concentrations. An empty initial-state table starts every concentration at zero. |
| [estimation.toml](estimation.toml) | The edge to fit, its parameter bounds, and the simulated annealing settings. |
| [measurements.csv](measurements.csv) | Synthetic concentrations of reporter G in nM, sampled every 0.25 h from 0.25 to 6 h with noise. |

The [practicum model notes](https://github.com/varnerlab/CHEME-4800-5800-Practicum-Fall-2026/blob/practicum-cheme-4800-5800-2026.1/data/README.md)
give the equations, units, and parameter ranges.
