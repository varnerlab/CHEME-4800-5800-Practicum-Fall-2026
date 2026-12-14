# Worked example for the CHEME 4800/5800 practicum

Protein A activates gene B. Protein B activates the fluorescent reporter gene G
and represses gene A. We'll simulate the concentration of protein G and use
synthetic measurements of G to fit the strength of the feedback from B to A.

For CHEME 4800, read [src/Standard.jl](src/Standard.jl) for Parts 1–3.
For CHEME 5800, also read [src/Advanced.jl](src/Advanced.jl) for Part 4.
You may use and adapt the example code in your own submission.

## Run the example

Extract [the worked-example ZIP](https://github.com/varnerlab/CHEME-4800-5800-Practicum-Fall-2026/releases/download/practicum-cheme-4800-5800-2026-examples.1/CHEME-4800-5800-Practicum-Fall-2026-example.zip).
Open a terminal in the extracted folder named
`CHEME-4800-5800-Practicum-Fall-2026-example`. With Julia `1.12.7`, run
these two commands to install the packages and run [runexample.jl](runexample.jl).

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. runexample.jl
```

## Read the output

1. **Build the circuit.** The terminal lists the genes in declaration order,
   the position of reporter protein G in the state vector, and the three edges.
2. **Simulate the reporter.** The state labels in `results/GeneratedModel.jl`
   give the row order of the printed state and input matrices at time zero.
   The terminal gives the reporter peak and its time,
   then compares the zero-order hold with Tsit5 at each comparison step.
   The full reporter trajectory at the run-file step is in `results/reporter.csv`.
3. **Fit the feedback edge.** The terminal gives the starting and fitted
   values of the Gibbs energy and half-binding level for B repressing A,
   with the loss at each pair of values and the percentage reduction from
   the starting guess. The loss is the sum of the squared reporter errors
   after dividing each error by the largest measurement. The default guess
   assumes strong repression of A by B. At 3 h the reporter prediction rises
   from about 13,400 nM before fitting to 19,900 nM after fitting. The
   measured concentration at that time is 20,171 nM.
4. **Compile from text (CHEME 5800).** The terminal shows how a statement
   splits into tokens, the record for each statement, and the circuit TOML
   saved in `results/Circuit.toml`. The ZIP sets `TRACK.txt` to `5800` so
   the example runs all four parts.

The [input file guide](data/README.md) identifies the files behind each part.

To see how the starting guess affects the fit, try weaker initial repression.
In the B-represses-A edge at the end of `data/parameters.toml`, set `dG = -2.4`
and `K = 5600.0`, then run `julia --startup-file=no --project=. runexample.jl`
again. Compare the starting and fitted losses from both runs. Each run fits
the same 24 measurements.
