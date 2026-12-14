# Worked example for the CHEME 4800/5800 practicum

Protein A activates gene B. Protein B activates the fluorescent reporter gene G
and represses gene A. We'll simulate the concentration of protein G and use
synthetic measurements of G to fit the strength of the feedback from B to A.

For CHEME 4800, read [src/Standard.jl](src/Standard.jl) for Parts 1–3.
For CHEME 5800, also read [src/Advanced.jl](src/Advanced.jl) for Part 4.
You may use and adapt the example code in your own submission.

## Run the example

Extract [the worked-example ZIP](https://github.com/varnerlab/CHEME-4800-5800-Practicum-Fall-2026/releases/download/practicum-cheme-4800-5800-2026-examples.1/CHEME-4800-5800-Practicum-Fall-2026-example.zip).
In the extracted folder, open `TRACK.txt`. For CHEME 4800, replace the course
number with `4800` and save the file to run Parts 1–3. For CHEME 5800, leave
the supplied value `5800` to run all four parts.

Open a terminal in that folder. With Julia `1.12.7`, run these two commands
to install the packages and run [runexample.jl](runexample.jl).

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. runexample.jl
```

## Read the output

1. **Which circuit am I simulating?** Both tracks use `data/circuit.toml`
   for the wiring in Parts 1–3 and `data/parameters.toml` for its numerical
   values. The terminal lists each edge as a sentence and identifies the row
   of the reporter protein in the solution.
2. **How does the wiring produce reporter G?** Below the generated Julia code,
   the terminal decodes the line for gene A, whose promoter binds protein B.
   Below the matrices, it multiplies out the initial production rates for
   G mRNA and G protein. The simulation then uses `data/run.toml` for its step
   and duration. The file `results/reporter.csv` contains the starting reporter
   trajectory at every simulation step. The solver comparison reports the
   largest difference in reporter concentration between zero-order hold and
   Tsit5 at times both solvers sampled.
3. **Did the fit bring the prediction closer to the data?** The fit settings in
   `data/estimation.toml` select the edge where B represses A. The loss sums the squared
   differences between predicted and measured G after scaling each difference
   by the largest measurement. With the supplied files, the 3 h prediction
   moves from 13,387 nM to 19,908 nM, compared with a measurement of 20,171 nM.
   The terminal shows that observation alongside the overall loss reduction.
   The file `results/fit.csv` puts the starting and fitted predictions beside
   all 24 observations from `data/measurements.csv`.
4. **Where does the text parser enter (CHEME 5800)?** After fitting, Part 4
   reads `data/circuit.txt`, shows the tokens and parsed records, and writes
   the translated wiring to `results/Circuit.toml`. To change the wiring
   simulated in Parts 1–3, edit `data/circuit.toml`.

The [input file guide](data/README.md) identifies the files behind each part.

To see how the starting guess affects the fit, try weaker initial repression.
In the B-represses-A edge at the end of `data/parameters.toml`, set `dG = -2.4`
and `K = 5600.0`, then run `julia --startup-file=no --project=. runexample.jl`
again. Compare the starting and fitted losses from both runs. Each run fits
the same 24 measurements.

## How the code connects the circuit to the measurements

Start at the comment **Run the worked example** near the bottom of [runexample.jl](runexample.jl).
How can measurements of protein G tell us how strongly B represses A? Protein A
activates gene B, and protein B activates gene G. Changing how strongly B represses
A changes how much B is available to activate G. We can test a proposed strength
of repression by comparing the predicted G concentrations with the measurements.

1. **Build the circuit that Julia will simulate.** Follow the call to
   `compile_circuit(...)` into [Workflow.jl](src/Workflow.jl). It calls
   `build(...)` to combine the wiring with the gene and binding parameters.
   Then `generate(...)` turns each gene's wiring into Julia code. For example,
   the generated `controls!(...)` function uses the concentration of protein B
   to calculate how active gene A's promoter is. The `compile_circuit(...)`
   function returns `problem`, which holds the circuit, the initial concentrations,
   and the functions the solver needs.

2. **Predict the reporter with the starting parameters.** The script passes
   `problem` to `show_simulation(...)`. Inside `simulate_reporter(...)`, look for
   `times, states = solve(problem, algorithm)`. At each time step, the zero-order hold solver
   uses promoter activities to calculate mRNA production and the current mRNA
   concentrations to calculate protein production. It accounts for decay and
   advances all six concentrations. The solver returns the sample times and a
   matrix with one column per time. In this circuit, row 6 is protein G.
   The script keeps the times and that row together as `starting` for the fit.

3. **Fit the feedback by running the same simulation with different parameters.**
   In `show_fit(...)`, the `estimation_problem(...)` function pairs `problem`
   with the measured G concentrations and identifies the B-to-A interaction.
   Calling `solve(estimation, algorithm)` starts the parameter search. For
   each proposed pair of binding parameters (`dG` and `K`), the `loss(...)`
   function updates a copy of the circuit. Inside `loss(...)`, the line
   `time, model = solve(trial, algorithm)` gives the concentrations for that pair.
   With the supplied step of 0.025 h, `model[6, 11]` is the predicted G
   concentration to compare with the first measurement at 0.25 h. The loss
   function adds up the squared, scaled errors at all measurement times.
   The search keeps the pair with the smallest total it finds.
   The script simulates that pair once more so you can compare the starting
   prediction, fitted prediction, and measurement side by side in `results/fit.csv`.
   Both the zero-order hold calculation and the loss function are in [Standard.jl](src/Standard.jl).

4. **Translate a sentence into the same wiring (CHEME 5800).** After the fit,
   `show_parser(...)` reads sentences such as `Gene A is repressed by protein B.`
   The `tokenize(...)` function separates the words and period. The
   `parsestatement(...)` function uses the grammar to identify B as the source,
   A as the target, and `represses` as the effect. The `normalize(...)` function
   translates the whole circuit into the TOML format that `build(...)` reads
   in Part 1. These three functions are in [Advanced.jl](src/Advanced.jl).
