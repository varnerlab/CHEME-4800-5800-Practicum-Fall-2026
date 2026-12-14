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

## Follow the code

- **Load the course code.** The [loader](Include.jl) reads the course number and
  loads the worked methods. The [package module](src/CellFreeCircuitCompiler.jl)
  lists the types and functions those methods use.
- **Build the simulation.** The `compile_circuit(...)` function in
  [Workflow.jl](src/Workflow.jl) reads the circuit, writes `GeneratedModel.jl`,
  and loads its controls. [Types.jl](src/Types.jl) defines the fields of the
  resulting models. [Factory.jl](src/Factory.jl) shows how the builders populate them.
- **Follow a rate into the solver.** [Compute.jl](src/Compute.jl) calculates
  the transcription limit and the terms in the translation rate.
  [Standard.jl](src/Standard.jl) uses them to fill the matrices. [Solve.jl](src/Solve.jl)
  shows how Tsit5 uses the matrices and promoter activities to advance the concentrations.
- **Trace a sentence through the parser.** [StacksQueues.jl](src/StacksQueues.jl)
  shows the queue of tokens for `Gene A.` and the stack of expected grammar symbols.
  [Advanced.jl](src/Advanced.jl) uses them to check the sentence and return a gene record.

The A/B/G example prints its results from [runexample.jl](runexample.jl). The
separate [Reporting.jl](src/Reporting.jl) file shows how the full practicum
plots its baseline and feedback circuits and writes their comparison to a report.
