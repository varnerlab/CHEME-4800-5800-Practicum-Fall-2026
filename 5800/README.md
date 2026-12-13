# CHEME 5800 Fall 2026 Practicum — Compile and tune a cell-free gene circuit

You work for a synthetic biology startup that produces gene-expression
circuits in cell-free reactions. At next week's client demo, your design team
wants to show how feedback changes the signal from a fluorescent reporter.
We've run the experiments and measured the fluorescent reporter of the
feedback circuit, but no one knows how strong the new feedback edge is, or
what happens when the team wants to explore a new circuit. A teammate can
describe a new circuit in plain sentences, but someone still has to
translate those sentences into TOML by hand.

## The question

You have been tasked with writing a model generation system that your team
can use to rapidly simulate new circuits, written in TOML or in plain
sentences, and tune their parameters to the measurements. Using this system,
you will answer the following questions:

> **How does adding feedback from Y to X change the peak concentration of
> reporter R and the time of that peak? Further, how accurate is the
> zero-order hold that you simulate with, and how well does the tuned
> feedback edge fit the measurements? Finally, what happens to the reporter
> when protein R also represses gene R?**

The model generation system reads a circuit and its parameters, generates the
Julia code for the controls of the circuit, and simulates the circuit. You
will build the system in four parts:

* In Part 1, you will build a circuit model from TOML files.
* In Part 2, you will generate the controls of the circuit and simulate it
  with a zero-order hold.
* In Part 3, you will tune the feedback edge to the measurements with
  simulated annealing.
* In Part 4, you will write the front end that translates the team's
  sentences into TOML, with a queue, a stack, and no regular expressions.

## The test circuit

The model generation system must work for any circuit, but we'll test it on
two small circuits:

* __Baseline__: The baseline circuit has genes X, Y, and R. Protein X
  activates transcription of Y and R. Protein R is the fluorescent reporter.
* __Feedback__: In the feedback circuit, protein Y also represses
  transcription of X.

Each of these regulatory connections is an edge from a source gene to a
target gene.

```text
Baseline:   X activates Y
            X activates R

Feedback:   Both baseline edges, plus Y represses X
```

Each gene has two states, its mRNA concentration and its protein
concentration. The simulator puts all mRNAs first and then all proteins.
Both groups follow gene declaration order, so the state vector is
`[m_X, m_Y, m_R, p_X, p_Y, p_R]`. The reporter is the sixth state, `p_R`.

Transcription makes mRNA, translation makes protein, and both decay. The
control variable of a gene is the probability that its promoter is in a
state that can transcribe; the supplied `control(...)` function computes the
control variable from the promoter states of the gene and the regulator
proteins. 

The balances of all mRNAs and proteins can be written __exactly__
(without Taylor expansions) in state-space form: the rate of change of the
state equals a state matrix times the state, plus an input matrix times the
control variables. The state matrix depends on the state and the time.

Concentrations are in nM and times are in hours. The
[model notes](../data/README.md) give the equations, the two matrices, the
zero-order hold, and the parameter units, ranges, and sources.

Every number the model uses lives in a file in `data/`, never in the code.
The code you generate holds the structure of the circuit and reads every
number from the circuit model when it runs.

## Setup

This is the Advanced (5800) track. The Advanced track contains every task of
the Standard (4800) track, plus the text front end in Part 4.
Use Julia `1.12.7`. In VS Code, open the folder that you extracted from the
practicum release, which contains [Project.toml](../Project.toml). Change
[TRACK.txt](../TRACK.txt) from `4800` to `5800`, so that the checker grades
the Advanced track, then open a terminal in that folder and run these
commands.

```bash
julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. check_submission.jl
```

The first command installs the packages. The second command runs the
checker, which writes `results/Report.md`. The first time you run the
checker, it takes a few minutes while Julia compiles the packages. The report
lists the checks for each part and the percentage of the code that is
complete. Every check fails on the starter code. Run the checker again
whenever you want to see which checks pass.

Write your code in [src/Standard.jl](../src/Standard.jl) and
[src/Advanced.jl](../src/Advanced.jl), and write your answers in
[responses/Advanced.md](../responses/Advanced.md). Do not edit any other
files. You may put helper functions in new files under `src/` and include
them from `src/Standard.jl` or `src/Advanced.jl`. Keep the supplied
docstrings, and document each helper function you add. The TODO comments in
each function list its steps.

The [worked-example ZIP](https://github.com/varnerlab/CHEME-4800-5800-Practicum-Fall-2026/releases/download/practicum-cheme-4800-5800-2026-examples.1/CHEME-4800-5800-Practicum-Fall-2026-example.zip) shows how to implement the functions in `src/Standard.jl` and `src/Advanced.jl` on a three-gene circuit with reporter G.

## The input files

The model generation system reads its inputs from the files in the `data/`
folder.

* The [baseline.toml](../data/baseline.toml) and
  [feedback.toml](../data/feedback.toml) files list the genes in declaration
  order, name the reporter, and give one `[[edges]]` table per edge. The
  [reporter.toml](../data/reporter.toml) file describes the one-gene circuit,
  which has only gene R.
* The [baseline.txt](../data/baseline.txt) and
  [feedback.txt](../data/feedback.txt) files describe the baseline and
  feedback circuits in sentences, one statement per line. The
  [grammar.toml](../data/grammar.toml) file holds the parse table of those
  sentences.
* The [parameters.toml](../data/parameters.toml) file gives the shared values
  of the cell-free reaction, the gene parameters, the edge parameters, and the
  translation half-life for every circuit. The edge in which Y represses X
  holds untuned starting values, which you will tune in Part 3. The file also
  holds the parameters of the edge in which R represses R, for Question 4.
* The [run.toml](../data/run.toml) file gives the initial concentrations, the
  duration, the time step, and the comparison steps: the zero-order hold
  steps that the demo compares with the supplied Tsit5 solver, a
  high-accuracy Runge–Kutta solver.
* The [estimation.toml](../data/estimation.toml) file gives the settings of
  simulated annealing and the bounds of the edge to tune.
* The [measurements.csv](../data/measurements.csv) file holds the plate
  reader's measurements of the reporter in the feedback circuit.

## Part 1 — Build the circuit model

Complete the `build(MyCellFreeCircuitModel, circuit_file, parameter_file)`
method in [src/Standard.jl](../src/Standard.jl).

This `build(...)` method combines the wiring in a circuit file, such as
`feedback.toml`, with the numbers in `parameters.toml`, and returns the
circuit model. Parts 2 and 3 use the circuit model to generate the controls,
simulate the circuit, and tune the feedback edge.

The TODO comments in the `build(...)` method name the supplied helper
functions in [Compute.jl](../src/Compute.jl). The helpers that read TOML
fields check each value and throw an `ArgumentError` that names a missing or
invalid field. A Gibbs energy can be negative, so pass `lower=-Inf` to the
`read_number(...)` helper when you read `leak_dG` and each edge `dG`. Pass
`positive=true` for every other number, because a zero value, such as a zero
decay constant, would make the state matrix singular.

The supplied `build(Type, data)` methods in [Factory.jl](../src/Factory.jl)
create the gene, edge, and circuit models from the types in
[Types.jl](../src/Types.jl). Throw an `ArgumentError` for a duplicate gene or
edge, an undeclared gene, or an edge that has no parameters in
`parameters.toml`. Name the offending gene in the message, for example
`Duplicate gene R`.

## Part 2 — Generate the controls and simulate with the zero-order hold

In this part, your program will __generate Julia source code__ that computes
the control variables of the circuit, and then simulate the circuit with a
zero-order hold. Complete these functions in
[src/Standard.jl](../src/Standard.jl).

1. **The `generate(circuit)` function** takes the circuit model from your
   `build(...)` method and returns a string of Julia source code. The checker
   saves the string as a file named `GeneratedModel.jl` and loads that file
   to simulate the circuit.

   The source code defines three things, and nothing else:

   - the constant `STATE_LABELS`, the state names in the order of the state
     vector, such as `["m_R", "p_R"]` for the one-gene circuit;
   - the constant `REPORTER_INDEX`, the position of the reporter protein in
     the state vector, such as `2` for the one-gene circuit;
   - the function `controls!(u, x, P)`, which reads the state vector `x` and
     the circuit model `P` and writes the control variable of each gene into
     `u`.

   When your `generate(...)` function writes the `controls!(...)` function,
   follow these rules:

   - For each gene, write one line that stores the result of the supplied
     `control(...)` function in `u[j]`, where `j` is the position of the gene
     in declaration order. Pass the promoter states of the gene to the
     `control(...)` function in the form that the
     [model notes](../data/README.md) give:

     - first the leak state, which can transcribe with no protein bound;
     - then one state for each protein that regulates the gene, with that
       protein bound to the promoter.

     For gene X in the feedback circuit, the states are the leak state and
     the state with protein Y bound.

   - Never write a parameter value into the source code. Write a field of
     the circuit model `P` instead, such as `P.genes[1].leak_weight` or
     `P.edges[2].K`, where `2` is the position of the edge in
     `circuit.edges`. A check changes every number in `parameters.toml` and
     expects the same source code.
   - In the generated code, call only the `control(...)` function and
     Julia’s built-in functions. The generated file is loaded in a separate
     module, so the generated code cannot call the functions in
     `src/Standard.jl`.

   To check your `generate(...)` function, compare two files for the
   one-gene circuit in [reporter.toml](../data/reporter.toml):

   - The file
     [examples/onegene/GeneratedModel.jl](../examples/onegene/GeneratedModel.jl)
     holds the correct output.
   - The file `results/onegene/GeneratedModel.jl` holds your output. The
     checker writes this file each time it runs, once your `build(...)`
     method works.

   In VS Code, right-click one file and choose Select for Compare, then
   right-click the other file and choose Compare with Selected. Your comments
   can differ, but your definitions must do the same thing.

2. **The `statematrix!(A, x, t, circuit)` function** fills the state matrix
   `A`, and **the `inputmatrix(circuit)` function** returns the input matrix
   `B` of the state-space form in the [model notes](../data/README.md).

   - The state matrix holds the decay constants and the translation rate of
     each gene per unit of its mRNA. Use the supplied `tlconstants(...)`
     function from [Compute.jl](../src/Compute.jl) for the translation rates.
     Write every entry of `A`, including the zeros, because the matrix that
     is passed in can still hold old values.
   - The input matrix holds the transcription limit of each gene, from the
     supplied `txlimit(...)` function.

3. **The zero-order hold.** Complete the `build` method and the `_solve`
   method of `MyZeroOrderHoldAlgorithm` in the same way as the supplied
   `MyTsit5Algorithm` type, whose `build` method is in
   [Factory.jl](../src/Factory.jl) and whose `_solve` method is in
   [Solve.jl](../src/Solve.jl). The `build` method must throw an
   `ArgumentError` that names `step` unless the step is finite and positive.
   The supplied `solve(problem, algorithm)` function checks the duration and
   the step, and then calls your `_solve` method.

   Compute the input matrix once, before the first step. The transcription
   limits in the input matrix do not depend on the state, because the gene
   concentrations do not change during a run. The translation rates in the
   state matrix do depend on the mRNA concentrations and the time, so at the
   start of each step:

   1. Compute the state matrix and the control variables at the current
      state and time.
   2. Recompute both discrete matrices, called `Abar` and `Bbar` in the
      [model notes](../data/README.md). Both discrete matrices are computed
      from the state matrix, so `Bbar` changes at every step even though the
      input matrix does not.
   3. Advance the state with `Abar` and `Bbar`, as in the zero-order hold
      derivation in week 14 (L14a, "The Zero-Order Hold Discretization").

## Part 3 — Tune the feedback parameters with simulated annealing

The transcription and translation parameters come from the cell-free study of
Adhikari et al. (2020). The edge parameters depend on the circuit, so they
must be estimated for each new circuit. You will tune the Gibbs energy `dG`
and the half-binding level `K` of the edge in which Y represses X, so that the
simulated reporter fits the measurements. The supplied code builds the
estimation problem, which holds the measurements, the starting values of the
edge from `parameters.toml`, the bounds on the edge from `estimation.toml`,
and your `loss(...)` function as its objective. Complete these functions in
[src/Standard.jl](../src/Standard.jl).

1. **The `loss(problem, x)` function** sets the feedback edge to
   `x = [dG, log10(K)]` and simulates the feedback circuit with your
   zero-order hold. For each measurement, divide the difference between the
   simulated reporter at the time of that measurement and the measurement by
   the largest measurement, and square the result. The loss is the sum of
   these squares. Set the edge on a copy of `problem.problem`, the circuit
   problem, so that every call of the `loss(...)` function starts from the
   same circuit.

2. **Simulated annealing.** Complete the `build` method and the `_solve`
   method of `MySimulatedAnnealingAlgorithm`, in the same way as the
   zero-order hold in Part 2.

   - The `build(MySimulatedAnnealingAlgorithm, data)` method takes the six
     settings in the `[annealing]` table of `estimation.toml`, checks each
     setting, and returns a `MySimulatedAnnealingAlgorithm` that holds the
     settings. When a setting is invalid, throw an `ArgumentError` whose
     message names the setting as written in `estimation.toml`, such as
     `cooling_factor`. When the initial temperature is not above the final
     temperature, name `initial_temperature`.
   - The `_solve(problem, algorithm)` method searches for the point `x` with
     the smallest loss. Start at `problem.start` and at the initial
     temperature. At each temperature, try a fixed number of candidates, set
     by `candidates` in `estimation.toml`, one at a time:

     1. Draw a candidate by adding `step_size` times a vector of standard
        normal random numbers to the current point. Draw again until the
        candidate lies inside the bounds `problem.lower` and `problem.upper`.
     2. Compute the loss of the candidate with
        `problem.objective(problem, candidate)`. Move to the candidate if its
        loss is not higher than the loss of the current point. If its loss is
        higher, move to the candidate with the probability that the docstring
        of the `_solve(...)` method gives, as in Task 3 of the simulated
        annealing example in week 9 (L9c).
     3. Keep the best point found so far.

     After the candidates at one temperature, multiply the temperature by the
     cooling factor. Stop when the temperature falls below the final
     temperature, and return the best point and its loss. Compute every loss
     with `problem.objective(...)`, not with a direct call to your `loss(...)`
     function, because the checks also run your search on test functions
     with known minima.
   - Draw every random number from one generator, seeded with the `seed` in
     `estimation.toml`.

## Part 4 — Compile a circuit from text

Your team describes new circuits in sentences, such as the statements in
`feedback.txt`. In this part, you will write a front end that translates a
text circuit file into TOML in the format of `feedback.toml`. The supplied
code saves the TOML in a file and passes that file to your `build(...)`
method.

A text circuit file holds one statement per line. Each statement has one of
these forms and ends with a period.

| Statement | What to record |
| --- | --- |
| `Gene NAME.` | A gene declaration. |
| `Reporter NAME.` | The reporter gene. |
| `Protein SOURCE activates gene TARGET.` or `Gene TARGET is activated by protein SOURCE.` | An edge with effect `activates`. |
| `Protein SOURCE represses gene TARGET.` or `Gene TARGET is repressed by protein SOURCE.` | An edge with effect `represses`. |

Keywords, such as `Gene` and `activates`, are case insensitive, and gene
names are case sensitive. A name starts with an ASCII letter and can continue
with ASCII letters, digits, or underscores. A keyword cannot be a name.

Complete these three functions in [src/Advanced.jl](../src/Advanced.jl).
Do not use regular expressions. A check scans your code for regex literals
and for calls to `Regex`, `match`, and `eachmatch`.

1. **The `tokenize(line, location)` function** takes one statement and
   returns its words and its period, called tokens, in a `MyQueue{MyToken}`.
   For example, `Gene X.` gives the three tokens `GENE`, `NAME`, and
   `PERIOD`.
2. **The `parsestatement(tokens, start, table, location)` function** takes
   the tokens of one statement, checks them against the parse table in
   `grammar.toml` with a `MyStack{String}`, and returns a record of the
   statement. For `Gene X.`, the record is
   `Dict("statement" => "gene", "name" => "X")`.
3. **The `normalize(text_file, parameter_file)` function** takes the path of
   a text circuit file, reads the file with the supplied `parsecircuit(...)`
   function, and returns the circuit as a TOML string in the format of
   `feedback.toml`.

The same file holds two supplied functions. Do not edit them. Your
`parsestatement(...)` function ends by calling the `statement_record(matched)`
function, which turns the matched tokens of the statement into its record.
The `parsecircuit(path)` function takes the path of a text
circuit file, such as `data/feedback.txt`, passes each line to your
`tokenize(...)` and `parsestatement(...)` functions, and returns the gene
names, the reporter name, and the regulatory edges.

The docstring of each function describes its arguments and the errors that
the function must throw, and the TODO comments in each function list the
steps. 

The [Part 4 example](../examples/Part4.md) follows the statement
`Gene R is activated by protein X.` through the `tokenize(...)` and
`parsestatement(...)` functions, one step at a time.

## Run the demo

Once every check passes, the checker also runs the demo and adds a Demo
section to `results/Report.md`. The demo fits the feedback edge and writes
the fitted parameters to `results/parameters-fitted.toml`. The demo then
compiles `baseline.txt` and `feedback.txt` with your front end, and
simulates the baseline and feedback circuits with the fitted parameters for
the duration in `run.toml`.

Next, the demo simulates both circuits with your zero-order hold at each
comparison step in `run.toml`, and compares each result with the supplied
Tsit5 solver. Last, the demo compiles `feedback.toml` and compares its
reporter with the reporter of `feedback.txt`.

The Demo section of the report gives:

- the fitted `dG` and `K` and the final loss;
- the peak reporter concentration of each circuit and the time of that peak;
- the largest reporter difference between the zero-order hold and Tsit5,
  sampled every half hour, at each comparison step;
- the largest reporter difference between the text and TOML descriptions of
  the feedback circuit. A correct front end gives `0` nM.

The demo also writes these outputs in `results/`:

- the file `reporter.csv`, which holds the reporter trajectories of both
  circuits;
- the file `residuals.csv`, which holds the measurements, the fitted
  reporter, and the residuals;
- the file `reporter.svg`, which plots both circuits with the measurements;
- the folders `baseline` and `feedback`, which hold the TOML that your front
  end produced and the generated model of each circuit;
- the folder `structured`, which holds the generated model of
  `feedback.toml`.

Use the reporter peaks and the plot to answer Question 1, the zero-order hold
differences to answer Question 2, and the fitted values and the residuals to
answer Question 3 in [responses/Advanced.md](../responses/Advanced.md).

## Question 4 — Add negative autoregulation

We'll explore negative autoregulation by adding the edge in which protein R
represses gene R to the feedback circuit. You will not change any code or any
file in `data/` for this question. Your model generation system compiles and
simulates the new circuit from a new circuit file, and `parameters.toml`
already holds the parameters of the new edge.

1. In the terminal, copy the feedback circuit to a new file in the
   assignment folder:

   ```bash
   cp data/feedback.txt autoregulation.txt
   ```

   Open `autoregulation.txt` in VS Code, add this sentence as a new line at
   the end of the file, and save the file:

   ```text
   Gene R is repressed by protein R.
   ```

2. Fit the feedback edge:

   ```bash
   julia --startup-file=no --project=. runpracticum.jl --fit
   ```

   This command writes `results/prototype/parameters-fitted.toml`, a copy of
   `parameters.toml` with the fitted `dG` and `K` of the feedback edge. The
   copy keeps the parameters of the edge in which R represses R.

3. Simulate the new circuit with the fitted parameters:

   ```bash
   julia --startup-file=no --project=. runpracticum.jl autoregulation.txt results/prototype/parameters-fitted.toml data/run.toml
   ```

   This command takes a circuit file, a parameter file, and a run file, in
   that order. Your front end compiles the sentences to TOML first. The
   command prints the peak reporter concentration and its time, and writes the
   TOML that your front end produced, the generated model, and the reporter
   trajectory to `results/prototype/`. In
   `results/prototype/GeneratedModel.jl`, gene R now has a third promoter
   state, with protein R bound.

4. Compare the peak from step 3 with the peak of the feedback circuit in the
   Demo section of `results/Report.md`, and answer Question 4 in
   [responses/Advanced.md](../responses/Advanced.md).

To simulate a circuit of your own, write a circuit file in sentences or in
the form of `feedback.toml`, add the parameters of every new gene and edge to
a copy of the parameter file, and pass those two files in place of
`autoregulation.txt` and the fitted parameter file in step 3.

## Check and submit

After you write your answers, run the checker again with the second command
in Setup. The checker confirms that all four written answers are present and
records the results and the file hashes in `MANIFEST.txt`. When the code is
complete, the demo runs, and every answer is present, the file
`MANIFEST.txt` contains the line `Ready: true`.

The teaching team grades the submission with the [rubric](../RUBRIC.md). To
submit your work, ZIP the whole practicum folder, including `results/` and
`MANIFEST.txt`, and upload the ZIP to Canvas. The Canvas assignment gives the
deadline and revision policy.

## Sources

The Simplified English Modeling Language (SEML) uses a grammar and a compiler
to turn human-readable circuit descriptions into executable models. The
supplied simulation uses simplified balances from the cell-free study by
Adhikari et al. (2020), which used JuGRN to generate its model equations.
[Model equations and parameter notes](../data/README.md) ·
[Adhikari et al. (2020)](https://doi.org/10.3389/fbioe.2020.539081) ·
[JuGRN](https://github.com/varnerlab/JuGRN-Generator) ·
[SEML paper](https://doi.org/10.1016/j.ifacol.2019.12.246)
