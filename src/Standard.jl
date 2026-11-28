"""
    build(MyCellFreeCircuitModel, circuit_file::AbstractString, parameter_file::AbstractString) -> MyCellFreeCircuitModel

Read a TOML circuit and its parameters, and build the circuit model.

### Arguments
- `circuit_file` holds the gene names in declaration order, the reporter
  name, and one `[[edges]]` table per edge.
- `parameter_file` holds the shared values of the cell-free reaction, the gene
  parameters, the edge parameters, and the translation half-life.

### Returns
A circuit model. Gene `i` in the declaration order has index `i`. The
reporter and the source and target of every edge are stored as gene
indices. Each gene also carries its four derived kinetic values, and each
edge carries the weight of the promoter state it becomes. The input files
are read only.

### Errors
Throw `ArgumentError` for a duplicate gene or edge, an undeclared gene, an
invalid edge record, or a missing or invalid parameter. The message names
the offending gene or field. Invalid TOML syntax raises a TOML parser error.
"""
function build(
    modeltype::Type{MyCellFreeCircuitModel},
    circuit_file::AbstractString,
    parameter_file::AbstractString,
)::MyCellFreeCircuitModel
    # TODO: Read the circuit and parameter files with TOML.parsefile.
    # TODO: Read the [parameters] table with build(MyCellFreeResourceModel, table) from Factory.jl.
    # TODO: Assign every gene its declaration index before looking up the reporter or any edge.
    # TODO: Read and check each field with required, read_name, read_number, and edge_key from Compute.jl.
    # TODO: A Gibbs energy can be negative, so read leak_dG and each edge dG with lower=-Inf.
    # TODO: Read every other number with positive=true. A zero decay constant, for example, would make the state matrix singular.
    # TODO: Derive each gene's kinetic values with kinetics, and turn each Gibbs energy into a weight with weight.
    # TODO: Create each gene and edge with the named-tuple build methods in Factory.jl.
    # TODO: Return the circuit with its genes, edges, reporter index, translation half-life, and resource model.
    error("Complete the build function in src/Standard.jl");
end

"""
    generate(circuit::MyCellFreeCircuitModel) -> String

Generate Julia source code for the controls of a circuit model.

### Arguments
- `circuit` holds the gene and edge models and the reporter index.

### Returns
A string of Julia source code that defines `STATE_LABELS`, `REPORTER_INDEX`,
and `controls!(u, x, P)`. The state vector lists all mRNAs and then all
proteins, each group in gene declaration order. `controls!` writes the
control variable of each gene into `u` by calling the supplied `control`
function with the gene's promoter states. The source holds the structure of
the circuit and no parameter value: every number is read from the circuit
model `P` when `controls!` runs. The circuit is read only, and `generate`
does not write a file.
"""
function generate(circuit::MyCellFreeCircuitModel)::String
    # TODO: Write STATE_LABELS (all mRNA labels, then all protein labels) and REPORTER_INDEX, as in examples/onegene/GeneratedModel.jl.
    # TODO: Write the docstring and the first line of controls!(u, x, P), and take a view of the protein block of x.
    # TODO: For each gene, write u[j] = control(proteins, states), with the leak state first and then one state per edge into the gene.
    # TODO: Write each number as a field of P, for example P.genes[1].leak_weight or P.edges[2].K, never as a literal.
    # TODO: Write only the structure as literals: whether a state is active, and the gene index of the protein it binds.
    # TODO: Use the edge's position in circuit.edges for e in P.edges[e], and add a trailing comma to a one-entry tuple.
    error("Complete the generate function in src/Standard.jl");
end

"""
    statematrix!(A::Matrix{Float64}, x::AbstractVector{Float64}, t::Float64, circuit::MyCellFreeCircuitModel) -> Nothing

Fill the state matrix of the exact state-space form `dx/dt = A(x, t) x + B u`.

### Arguments
- `A` is a `2N x 2N` matrix that this method overwrites entirely.
- `x` is the state (nM) in state-label order, and `t` is the time (h).
- `circuit` holds the gene models and the translation half-life.

### Effects
Write `-mrna_decay` and `-protein_decay` on the diagonal, and the translation
rate per unit of the gene's own mRNA, times the translation control, in row
`N + j`, column `j`. Every other entry is zero. Return `nothing`.
"""
function statematrix!(A::Matrix{Float64}, x::AbstractVector{Float64}, t::Float64,
                      circuit::MyCellFreeCircuitModel)::Nothing
    # TODO: Set every entry of A to zero first with fill!.
    # TODO: Compute the translation control w, which halves over each translation half-life.
    # TODO: For each gene j, put -mrna_decay at A[j, j] and -protein_decay at A[N + j, N + j].
    # TODO: Get the translation constants of gene j with tlconstants, and add each coefficient times its mRNA to the offset.
    # TODO: Put w times the numerator divided by that denominator at A[N + j, j]. The zero-order hold derivation in week 14 (L14a) uses this A.
    error("Complete the statematrix! function in src/Standard.jl");
end

"""
    inputmatrix(circuit::MyCellFreeCircuitModel) -> Matrix{Float64}

Return the input matrix `B` of the state-space form `dx/dt = A(x, t) x + B u`.

### Returns
A `2N x N` matrix with the transcription limit of gene `j` in row `j`, column
`j`, and zeros elsewhere. The controls set transcription, so the protein rows
are zero.
"""
function inputmatrix(circuit::MyCellFreeCircuitModel)::Matrix{Float64}
    # TODO: Start from a 2N x N matrix of zeros.
    # TODO: Put the transcription limit of gene j, from txlimit, at row j and column j.
    error("Complete the inputmatrix function in src/Standard.jl");
end

"""
    MyZeroOrderHoldAlgorithm <: AbstractSimulationAlgorithm

The zero-order hold. `step` is the integration step (h). Over each step the
state matrix and the control variables are held at their values at the start
of the step.
"""
struct MyZeroOrderHoldAlgorithm <: AbstractSimulationAlgorithm
    step::Float64 # the integration step (h); the zero-order hold holds A and u over each step
end

"""
    build(MyZeroOrderHoldAlgorithm, data::NamedTuple) -> MyZeroOrderHoldAlgorithm

Build the zero-order hold from `data.step` (h).

### Errors
Throw `ArgumentError` naming `step` unless the step is finite and positive.
"""
function build(modeltype::Type{MyZeroOrderHoldAlgorithm}, data::NamedTuple)::MyZeroOrderHoldAlgorithm
    # TODO: Copy the pattern of the supplied build(MyTsit5Algorithm, data) in src/Factory.jl.
    # TODO: Throw an ArgumentError that names step unless data.step is finite and positive.
    # TODO: Return modeltype(data.step).
    error("Complete the build function for MyZeroOrderHoldAlgorithm in src/Standard.jl");
end

"""
    _solve(problem::MyCircuitProblemModel, algorithm::MyZeroOrderHoldAlgorithm) -> Tuple{Vector{Float64},Matrix{Float64}}

Simulate a circuit problem with the zero-order hold.

### Returns
The sample times (h), from zero to the duration at every step, and the state
matrix (nM), one column per sample time. At each step, column `k + 1` is
`Abar * x + Bbar * u`, where `A` is the state matrix at the state and time at
the start of the step, `Abar = exp(A * step)`, `Bbar = A \\ ((Abar - I) * B)`,
and `u` holds the control variables at the start of the step.
"""
function _solve(problem::MyCircuitProblemModel, algorithm::MyZeroOrderHoldAlgorithm)::Tuple{Vector{Float64},Matrix{Float64}}
    # TODO: Read the supplied _solve for MyTsit5Algorithm in src/Solve.jl; solve has already checked the duration and the step.
    # TODO: Build B once with problem.inputmatrix, and allocate A, u, the sample times, and a 2N x (count + 1) state matrix.
    # TODO: Put problem.initial in the first column.
    # TODO: At each step, fill A with problem.statematrix! and u with problem.controls! at the state and time at the start of the step.
    # TODO: Compute Abar = exp(A * step) and Bbar = A \ ((Abar - I) * B), as in the zero-order hold derivation in week 14 (L14a).
    # TODO: Write Abar * x + Bbar * u into the next column, and return the times and the states.
    error("Complete the _solve function for MyZeroOrderHoldAlgorithm in src/Standard.jl");
end

"""
    loss(problem::MyEstimationProblemModel, x::AbstractVector{Float64}) -> Float64

Measure how far the model with the edge values `x` lies from the measurements.

### Arguments
- `problem` holds the circuit problem, the position of the edge being fit, the
  measurement times (h) and measurements (nM), and the zero-order hold step (h).
- `x` is `[dG, log10(K)]`, with `dG` in kJ/mol and `K` in nM.

### Returns
The sum over the measurement times of the square of the difference between
the simulated reporter and the measurement, with each difference divided by
the largest measurement before it is squared. The problem is read only: the method changes a copy.
"""
function loss(problem::MyEstimationProblemModel, x::AbstractVector{Float64})::Float64
    # TODO: Make trial = deepcopy(problem.problem), so the problem keeps its values for the next call.
    # TODO: Set the fitted edge of trial.circuit with the supplied setedge!(trial.circuit, problem.edge, x).
    # TODO: Simulate trial with solve and MyZeroOrderHoldAlgorithm(problem.step).
    # TODO: For each measurement time t, read the reporter row trial.reporter in column round(Int, t / problem.step) + 1.
    # TODO: Divide each difference from the measurement by the largest measurement, square it, and add up the squares.
    error("Complete the loss function in src/Standard.jl");
end

"""
    MySimulatedAnnealingAlgorithm <: AbstractEstimationAlgorithm

The settings of simulated annealing: the initial and final temperatures, the
cooling factor, the number of candidates tried at each temperature, the step
size of a candidate in search coordinates, and the seed of the random number
generator.
"""
mutable struct MySimulatedAnnealingAlgorithm <: AbstractEstimationAlgorithm
    initial_temperature::Float64 # the starting temperature T0
    final_temperature::Float64   # stop when the temperature falls below this
    cooling_factor::Float64      # multiply T by this after each temperature
    candidates::Int              # candidates tried at each temperature
    step_size::Float64           # eta: a candidate is the current point plus eta times randn
    seed::Int                    # seed of the random number generator
end

"""
    build(MySimulatedAnnealingAlgorithm, data::NamedTuple) -> MySimulatedAnnealingAlgorithm

Build simulated annealing from the `[annealing]` settings.

### Errors
Throw `ArgumentError` naming the setting unless every value is finite, the
initial temperature is above the final temperature, the final temperature is
positive, the cooling factor lies strictly between zero and one, at least one
candidate is tried at each temperature, and the step size is positive.
"""
function build(modeltype::Type{MySimulatedAnnealingAlgorithm}, data::NamedTuple)::MySimulatedAnnealingAlgorithm
    # TODO: Copy the pattern of the supplied build(MyTsit5Algorithm, data) in src/Factory.jl.
    # TODO: Check each setting in turn. When one is invalid, throw an ArgumentError whose message contains its name as written in estimation.toml, such as cooling_factor.
    # TODO: When the initial temperature is not above the final temperature, name initial_temperature.
    # TODO: Return modeltype with the six settings in the order of the struct fields.
    error("Complete the build function for MySimulatedAnnealingAlgorithm in src/Standard.jl");
end

"""
    _solve(problem::MyEstimationProblemModel, algorithm::MySimulatedAnnealingAlgorithm) -> NamedTuple

Minimize the objective of an estimation problem with simulated annealing.

### Returns
A named tuple with `x`, the best point found in search coordinates, and
`loss`, the objective there. At each temperature the method tries the given
number of random candidates near the current point, accepts every downhill
move and an uphill move with probability `exp(-ΔP / T)`, and keeps the best
point seen. Then it cools, until the temperature falls below the final
temperature.
"""
function _solve(problem::MyEstimationProblemModel, algorithm::MySimulatedAnnealingAlgorithm)::NamedTuple
    # TODO: Follow Task 3 of the simulated annealing example in week 9 (L9c), with a fixed number of candidates per temperature.
    # TODO: Make one generator, rng = Xoshiro(algorithm.seed), and draw every random number from it.
    # TODO: Start at problem.start, and evaluate each point with problem.objective(problem, x).
    # TODO: Draw a candidate as the current point plus algorithm.step_size * randn(rng, length(x)), and redraw it until it lies inside problem.lower and problem.upper.
    # TODO: Accept a downhill move, and an uphill move when rand(rng) < exp(-ΔP / T). Keep the best point seen.
    # TODO: After the candidates at one temperature, multiply T by the cooling factor; stop when T falls below the final temperature.
    # TODO: Return (x=best, loss=best_loss).
    error("Complete the _solve function for MySimulatedAnnealingAlgorithm in src/Standard.jl");
end
