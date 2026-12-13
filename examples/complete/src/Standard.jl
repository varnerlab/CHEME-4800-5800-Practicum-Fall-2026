"""
    edge_sort_key(edge::MyRegulatoryEdgeModel) -> Tuple{Int,Int,String}

Return the key that orders edges by target, source, and effect.

### Arguments
- `edge` is a built edge model with gene indices.

### Returns
The target index, source index, and effect, in that order.
"""
function edge_sort_key(edge::MyRegulatoryEdgeModel)::Tuple{Int,Int,String}
    # Compare target indices first, then source indices, then effects -
    return (edge.target, edge.source, edge.effect)
end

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
    # Keep the wiring and the parameters in separate files so circuit variants can share parameters -
    input = TOML.parsefile(circuit_file)
    parameters = TOML.parsefile(parameter_file)

    # Read the gene names in declaration order -
    labels = required(input, "genes", "circuit")
    if !(labels isa AbstractVector) || isempty(labels)
        throw(ArgumentError("genes must be a nonempty array"))
    end
    # Validate each name before using the name as a dictionary key -
    names = String[]
    for position in eachindex(labels)
        push!(names, read_name(labels[position], "gene $position"))
    end

    # Assign every gene index before resolving the reporter and the edges -
    index = Dict{String,Int}()
    for position in eachindex(names)
        name = names[position]
        if haskey(index, name)
            throw(ArgumentError("Duplicate gene $name"))
        end
        index[name] = position
    end
    # Look up the reporter in the completed index of declared genes -
    reporter = read_name(required(input, "reporter", "circuit"), "reporter")
    if !haskey(index, reporter)
        throw(ArgumentError("Unknown reporter $reporter"))
    end

    # Read the values of the reaction that every gene shares -
    resources = build(MyCellFreeResourceModel,
                      required(parameters, "parameters", "parameter file"))

    # Build the gene models in declaration order -
    gene_parameters = required(parameters, "genes", "parameter file")
    genes = MyGeneModel[]
    for name in names
        # Read the lengths used to compute transcription and translation limits -
        values = required(gene_parameters, name, "gene parameters")
        gene_length = read_number(values, "length_of_gene_in_nt", name; positive=true)
        protein_length = read_number(values, "length_of_protein_in_aa", name; positive=true)
        # The shared values and the two lengths fix this gene's kinetic limits -
        limits = kinetics(resources, gene_length, protein_length)
        # A Gibbs energy is negative for a state more likely than the empty promoter -
        leak_dG = read_number(values, "leak_dG", name; lower=-Inf)
        # Give the gene factory its fields by name, including the weight of the leak state -
        data = (name=name,
                gene_concentration=read_number(values, "gene_concentration", name; positive=true),
                length_of_gene_in_nt=gene_length,
                length_of_protein_in_aa=protein_length,
                leak_dG=leak_dG,
                leak_weight=weight(leak_dG, resources.temperature),
                mrna_decay=read_number(values, "mrna_decay", name; positive=true),
                protein_decay=read_number(values, "protein_decay", name; positive=true),
                Vmax_X=limits.Vmax_X, tau_X=limits.tau_X,
                Vmax_L=limits.Vmax_L, tau_L=limits.tau_L)
        push!(genes, build(MyGeneModel, data))
    end

    # Index the edge parameters by source, target, and effect -
    edge_parameters = Dict{Tuple{String,String,String},Any}()
    for row in get(parameters, "edges", [])
        key = edge_key(row, "edge parameters")
        if haskey(edge_parameters, key)
            throw(ArgumentError("Duplicate edge parameters for $key"))
        end
        edge_parameters[key] = row
    end

    # Resolve each circuit edge and allow at most one edge per ordered pair of genes -
    edges = MyRegulatoryEdgeModel[]
    seen = Set{Tuple{String,String}}()
    for row in get(input, "edges", [])
        source, target, effect = edge_key(row, "circuit edge")
        for name in (source, target)
            if !haskey(index, name)
                throw(ArgumentError("Unknown regulator or target $name"))
            end
        end
        # Reserve this ordered pair so a second edge cannot connect it again -
        pair = (source, target)
        if pair in seen
            throw(ArgumentError("Duplicate edge $source to $target"))
        end
        push!(seen, pair)
        # Look up the parameter row for this particular edge and effect -
        key = (source, target, effect)
        if !haskey(edge_parameters, key)
            throw(ArgumentError("Missing parameters for edge $key"))
        end
        values = edge_parameters[key]
        # A Gibbs energy is negative for a state more likely than the empty promoter -
        edge_dG = read_number(values, "dG", "edge $key"; lower=-Inf)
        # Give the edge factory a named tuple with gene indices and binding parameters -
        data = (source=index[source], target=index[target], effect=effect,
                K=read_number(values, "K", "edge $key"; positive=true),
                n=read_number(values, "n", "edge $key"; positive=true),
                dG=edge_dG,
                weight=weight(edge_dG, resources.temperature))
        push!(edges, build(MyRegulatoryEdgeModel, data))
    end

    # Sort the edges so the generated code does not depend on the order of the input file -
    sort!(edges; by=edge_sort_key)
    # Pass the finished gene and edge models to the circuit factory by field name -
    half_life = read_number(parameters, "translation_half_life", "parameter file"; positive=true)
    data = (genes=genes, edges=edges, reporter=index[reporter],
            translation_half_life=half_life, resources=resources)
    return build(modeltype, data)
end

"""
    promoter_states(circuit::MyCellFreeCircuitModel, target::Int) -> Tuple{String,String}

Write the promoter states of one gene as Julia source code, with every number
read from the circuit model `P`.

### Arguments
- `circuit` holds the gene and edge models.
- `target` is the gene index of the regulated gene.

### Returns
The tuple of promoter states in the form `control` expects, and a comment that
names them. The leak state comes first and binds nothing. Each edge into the
gene adds one state: `(P.edges[e].weight, active, ((source, P.edges[e].K,
P.edges[e].n),))`, where `e` is the edge's position in `circuit.edges`. Only
the structure is written as literals: whether a state is active, and which
gene's protein it binds.
"""
function promoter_states(circuit::MyCellFreeCircuitModel, target::Int)::Tuple{String,String}
    # The leak state transcribes the gene with no regulator bound -
    states = String["(P.genes[$target].leak_weight, true, ())"]
    names = String["the leak state"]
    # Visit the regulating edges in the same order as their entries in the circuit -
    for position in eachindex(circuit.edges)
        edge = circuit.edges[position]
        if edge.target == target
            # Of the protein-bound states, only those with an activator can transcribe -
            active = edge.effect == "activates"
            push!(states, "(P.edges[$position].weight, $active, (($(edge.source), " *
                          "P.edges[$position].K, P.edges[$position].n),))")
            push!(names, "the state with protein $(circuit.genes[edge.source].name) bound ($(edge.effect))")
        end
    end
    # A tuple with one entry needs a trailing comma -
    tuple = "(" * join(states, ", ") * ")"
    if length(states) == 1
        tuple = "(" * states[1] * ",)"
    end
    # Name the states in the same order in the generated comment -
    comment = join(names, ", ", " and ")
    return (tuple, comment)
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
    # The first block of the state vector contains one mRNA per gene -
    gene_count = length(circuit.genes)
    labels = String[]
    for gene in circuit.genes
        push!(labels, "m_" * gene.name)
    end
    # Append the protein block in the same gene order -
    for gene in circuit.genes
        push!(labels, "p_" * gene.name)
    end
    # Quote each label so the generated line is a Julia vector of strings -
    quoted = String[]
    for label in labels
        push!(quoted, "\"" * label * "\"")
    end
    # Write the labels and the reporter protein's position in the second block -
    lines = String[]
    push!(lines, "const STATE_LABELS = [" * join(quoted, ", ") * "]")
    push!(lines, "const REPORTER_INDEX = $(gene_count + circuit.reporter)")
    push!(lines, "")
    # Document the function that students will see in GeneratedModel.jl -
    push!(lines, "\"\"\"")
    push!(lines, "    controls!(u, x, P) -> Nothing")
    push!(lines, "")
    push!(lines, "Write each gene's control into u using state x (nM) and circuit model P.")
    push!(lines, "\"\"\"")
    push!(lines, "function controls!(u::AbstractVector{Float64}, x::AbstractVector{Float64}, P)::Nothing")
    # Take a view so protein 1 in the control calculation is the first protein in x -
    push!(lines, "    # Index the protein block in gene declaration order.")
    push!(lines, "    proteins = view(x, $(gene_count + 1):$(2 * gene_count))")
    # Write one call per target, with the leak state first and one state per regulator -
    for index in 1:gene_count
        states, comment = promoter_states(circuit, index)
        push!(lines, "    # Gene $(circuit.genes[index].name) has $comment.")
        push!(lines, "    u[$index] = control(proteins, $states)")
    end
    # Close the generated function and join the lines into a single source string -
    push!(lines, "    return nothing")
    push!(lines, "end")
    push!(lines, "")
    return join(lines, "\n")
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
    # Clear every entry because the caller reuses A between steps -
    N = length(circuit.genes)
    fill!(A, 0.0)
    # The reaction loses translation activity by half over each translation half-life -
    w = 0.5^(t / circuit.translation_half_life)
    for j in 1:N
        gene = circuit.genes[j]
        # The translation denominator sums the mRNA of every gene drawing on the ribosomes -
        constants = tlconstants(circuit, j)
        denominator = constants.offset
        for i in 1:N
            denominator = denominator + constants.coefficients[i] * x[i]
        end
        # Each molecule decays in its own row, and mRNA j supplies protein j -
        A[j, j] = -gene.mrna_decay
        A[N + j, N + j] = -gene.protein_decay
        A[N + j, j] = w * constants.numerator / denominator
    end
    return nothing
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
    # Allocate one row per state and one column per transcription control -
    N = length(circuit.genes)
    B = zeros(2 * N, N)
    # Control j drives transcription only in the mRNA row of gene j -
    for j in 1:N
        B[j, j] = txlimit(circuit, j)
    end
    return B
end

"""
    MyZeroOrderHoldAlgorithm <: AbstractSimulationAlgorithm

The zero-order hold. `step` is the integration step (h). Over each step the
state matrix and the control variables are held at their values at the start
of the step.
"""
struct MyZeroOrderHoldAlgorithm <: AbstractSimulationAlgorithm
    step::Float64
end

"""
    build(MyZeroOrderHoldAlgorithm, data::NamedTuple) -> MyZeroOrderHoldAlgorithm

Build the zero-order hold from `data.step` (h).

### Errors
Throw `ArgumentError` naming `step` unless the step is finite and positive.
"""
function build(modeltype::Type{MyZeroOrderHoldAlgorithm}, data::NamedTuple)::MyZeroOrderHoldAlgorithm
    # A zero, negative, or infinite step cannot advance the simulation -
    if !isfinite(data.step) || data.step <= 0.0
        throw(ArgumentError("step must be finite and positive, got $(data.step)"))
    end
    # Store the validated integration step in hours -
    return modeltype(data.step)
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
    # Count the steps between the initial state and the end of the run -
    circuit = problem.circuit
    N = length(circuit.genes)
    step = algorithm.step
    count = round(Int, problem.duration / step)
    # The input matrix does not depend on the state, so build it once -
    B = problem.inputmatrix(circuit)
    # Allocate space for the current rates and for one state column at each sample time -
    A = zeros(2 * N, 2 * N)
    u = zeros(N)
    times = zeros(count + 1)
    states = zeros(2 * N, count + 1)
    # Column one holds the initial concentrations at time zero -
    states[:, 1] = problem.initial
    for k in 1:count
        # Read the state and time at the start of step k -
        x = states[:, k]
        t = (k - 1) * step
        times[k] = t
        # Hold the state matrix and the controls at their values at the start of the step -
        problem.statematrix!(A, x, t, circuit)
        problem.controls!(u, x, circuit)
        # Propagate the starting state with the matrix exponential for this step -
        Abar = exp(A * step)
        # Solve for the accumulated effect of the constant input over this step -
        Bbar = A \ ((Abar - I) * B)
        # Add the state and input contributions to get the next column -
        states[:, k + 1] = Abar * x + Bbar * u
    end
    # Pair the final state with the time at the end of the last step -
    times[count + 1] = count * step
    return (times, states)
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
    # Change a copy, so the problem keeps its starting values for the next call -
    trial = deepcopy(problem.problem)
    # Apply the trial Gibbs energy and half-binding level to the selected edge -
    setedge!(trial.circuit, problem.edge, x)
    # Simulate at the step used to locate each measurement in the trajectory -
    _, states = solve(trial, MyZeroOrderHoldAlgorithm(problem.step))
    # Scale by the largest measurement, so the loss does not depend on the units -
    scale = maximum(problem.measurements)
    total = 0.0
    for k in eachindex(problem.times)
        # The measurement at time t is in column t / step + 1 of the states -
        column = round(Int, problem.times[k] / problem.step) + 1
        # Divide the residual by the scale before adding its square -
        difference = (states[trial.reporter, column] - problem.measurements[k]) / scale
        total = total + difference^2
    end
    return total
end

"""
    MySimulatedAnnealingAlgorithm <: AbstractEstimationAlgorithm

The settings of simulated annealing: the initial and final temperatures, the
cooling factor, the number of candidates tried at each temperature, the step
size of a candidate in search coordinates, and the seed of the random number
generator.
"""
mutable struct MySimulatedAnnealingAlgorithm <: AbstractEstimationAlgorithm
    initial_temperature::Float64
    final_temperature::Float64
    cooling_factor::Float64
    candidates::Int
    step_size::Float64
    seed::Int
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
    # The search stops at the final temperature, so it must be a finite positive number -
    if !isfinite(data.final_temperature) || data.final_temperature <= 0.0
        throw(ArgumentError("final_temperature must be finite and positive, got $(data.final_temperature)"))
    end
    # The search cools from the initial temperature, so it must start above the final temperature -
    if !isfinite(data.initial_temperature) || data.initial_temperature <= data.final_temperature
        throw(ArgumentError("initial_temperature must be finite and above final_temperature, got $(data.initial_temperature)"))
    end
    # A cooling factor between zero and one lowers the temperature after each round -
    if !isfinite(data.cooling_factor) || data.cooling_factor <= 0.0 || data.cooling_factor >= 1.0
        throw(ArgumentError("cooling_factor must lie between 0 and 1, got $(data.cooling_factor)"))
    end
    # Each temperature must try at least one candidate -
    if !(data.candidates isa Integer) || data.candidates < 1
        throw(ArgumentError("candidates must be a whole number of at least 1, got $(data.candidates)"))
    end
    # A candidate moves away from the current point only with a positive step size -
    if !isfinite(data.step_size) || data.step_size <= 0.0
        throw(ArgumentError("step_size must be finite and positive, got $(data.step_size)"))
    end
    # The seed starts the random number generator, so it must be a whole number -
    if !(data.seed isa Integer)
        throw(ArgumentError("seed must be a whole number, got $(data.seed)"))
    end
    # Store the six settings in the order of the struct fields -
    return modeltype(data.initial_temperature, data.final_temperature, data.cooling_factor,
                     data.candidates, data.step_size, data.seed)
end

"""
    outside_bounds(candidate, lower, upper) -> Bool

Return true if any coordinate of the candidate lies outside its closed interval.
"""
function outside_bounds(candidate::Vector{Float64}, lower::Vector{Float64}, upper::Vector{Float64})::Bool
    # A single coordinate outside its interval rules out the whole point -
    for i in eachindex(candidate)
        if candidate[i] < lower[i] || candidate[i] > upper[i]
            return true
        end
    end
    # Every coordinate passed the bounds check -
    return false
end

"""
    draw_candidate(rng, current::Vector{Float64}, step_size::Float64, lower::Vector{Float64}, upper::Vector{Float64}) -> Vector{Float64}

Draw a random candidate near `current`, redrawing until it lies inside the bounds.

### Returns
`current + step_size * randn(rng, n)`, the first draw that lies inside
`[lower, upper]` in every coordinate.
"""
function draw_candidate(rng, current::Vector{Float64}, step_size::Float64,
                        lower::Vector{Float64}, upper::Vector{Float64})::Vector{Float64}
    # Draw a displacement for every coordinate from the search's random generator -
    candidate = current + step_size * randn(rng, length(current))
    # Redraw the entire point from the same current point until all coordinates fit -
    while outside_bounds(candidate, lower, upper)
        candidate = current + step_size * randn(rng, length(current))
    end
    return candidate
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
    # One seeded generator makes the search repeatable -
    rng = Xoshiro(algorithm.seed)
    # Evaluate the starting point with the objective supplied by the problem -
    current = copy(problem.start)
    current_loss = problem.objective(problem, current)
    # Save the best point separately because the search can move uphill -
    best = copy(current)
    best_loss = current_loss
    # Try a batch of candidates before lowering the temperature -
    T = algorithm.initial_temperature
    while T > algorithm.final_temperature
        for trial in 1:algorithm.candidates
            # Compare the candidate's objective value with the current value -
            candidate = draw_candidate(rng, current, algorithm.step_size, problem.lower, problem.upper)
            candidate_loss = problem.objective(problem, candidate)
            ΔP = candidate_loss - current_loss
            # Accept every downhill move, and an uphill move with probability exp(-ΔP / T) -
            accept = false
            if ΔP <= 0.0
                accept = true
            elseif rand(rng) < exp(-ΔP / T)
                accept = true
            end
            # Move the current point only when the acceptance test passes -
            if accept
                current = candidate
                current_loss = candidate_loss
                # Record the point and its loss together when the search improves on its best -
                if current_loss < best_loss
                    best = copy(current)
                    best_loss = current_loss
                end
            end
        end
        # Cool the system before the next round of candidates -
        T = algorithm.cooling_factor * T
    end
    return (x=best, loss=best_loss)
end
