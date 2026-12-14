# ----------------------------------------------------------------------------
# Types
# ----------------------------------------------------------------------------

"""
    MyZeroOrderHoldAlgorithm <: AbstractSimulationAlgorithm

The `step` field sets the duration of each integration step in hours. The
zero-order hold keeps the state matrix and control variables at their values
from the start of the step.
"""
struct MyZeroOrderHoldAlgorithm <: AbstractSimulationAlgorithm
    step::Float64 # duration of one integration step (h)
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
    cooling_factor::Float64 # temperature multiplier after each batch
    candidates::Int # number of points tried at each temperature
    step_size::Float64 # scale of a random displacement in search coordinates
    seed::Int # starting seed for the search's random number generator
end

# ----------------------------------------------------------------------------
# Private methods
# ----------------------------------------------------------------------------

"""
    edge_sort_key(edge::MyRegulatoryEdgeModel) -> Tuple{Int,Int,String}

Return the key that orders edges by target, source, and effect.

### Arguments
- The source and target in `edge` are gene indices.

### Returns
The target index, source index, and effect, in that order.
"""
function edge_sort_key(edge::MyRegulatoryEdgeModel)::Tuple{Int,Int,String}

    # Compare target indices first, then source indices, then effects -
    return (edge.target, edge.source, edge.effect)
end

"""
    promoter_states(circuit::MyCellFreeCircuitModel, target::Int) -> Tuple{String,String}

Write the promoter states of one gene as Julia source code, with every number
read from the circuit model `P`.

### Arguments
- The genes and their regulatory edges come from `circuit`.
- The index `target` identifies the gene whose promoter states are being generated.

### Returns
The tuple of promoter states in the form `control` expects, and a comment that
names them. The leak state comes first and binds nothing. Each edge into the
gene adds one state: `(P.edges[e].weight, active, ((source, P.edges[e].K,
P.edges[e].n),))`, where `e` is the edge's position in `circuit.edges`. Only
the structure is written as literals: whether a state is active, and which
gene's protein it binds.
"""
function promoter_states(circuit::MyCellFreeCircuitModel, target::Int)::Tuple{String,String}

    # Start the promoter with its unregulated leak state -
    states = String["(P.genes[$target].leak_weight, true, ())"]; # source for the leak state, active with no protein bound
    names = String["the leak state"]; # state descriptions for the generated comment

    # Visit the regulating edges in the same order as their entries in the circuit -
    for position ∈ eachindex(circuit.edges)
        edge = circuit.edges[position] # one regulatory interaction from the edge vector. Its target identifies the promoter it regulates.

        # Generate a bound promoter state only for an edge that regulates this target -
        if edge.target == target

            # Of the protein-bound states, only those with an activator can transcribe -
            active = edge.effect == "activates";
            push!(states,
                "(P.edges[$position].weight, $active, (($(edge.source), " *
                "P.edges[$position].K, P.edges[$position].n),))"
            );
            push!(names,
                "the state with protein $(circuit.genes[edge.source].name) bound ($(edge.effect))" # the source index selects the gene model that names this protein
            );
        end
    end

    # Join the promoter states in the order the generated control function expects -
    tuple = "(" * join(states, ", ") * ")"

    # Keep the trailing comma Julia needs for a one-element tuple -
    if length(states) == 1
        tuple = "(" * states[1] * ",)" # (x,) is a tuple even when the leak state is the only entry
    end

    # Name the states in the same order in the generated comment -
    comment = join(names, ", ", " and ")
    return (tuple, comment)
end

"""
    outside_bounds(candidate, lower, upper) -> Bool

Return true if any coordinate of the candidate lies outside its closed interval.
"""
function outside_bounds(candidate::Vector{Float64}, lower::Vector{Float64}, upper::Vector{Float64})::Bool

    # Check each proposed parameter against its own bounds -
    for i ∈ eachindex(candidate)

        # Stop at the first coordinate below its lower bound or above its upper bound -
        if candidate[i] < lower[i] || candidate[i] > upper[i] # the same index selects the proposed parameter and its two bounds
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
Return the first draw of `current + step_size * randn(rng, n)` that lies
within the bounds in every coordinate. Here `n` is the number of coordinates.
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

    # initialize -
    circuit = problem.circuit;
    N = length(circuit.genes); # two states per gene
    step = algorithm.step; # integration step (h)
    count = round(Int, problem.duration / step); # number of steps after the initial sample

    # Allocate the matrices and vectors for the run -
    B = problem.inputmatrix(circuit); # transcription limits are constant, so build B once
    A = zeros(2 * N, 2 * N); # state matrix, updated at the start of each step
    u = zeros(N); # one transcription control per gene
    times = zeros(count + 1); # sample times (h), including time zero
    states = zeros(2 * N, count + 1); # one state per row and one sample per column

    # Column one holds the initial concentrations at time zero -
    states[:, 1] = problem.initial

    # Advance from column k to column k + 1 by one zero-order hold step -
    for k ∈ 1:count

        # Read the state and time at the start of step k -
        x = states[:, k] # column k of the solution matrix holds all mRNA and protein concentrations (nM) at the start of step k
        t = (k - 1) * step # column 1 is the initial state at t = 0
        times[k] = t

        # Hold the state matrix and the controls at their values at the start of the step -
        problem.statematrix!(A, x, t, circuit)
        problem.controls!(u, x, circuit) # promoter activity at time t gives transcription rate B[j, j] * u[j] (nM/h)

        # Propagate the starting state with the matrix exponential for this step -
        Abar = exp(A * step)

        # Solve for the accumulated effect of the constant input over this step -
        Bbar = A \ ((Abar - I) * B)

        # B * u is the transcription rate at the start of the step (nM/h).
        # Bbar * u is its contribution to the new state over this step (nM).
        states[:, k + 1] = Abar * x + Bbar * u
    end

    # Pair the final state with the time at the end of the last step -
    times[count + 1] = count * step
    return (times, states)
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

    # initialize -
    rng = Xoshiro(algorithm.seed); # one seeded generator for candidate draws and uphill moves
    T = algorithm.initial_temperature; # temperature for the first batch of candidates
    current = copy(problem.start); # starting point in the problem's search coordinates
    current_loss = problem.objective(problem, current); # evaluate the objective supplied with this problem
    best = copy(current); # save the best point separately because the search can move uphill
    best_loss = current_loss;

    # Cool the search until the temperature reaches the stopping threshold -
    while T > algorithm.final_temperature

        # Try the configured number of candidate pairs at this temperature -
        for trial ∈ 1:algorithm.candidates

            # Compare the candidate's objective value with the current value -
            candidate = draw_candidate(
                rng, current, algorithm.step_size,
                problem.lower, problem.upper # allowed interval for each search coordinate
            );
            candidate_loss = problem.objective(problem, candidate)
            ΔP = candidate_loss - current_loss

            # Start with the current point unless the proposed move passes the acceptance test -
            accept = false

            # Accept a candidate that lowers the loss or leaves it unchanged -
            if ΔP <= 0.0
                accept = true

            # Give an uphill candidate a temperature-dependent chance of acceptance -
            elseif rand(rng) < exp(-ΔP / T) # rand(rng) draws uniformly from [0, 1)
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

# ----------------------------------------------------------------------------
# Public methods
# ----------------------------------------------------------------------------

"""
    build(MyCellFreeCircuitModel, circuit_file::AbstractString, parameter_file::AbstractString) -> MyCellFreeCircuitModel

Read a TOML circuit and its parameters, and build the circuit model.

### Arguments
- The file at `circuit_file` holds the gene names in declaration order, the reporter
  name, and one `[[edges]]` table per edge.
- The file at `parameter_file` holds the shared values of the cell-free reaction, the gene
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

    # initialize -
    names = String[]; # list of gene names in declaration order, validated and read from the circuit TOML file
    index = Dict{String,Int}(); # map gene names to their indices
    genes = MyGeneModel[]; # list of built gene models in declaration order
    edge_parameters = Dict{Tuple{String,String,String},Any}(); # parameter rows keyed by source, target, and effect
    edges = MyRegulatoryEdgeModel[]; # built edges with source and target stored as gene indices
    seen = Set{Tuple{String,String}}(); # source-target pairs already read from the circuit file

    # Keep the wiring and the parameters in separate files so circuit variants can share parameters -
    input = TOML.parsefile(circuit_file); # load the circuit wiring from the circuit TOML file
    parameters = TOML.parsefile(parameter_file); # load the shared parameters from the parameter TOML file (stuff for TX/TL rates)

    # Read the gene names in declaration order -
    labels = required(input, "genes", "circuit") # get the gene names from the circuit TOML file, required() throws an error if the field is missing

    # Require at least one gene before assigning state indices -
    if !(labels isa AbstractVector) || isempty(labels)
        throw(ArgumentError("genes must be a nonempty array"))
    end

    # Validate each name before using the name as a dictionary key -
    for position ∈ eachindex(labels)
        push!(names, read_name(labels[position], "gene $position")) # entry at this position in the circuit file's genes array, before name validation
    end

    # Assign every gene index before resolving the reporter and the edges -
    for position ∈ eachindex(names)
        name = names[position] # validated gene name at this declaration position, e.g., "B" at position 2 in the example

        # Reject duplicate names so each gene has exactly one index -
        if haskey(index, name)
            throw(ArgumentError("Duplicate gene $name"))
        end
        index[name] = position
    end

    # Look up the reporter in the completed index of declared genes -
    reporter = read_name(required(input, "reporter", "circuit"), "reporter")

    # Require the reporter to name one of the declared genes -
    if !haskey(index, reporter)
        throw(ArgumentError("Unknown reporter $reporter"))
    end

    # Read the values of the reaction that every gene shares -
    resources = build(MyCellFreeResourceModel,
        required(parameters, "parameters", "parameter file") # [parameters] table shared by every gene
    )

    # Read the parameter tables keyed by gene name -
    gene_parameters = required(parameters, "genes", "parameter file")

    # Build one gene model from each declared gene's parameters -
    for name ∈ names

        # Read the lengths used to compute transcription and translation limits -
        values = required(gene_parameters, name, "gene parameters")
        gene_length = read_number(values, "length_of_gene_in_nt", name; positive=true)
        protein_length = read_number(values, "length_of_protein_in_aa", name; positive=true)

        # The shared values and the two lengths fix this gene's kinetic limits -
        limits = kinetics(resources, gene_length, protein_length)

        # A Gibbs energy is negative for a state more likely than the empty promoter -
        leak_dG = read_number(values, "leak_dG", name; lower=-Inf)

        # Give the gene factory its fields by name, including the weight of the leak state -
        data = (
            name=name, # gene name as declared in the circuit file
            gene_concentration=read_number(values, "gene_concentration", name; positive=true), # DNA template concentration (nM)
            length_of_gene_in_nt=gene_length, # length transcribed by RNA polymerase (nucleotides)
            length_of_protein_in_aa=protein_length, # length of the encoded protein (amino acids)
            leak_dG=leak_dG, # Gibbs energy of the leak state relative to the empty promoter (kJ/mol)
            leak_weight=weight(leak_dG, resources.temperature), # Boltzmann weight of the leak state (dimensionless)
            mrna_decay=read_number(values, "mrna_decay", name; positive=true), # first-order mRNA degradation rate constant (1/h)
            protein_decay=read_number(values, "protein_decay", name; positive=true), # first-order protein degradation rate constant (1/h)
            Vmax_X=limits.Vmax_X, # maximum transcription rate for this gene (nM/h)
            tau_X=limits.tau_X, # transcription initiation time divided by the time to transcribe the characteristic gene length
            Vmax_L=limits.Vmax_L, # maximum translation rate for this protein (nM/h)
            tau_L=limits.tau_L # translation initiation time divided by the time to translate the characteristic protein length
        );

        # add the built gene model to the list of genes in declaration order -
        push!(genes,
            build(MyGeneModel, data) # build the gene model with the named tuple of fields
        );
    end

    # Index the edge parameters by source, target, and effect -
    for row ∈ get(parameters, "edges", [])
        key = edge_key(row, "edge parameters")

        # Reject a second parameter record for the same source, target, and effect -
        if haskey(edge_parameters, key)
            throw(ArgumentError("Duplicate edge parameters for $key"))
        end
        edge_parameters[key] = row
    end

    # Resolve each circuit edge and allow at most one edge per ordered pair of genes -
    for row ∈ get(input, "edges", [])
        source, target, effect = edge_key(row, "circuit edge")

        # Look up both ends of the edge before using their gene indices -
        for name ∈ (source, target)

            # Report the endpoint that the circuit never declared -
            if !haskey(index, name)
                throw(ArgumentError("Unknown regulator or target $name"))
            end
        end

        # Reserve this ordered pair so a second edge cannot connect it again -
        pair = (source, target)

        # Reject a second edge with this same direction -
        if pair ∈ seen
            throw(ArgumentError("Duplicate edge $source to $target"))
        end
        push!(seen, pair)

        # Look up the parameter row for this particular edge and effect -
        key = (source, target, effect)

        # Require binding parameters for the declared source, target, and effect -
        if !haskey(edge_parameters, key)
            throw(ArgumentError("Missing parameters for edge $key"))
        end
        values = edge_parameters[key] # parameter-file record for this (source, target, effect), containing dG, K, and n

        # A Gibbs energy is negative for a state more likely than the empty promoter -
        edge_dG = read_number(values, "dG", "edge $key"; lower=-Inf)

        # Give the edge factory a named tuple with gene indices and binding parameters -
        data = (
            source=index[source], # index of the gene that produces the regulator protein
            target=index[target], # index of the gene whose promoter the regulator binds
            effect=effect, # "activates" or "represses" transcription of the target
            K=read_number(values, "K", "edge $key"; positive=true), # regulator concentration at half binding (nM)
            n=read_number(values, "n", "edge $key"; positive=true), # Hill exponent for regulator binding (dimensionless)
            dG=edge_dG, # Gibbs energy of the bound state relative to the empty promoter (kJ/mol)
            weight=weight(edge_dG, resources.temperature) # Boltzmann weight of the bound state (dimensionless)
        );

        # Add the edge to the circuit -
        push!(edges,
            build(MyRegulatoryEdgeModel, data) # build the edge with the named tuple of fields
        );
    end

    # Sort the edges so the generated code does not depend on the order of the input file -
    sort!(edges; by=edge_sort_key)

    # Pass the finished gene and edge models to the circuit factory by field name -
    half_life = read_number(parameters, "translation_half_life", "parameter file"; positive=true)
    data = (
        genes=genes, # gene models in declaration order, which sets each gene's index
        edges=edges, # regulatory edges sorted by target index, source index, and effect
        reporter=index[reporter], # one-based position of the reporter gene in genes
        translation_half_life=half_life, # time for translation activity to fall by half (h)
        resources=resources # cell-free reaction parameters shared by all genes
    );

    return build(modeltype, data) # return the circuit model with the named tuple of fields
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

    # ok, when we get here all the settings are valid, so build the search algorithm with them
    # Store the six settings in the order of the struct fields -
    return modeltype(
        data.initial_temperature, # temperature used for the first batch of candidates
        data.final_temperature, # stop when the temperature reaches or falls below this value
        data.cooling_factor, # multiply the temperature by this factor after each batch
        data.candidates, # number of candidate points tried at each temperature
        data.step_size, # standard deviation of the Gaussian draw for each search coordinate
        data.seed # seed for the random draws used to propose and accept moves
    );
end

"""
    generate(circuit::MyCellFreeCircuitModel) -> String

Generate Julia source code for the controls of a circuit model.

### Arguments
- The generator reads the gene models, edge models, and reporter index from `circuit`.

### Returns
A string of Julia source code that defines `STATE_LABELS`, `REPORTER_INDEX`,
and `controls!(u, x, P)`. The state vector lists all mRNAs and then all
proteins, each group in gene declaration order. The generated `controls!(...)`
function calls the supplied `control(...)` function with each gene's promoter
states and writes that gene's control variable into `u`. The generated code
reads parameter values from the circuit model `P` at run time. The circuit is
read only, and `generate` does not write a file.
"""
function generate(circuit::MyCellFreeCircuitModel)::String

    # initialize -
    gene_count = length(circuit.genes); # number of mRNAs and number of proteins
    labels = String[]; # state names in the order used by the solver
    quoted = String[]; # the same names in quotes for the generated Julia vector
    lines = String[]; # one entry per line of GeneratedModel.jl

    # The first block of the state vector contains one mRNA per gene -
    for gene ∈ circuit.genes
        push!(labels, "m_" * gene.name)
    end

    # Append the protein block in the same gene order -
    for gene ∈ circuit.genes
        push!(labels, "p_" * gene.name)
    end

    # Quote each label so the generated line is a Julia vector of strings -
    for label ∈ labels
        push!(quoted, "\"" * label * "\"")
    end

    # Write the labels and the reporter protein's position in the second block -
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
    for index ∈ 1:gene_count
        states, comment = promoter_states(circuit, index)
        push!(lines, "    # Gene $(circuit.genes[index].name) has $comment.")
        push!(lines, "    u[$index] = control(proteins, $states)")
    end

    # Close the generated function and join the lines into a single source string -
    push!(lines, "    return nothing")
    push!(lines, "end")
    push!(lines, "")


    return join(lines, "\n") # join the lines into a single source string, with a newline after each line
end

"""
    statematrix!(A::Matrix{Float64}, x::AbstractVector{Float64}, t::Float64, circuit::MyCellFreeCircuitModel) -> Nothing

Fill the state matrix `A` for a circuit of `N` genes. For gene `j`, the state
vector `x` holds its mRNA concentration `m[j] = x[j]` and its protein
concentration `p[j] = x[N + j]`, both in nM. The time `t` is in hours.

### How fast does gene j produce protein?
The translation rate is the concentration of new protein produced per hour.

    numerator        = w * Vmax_L[j] * m[j]                               # nM²/h
    denominator      = tau[j] * K_L + (1 + tau[j]) * m[j] + competition   # nM
    translation rate = numerator / denominator                            # nM/h

**Numerator.** The maximum translation rate for protein `j` is `Vmax_L[j]`
in nM/h. The call `constants = tlconstants(circuit, j)` returns that value as
`constants.numerator = circuit.genes[j].Vmax_L`. To get the full numerator
of the rate, multiply it by the available mRNA `m[j]` and by `w`, the
fraction of translation activity remaining. The code uses
`w = 0.5^(t / circuit.translation_half_life)`, where the half-life is in hours.

**Denominator.** All three terms are concentrations in nM.

1. **Fixed term.** When all mRNA concentrations are zero, the denominator equals
   `tau[j] * K_L`. The helper calls this product `constants.offset`. Here `K_L` is
   the shared translation saturation constant, `circuit.resources.translation_saturation_constant`
   (nM). For any gene `i`, `tau[i] = circuit.genes[i].tau_L` is the time to
   initiate translation divided by the time to elongate a protein of the
   model's characteristic length. The ratio is dimensionless.
2. **The gene's own mRNA.** The loop stores the contribution from gene `j`,
   `(1 + tau[j]) * m[j]`, in `own_mrna_term`. The helper stores `1 + tau[j]`
   in `constants.coefficients[j]`.
   This term grows with the numerator as `m[j]` increases, so translation saturates.
3. **Other mRNAs.** The sum `competition` includes one term for each other gene
   `i` sharing the ribosomes. Its mRNA concentration is `m[i] = x[i]`. Its term
   is `constants.coefficients[i] * m[i]`, with coefficient
   `(tau[j] / tau[i]) * (1 + tau[i])`. The loop includes only `i != j`
   here because term 2 already accounts for gene `j`. With one gene this sum is zero.

### What goes in the matrix?
Multiplying `A * x` supplies the factor `m[j]` from column `j`. The entry in
protein row `N + j` therefore holds the rate per unit of mRNA.

    A[N + j, j]      = w * Vmax_L[j] / denominator   (1/h)
    translation rate = A[N + j, j] * m[j]             (nM/h)

For example, take the worked circuit at `t = 0` (`w = 1`) and evaluate the
rate for G at mRNA concentrations A = 10, B = 20, G = 10 nM.
Using rounded values, the numerator is `1 * 726315.79 * 10 = 7263157.9` nM²/h.
The denominator is `4392.09 + 10.09 + 30.27 = 4432.45` nM. The resulting
matrix entry is 163.863 per hour. Multiplying by 10 nM of G mRNA gives
1638.63 nM/h of new G protein before protein decay.

The diagonal entries `A[j, j] = -gene.mrna_decay` and
`A[N + j, N + j] = -gene.protein_decay` remove mRNA and protein at their
respective first-order decay rates (1/h), where `gene = circuit.genes[j]`.
Including the transcription rate, the concentration balances are

    dm[j]/dt = transcription rate - gene.mrna_decay * m[j]
    dp[j]/dt = translation rate   - gene.protein_decay * p[j]

The transcription rate comes from `inputmatrix(circuit)` and the promoter
activity. This method sets all other entries of `A` to zero and returns `nothing`.

The translation limit and activity factor follow the model in sections 2.4.1
and 2.4.2 of [Adhikari et al. (2020)](https://doi.org/10.3389/fbioe.2020.539081).
"""
function statematrix!(A::Matrix{Float64}, x::AbstractVector{Float64}, t::Float64,
                      circuit::MyCellFreeCircuitModel)::Nothing

    # initialize -
    N = length(circuit.genes); # protein j is in row N + j
    K_L = circuit.resources.translation_saturation_constant; # shared translation saturation constant (nM)
    fill!(A, 0.0); # clear entries left by the preceding step
    w = 0.5^(t / circuit.translation_half_life); # fraction of translation activity remaining at time t

    # Fill the mRNA and protein rows for each gene -
    for j ∈ 1:N
        gene = circuit.genes[j] # MyGeneModel at declaration position j, used for mRNA row j and protein row N + j of A

        # How much protein j does translation produce per hour?
        #   translation rate (nM/h) = w * Vmax_L[j] * x[j] / denominator
        constants = tlconstants(circuit, j); # translation constants for gene j, from src/Compute.jl
        own_mrna_term = constants.coefficients[j] * x[j]; # (1 + tau_j) times gene j's mRNA (nM)

        # The other mRNAs compete with mRNA j for the same ribosomes.
        competition = 0.0;

        # Sum the weighted concentrations of mRNAs competing with gene j for ribosomes -
        for i ∈ 1:N

            # Exclude the target because its own mRNA is already in own_mrna_term -
            if i != j
                competition = competition + constants.coefficients[i] * x[i]; # x[i] is the concentration of the competing mRNA (nM)
            end
        end

        # With no mRNA, both mRNA terms vanish and the denominator equals gene.tau_L * K_L.
        # The supplied tlconstants function calls that fixed term `offset`.
        denominator = gene.tau_L * K_L + own_mrna_term + competition; # nM

        # In A * x, each diagonal entry multiplies the concentration that decays.
        A[j, j] = -gene.mrna_decay
        A[N + j, N + j] = -gene.protein_decay

        # A * x supplies the factor x[j]. Store the rate per unit of mRNA (1/h)
        # here so A[N + j, j] * x[j] gives the translation rate in nM/h.
        A[N + j, j] = w * constants.numerator / denominator
    end

    return nothing
end

"""
    inputmatrix(circuit::MyCellFreeCircuitModel) -> Matrix{Float64}

Return the `2N x N` input matrix `B` in `dx/dt = A(x, t) x + B u` for a
circuit of `N` genes. Column `j` gives the contribution of gene `j`'s
promoter activity `u[j]` to each concentration balance.

### How fast does gene j produce mRNA?
RNA polymerase transcribes gene `j` when its promoter is active. The rate
therefore depends on both the available DNA and the probability `u[j]` that
the promoter is active.

    numerator          = u[j] * Vmax_X[j] * G[j]                          # nM²/h
    denominator        = tau[j] * K_X + (1 + tau[j]) * G[j] + competition # nM
    transcription rate = numerator / denominator                          # nM/h

**Numerator.** The DNA template concentration (nM) is
`G[j] = circuit.genes[j].gene_concentration`. The maximum transcription rate
(nM/h) is `Vmax_X[j] = circuit.genes[j].Vmax_X`. The dimensionless factor `u[j]` lies
between zero and one. Setting it to one gives the fully active rate that
`txlimit(circuit, j)` in `src/Compute.jl` returns and this method stores
in `B[j, j]`. Both the DNA concentrations and the kinetic parameters stay
fixed, so the solver builds `B` once.

**Denominator.** All three terms are concentrations in nM.

1. **Fixed term.** The shared transcription saturation constant (nM) is
   `K_X = circuit.resources.transcription_saturation_constant`. For any gene `i`,
   `tau[i] = circuit.genes[i].tau_X` is the time to initiate transcription
   divided by the time to transcribe a gene of the model's characteristic
   length. The ratio is dimensionless. The fixed term is `tau[j] * K_X`.
2. **The gene's own DNA.** Gene `j` contributes `(1 + tau[j]) * G[j]`
   because its template also draws on the polymerase pool.
3. **Other DNA templates.** Each other gene `i` competes for the same
   polymerase and adds `(tau[j] / tau[i]) * (1 + tau[i]) * G[i]`, where
   `G[i]` is its DNA concentration. The sum of those terms is `competition`.
   With one gene, this sum is zero.

### Where the solver applies promoter activity
At the start of each zero-order hold step, the generated `controls!(u, x, circuit)`
reads the regulator protein concentrations from the state `x`. It calls
`control(...)` in `src/Compute.jl` to compute `u[j]`. Each promoter state's
weight accounts for the regulators bound in that state. The numerator of
`u[j]` sums the weights of states that transcribe. Its denominator sums
the weights of all states, including the empty, inactive state with weight one.

    mRNA production rate = B[j, j] * u[j]                         # nM/h
    mRNA decay rate      = circuit.genes[j].mrna_decay * x[j]     # nM/h
    dx[j]/dt             = mRNA production rate - mRNA decay rate # nM/h

Here `x[j]` is the mRNA concentration and `mrna_decay` is its decay constant
(1/h). Row `j` of `B * u` supplies the production rate in the balance
`dx/dt = A * x + B * u` in `src/Solve.jl`. In the zero-order hold solver
in this file, `Bbar * u` gives the accumulated contribution of that input
to the concentrations over one step (nM).

### Reporter G at the start of the worked example
Reporter G is gene 3. Its DNA concentration is 4.6 nM, and the A and B
templates contribute another 4.2 and 3.8 nM. Here each gene has
`tau = 0.66`, so every DNA template has coefficient 1.66. Using rounded
values, the fully active rate is

    fully active numerator = 10714.2857 * 4.6          ≈ 49285.71 nM²/h
    fixed term             = 0.66 * 36                 = 23.76 nM
    G's own DNA term       = 1.66 * 4.6                = 7.636 nM
    competition from A, B  = 1.66 * (4.2 + 3.8)        = 13.28 nM
    denominator            = 23.76 + 7.636 + 13.28     = 44.676 nM
    B[3, 3]                = 49285.71 / 44.676         ≈ 1103.18 nM/h

Initially the activator protein B is absent. G can still transcribe from
its leak state. The helper `weight(...)` computes its weight as
`exp(-dG / (R * T)) ≈ 0.069462`, using the leak Gibbs energy `dG = 6.7`
kJ/mol, reaction temperature `T = 302.15` K, and gas constant
`R ≈ 0.00831446` kJ/(mol K). The empty state has weight one.

    u[3]                  = 0.069462 / (1 + 0.069462) ≈ 0.064951
    G mRNA produced per h = B[3, 3] * u[3]            ≈ 71.65 nM/h

G mRNA starts at zero, so its initial decay rate is zero. The initial net
rate of change of G mRNA is also 71.65 nM/h.

Sections 2.4.1 and 2.4.2 give the kinetic limits and promoter control model.
The authors neglected competition in their two example circuits. This
practicum retains the competition terms for polymerase and ribosomes.
[Adhikari et al. (2020), *Effective Biophysical Modeling of Cell Free Transcription and Translation Processes*](https://doi.org/10.3389/fbioe.2020.539081).
"""
function inputmatrix(circuit::MyCellFreeCircuitModel)::Matrix{Float64}

    # initialize -
    N = length(circuit.genes);
    B = zeros(2 * N, N); # one row per state and one column per transcription control, i.e., per gene

    # Control j drives transcription only in the mRNA row of gene j -
    for j ∈ 1:N
        B[j, j] = txlimit(circuit, j); # compute the fully active transcription rate for gene j (nM/h) (w/o control, max possible rate)
    end

    return B # return the input matrix for the circuit
end

"""
    loss(estimation::MyEstimationProblemModel, trial_parameters::AbstractVector{Float64}) -> Float64

In this worked experiment, we use synthetic measurements of reporter protein G
over time to estimate how strongly protein B represses gene A. Protein A
activates gene B, and protein B activates reporter gene G. Changing the strength
of the feedback from B to A therefore changes the predicted G concentrations.

The first argument, `estimation`, holds the compiled circuit, the index of the
edge to change, the integration step, and the reporter measurements and times.
The second argument, `trial_parameters`, holds one proposed pair
`[dG, log10(K)]`. Here `dG` is the Gibbs energy of A's promoter state with B
bound (kJ/mol), and `K` is the half-binding concentration of B (in nM).
For example, the starting pair is approximately `[-20.0, 2.398]` because
the supplied parameter file sets `dG = -20.0` and `K = 250.0`.

For each pair, simulate the circuit once and compare predicted G with measured
G at each measurement time. If `mbig` is the largest measured G concentration,
each measurement adds `((measured - predicted) / mbig)^2` to the loss.

**In this fit, the loss function is the objective function.** The fitting
problem stores `loss` as `estimation.objective`. Simulated annealing tries
different parameter pairs and keeps the pair with the smallest loss it finds.
A small loss means the predicted reporter curve passes close to the measured
concentrations at the sampled times. A loss of zero means every prediction
matches its measurement exactly.
"""
function loss(estimation::MyEstimationProblemModel, trial_parameters::AbstractVector{Float64})::Float64

    # Change the selected edge on a copy. Every trial starts from the same compiled circuit -
    trial::MyCircuitProblemModel = deepcopy(estimation.problem);
    setedge!(trial.circuit, estimation.edge, trial_parameters); # store the proposed dG and convert log10(K) back to K in nM

    # Run the model once. Column j holds the concentrations at time[j].
    algorithm::MyZeroOrderHoldAlgorithm = MyZeroOrderHoldAlgorithm(estimation.step);
    time, model = solve(trial, algorithm);
    reporter_row = trial.reporter; # row of the reporter protein in the model output
    step = time[2] - time[1]; # hours between successive model columns

    # Use the largest measured concentration to scale all reporter errors -
    mbig::Float64 = maximum(estimation.measurements); # largest observed reporter concentration (nM)
    total_loss = 0.0;

    # Compare the predicted and measured reporter at each measurement time -
    for i ∈ eachindex(estimation.measurements)

        # experimental data for this measurement row -
        measured_time::Float64 = estimation.times[i]; # elapsed time (h) in measurement row i
        measured::Float64 = estimation.measurements[i]; # observed reporter concentration (nM) in that row

        # Measurement times fall on simulation steps. For example, at a step of
        # 0.025 h, the measurement at 0.25 h comes after 10 steps, in column 11.
        steps_elapsed = round(Int, measured_time / step); # how many steps have passed since time zero?
        column = 1 + steps_elapsed; # column 1 holds the initial state at time zero
        predicted = model[reporter_row, column]; # simulated reporter concentration (nM) from its protein row at this measurement time

        # Squaring makes both an overprediction and an underprediction add to the loss.
        error_nM = measured - predicted;
        scaled_error = error_nM / mbig;
        total_loss = total_loss + scaled_error^2;
    end

    return total_loss
end
