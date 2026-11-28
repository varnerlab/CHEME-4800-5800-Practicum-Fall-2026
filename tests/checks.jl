"""
    check(test::Function, args::Tuple, part::Int, name::AbstractString) -> NamedTuple

Run one check and record its outcome without stopping the other checks.

### Arguments
- `test` is a check function, and `args` holds its arguments. The first
  argument is the module with the student's methods.
- `part` is the handout part that the check tests, and `name` is the
  description shown in the report.

### Returns
A record with `part`, `name`, `passed`, and `detail`. A failed check records
the error message. An interrupt (Ctrl-C) stops the checker.
"""
function check(test::Function, args::Tuple, part::Int, name::AbstractString)::NamedTuple
    try
        test(args...)
        return (part=part, name=name, passed=true, detail="")
    catch err
        # Let the user stop the checker with Ctrl-C -
        if err isa InterruptException
            rethrow()
        end
        return (part=part, name=name, passed=false, detail=sprint(showerror, err))
    end
end

"""
    expect(ok::Bool, message::AbstractString) -> Nothing

Fail the current check with `message` when `ok` is `false`.

### Arguments
- `ok` is the result of one comparison.
- `message` says what the check expected and what the code returned.

### Returns and errors
Return `nothing` when `ok` is `true`. Otherwise throw an error with `message`.
"""
function expect(ok::Bool, message::AbstractString)::Nothing
    if !ok
        error(message)
    end
    return nothing
end

"""
    rejects(f::Function, args::Tuple, meaning::AbstractString) -> Nothing

Call `f(args...)` and require an `ArgumentError` whose message contains `meaning`.

### Arguments
- `f` is the student's method, and `args` holds the invalid input.
- `meaning` is text that the error message must contain.

### Returns and errors
Return `nothing` when the call throws the expected `ArgumentError`. Otherwise
throw an error that states the expected text and what the call did.
"""
function rejects(f::Function, args::Tuple, meaning::AbstractString)::Nothing
    # Call the method and keep any error it throws -
    caught = nothing
    try
        f(args...)
    catch err
        caught = err
    end
    if caught isa InterruptException
        throw(caught)
    end

    # Say what the check expected and what the method did -
    if caught === nothing
        error("Expected an ArgumentError containing \"$meaning\", but the call returned without an error.")
    end
    text = sprint(showerror, caught)
    if !(caught isa ArgumentError)
        error("Expected an ArgumentError containing \"$meaning\", but got: $text")
    end
    if !occursin(meaning, text)
        error("Expected the ArgumentError message to contain \"$meaning\", but got: $text")
    end
    return nothing
end

"""
    write_fixture(text::AbstractString) -> String

Write a temporary test file.

### Arguments
- `text` is written exactly as given.

### Returns
The path of the closed temporary file. Julia deletes the file when the
checker exits. The packaged data files are not changed.
"""
function write_fixture(text::AbstractString)::String
    path, io = mktemp()
    write(io, text)
    close(io)
    return path
end

"""
    gene_names(model::MyCellFreeCircuitModel) -> Vector{String}

Return the gene names of a circuit model in index order.
"""
function gene_names(model::MyCellFreeCircuitModel)::Vector{String}
    names = String[]
    for gene in model.genes
        push!(names, gene.name)
    end
    return names
end

"""
    model_genes(model::MyCellFreeCircuitModel) -> Vector{Tuple{String,Float64,Float64,Float64,Float64,Float64,Float64}}

Return the genes of a circuit model in index order as (name,
gene_concentration, length_of_gene_in_nt, length_of_protein_in_aa, leak_dG,
mrna_decay, protein_decay) tuples.
"""
function model_genes(model::MyCellFreeCircuitModel)::Vector{Tuple{String,Float64,Float64,Float64,Float64,Float64,Float64}}
    genes = Tuple{String,Float64,Float64,Float64,Float64,Float64,Float64}[]
    for gene in model.genes
        push!(genes, (gene.name, gene.gene_concentration, gene.length_of_gene_in_nt,
                      gene.length_of_protein_in_aa, gene.leak_dG, gene.mrna_decay,
                      gene.protein_decay))
    end
    return genes
end

"""
    model_edges(model::MyCellFreeCircuitModel) -> Set{Tuple{Int,Int,String,Float64,Float64,Float64}}

Return the edges of a circuit model as (source index, target index, effect,
K, n, dG) tuples, ignoring their order.
"""
function model_edges(model::MyCellFreeCircuitModel)::Set{Tuple{Int,Int,String,Float64,Float64,Float64}}
    edges = Set{Tuple{Int,Int,String,Float64,Float64,Float64}}()
    for edge in model.edges
        push!(edges, (edge.source, edge.target, edge.effect, edge.K, edge.n, edge.dG))
    end
    return edges
end

"""
    record_edges(records::AbstractVector) -> Set{NTuple{3,String}}

Return edge records as (source, target, effect) tuples, ignoring their order.
"""
function record_edges(records::AbstractVector)::Set{NTuple{3,String}}
    edges = Set{NTuple{3,String}}()
    for row in records
        push!(edges, (row["source"], row["target"], row["effect"]))
    end
    return edges
end

# Part 1 checks: build a circuit model from TOML -

"""
    check_one_gene(A::Module) -> Nothing

Build the one-gene circuit and check its gene, reporter, and parameters.
"""
function check_one_gene(A::Module)::Nothing
    model = A.build(MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), PARAMETERS)
    names = gene_names(model)
    expect(names == ["R"], "Expected genes [\"R\"], got $names.")
    expect(model.reporter == 1, "Expected reporter index 1, got $(model.reporter).")
    expect(isempty(model.edges), "Expected no edges, got $(length(model.edges)).")
    expect(model.genes[1].mrna_decay == 3.75, "Expected mrna_decay 3.75 for R, got $(model.genes[1].mrna_decay).")
    return nothing
end

"""
    check_feedback_order(A::Module) -> Nothing

Build the feedback circuit and check the genes, the reporter index, and the
edges.
"""
function check_feedback_order(A::Module)::Nothing
    model = A.build(MyCellFreeCircuitModel, joinpath(DATA, "feedback.toml"), PARAMETERS)
    names = gene_names(model)
    expect(names == ["X", "Y", "R"], "Expected genes [\"X\", \"Y\", \"R\"], got $names.")
    genes = model_genes(model)
    wanted_genes = [("X", 5.0, 850.0, 248.0, 0.5, 3.75, 0.5),
                    ("Y", 5.0, 811.0, 240.0, 5.5, 3.75, 0.7),
                    ("R", 5.0, 782.0, 237.0, 5.5, 3.75, 1.0)]
    expect(genes == wanted_genes,
           "Expected (name, gene_concentration, length_of_gene_in_nt, length_of_protein_in_aa, leak_dG, mrna_decay, protein_decay) genes $wanted_genes, got $genes.")
    expect(model.reporter == 3, "Expected reporter index 3, got $(model.reporter).")
    found = model_edges(model)
    wanted = Set([(1, 2, "activates", 4000.0, 1.0, -1.75),
                  (1, 3, "activates", 10000.0, 1.0, -3.5),
                  (2, 1, "represses", 3000.0, 1.0, -3.0)])
    expect(found == wanted, "Expected (source, target, effect, K, n, dG) edges $wanted, got $found.")
    return nothing
end

"""
    check_duplicate_gene(A::Module) -> Nothing

Require an error that names a gene declared twice.
"""
function check_duplicate_gene(A::Module)::Nothing
    path = write_fixture("genes = [\"R\", \"R\"]\nreporter = \"R\"")
    rejects(A.build, (MyCellFreeCircuitModel, path, PARAMETERS), "R")
    return nothing
end

"""
    check_undeclared_regulator(A::Module) -> Nothing

Require an error that names an edge source that is not a declared gene.
"""
function check_undeclared_regulator(A::Module)::Nothing
    text = replace(read(joinpath(DATA, "baseline.toml"), String), "source = \"X\"" => "source = \"Z\"")
    path = write_fixture(text)
    rejects(A.build, (MyCellFreeCircuitModel, path, PARAMETERS), "Z")
    return nothing
end

"""
    check_missing_parameter(A::Module) -> Nothing

Require an error that names a missing gene parameter and one that names an
invalid shared parameter.
"""
function check_missing_parameter(A::Module)::Nothing
    # Strip the whole line, so a comment after the value cannot defeat the edit -
    text = replace(read(PARAMETERS, String), r"(?m)^mrna_decay.*\n" => "")
    path = write_fixture(text)
    rejects(A.build, (MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), path), "mrna_decay")
    # A zero temperature would give every promoter state an infinite weight, so
    # the shared values must go through the supplied reader, which names the field -
    text = replace(read(PARAMETERS, String), r"(?m)^temperature.*\n" => "temperature = 0.0\n")
    path = write_fixture(text)
    rejects(A.build, (MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), path), "temperature")
    # A zero decay constant would make the state matrix singular, so both decays must be positive -
    for field in ("mrna_decay", "protein_decay")
        text = replace(read(PARAMETERS, String), Regex("(?m)^$(field) = .*\n") => "$(field) = 0.0\n")
        path = write_fixture(text)
        rejects(A.build, (MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), path), field)
    end
    return nothing
end

# Part 2 checks: the generated controls, the state-space matrices, and the zero-order hold -

"""
    save_and_load(A::Module, circuit::MyCellFreeCircuitModel, folder::AbstractString) -> Tuple{Module,String}

Generate the source code of a circuit, save it as `GeneratedModel.jl` in
`folder`, and load it.

### Returns
The loaded module and the path to show in messages. When Julia cannot load the
file, throw an error that points to the saved file and to
`examples/onegene/GeneratedModel.jl`.
"""
function save_and_load(A::Module, circuit::MyCellFreeCircuitModel, folder::AbstractString)::Tuple{Module,String}
    mkpath(folder)
    path = joinpath(folder, "GeneratedModel.jl")
    write(path, A.generate(circuit))
    shown = relpath(path, ROOT)
    generated = nothing
    try
        generated = load_generated(path)
    catch err
        if err isa InterruptException
            rethrow()
        end
        error("Julia could not load $shown. Compare that file with examples/onegene/GeneratedModel.jl. ", sprint(showerror, err))
    end
    return (generated, shown)
end

"""
    generated_controls(generated::Module, circuit::MyCellFreeCircuitModel, x::Vector{Float64}) -> Vector{Float64}

Call the generated `controls!` at the state `x`, in the latest Julia world.
"""
function generated_controls(generated::Module, circuit::MyCellFreeCircuitModel, x::Vector{Float64})::Vector{Float64}
    controls! = Base.invokelatest(getproperty, generated, :controls!)
    u = zeros(length(circuit.genes))
    Base.invokelatest(controls!, u, x, circuit)
    return u
end

"""
    onegene_problem(A::Module, result_dir::AbstractString) -> Tuple{MyCircuitProblemModel,String}

Build the one-gene circuit, save its generated model as `onegene/GeneratedModel.jl`
in the results folder, and return a problem that starts at `[10.0, 500.0]` nM
and runs for one 0.02 h step, with the path to show in messages.
"""
function onegene_problem(A::Module, result_dir::AbstractString)::Tuple{MyCircuitProblemModel,String}
    circuit = A.build(MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), PARAMETERS)
    generated, shown = save_and_load(A, circuit, joinpath(result_dir, "onegene"))
    problem = circuit_problem(A, circuit, generated, RUN_SETTINGS)
    problem.initial = [10.0, 500.0]
    problem.duration = 0.02
    return (problem, shown)
end

"""
    check_controls_example(A::Module, result_dir::AbstractString) -> Nothing

Save the generated one-gene model as `onegene/GeneratedModel.jl` in the
results folder, load it, and compare its state labels, reporter index, and
control variable with the values of `examples/onegene/GeneratedModel.jl`.
"""
function check_controls_example(A::Module, result_dir::AbstractString)::Nothing
    circuit = A.build(MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), PARAMETERS)
    generated, shown = save_and_load(A, circuit, joinpath(result_dir, "onegene"))
    labels = Base.invokelatest(getproperty, generated, :STATE_LABELS)
    expect(labels == ["m_R", "p_R"], "Expected STATE_LABELS [\"m_R\", \"p_R\"], got $labels. See $shown.")
    reporter = Base.invokelatest(getproperty, generated, :REPORTER_INDEX)
    expect(reporter == 2, "Expected REPORTER_INDEX 2, got $reporter. See $shown.")
    u = generated_controls(generated, circuit, [10.0, 500.0])
    wanted = [0.1007151890624663]
    expect(isapprox(u, wanted), "At x = [10.0, 500.0], expected u = $wanted, got $u. See $shown.")
    return nothing
end

"""
    check_binding_order(A::Module, result_dir::AbstractString) -> Nothing

Require the generated code to carry each regulator's binding order.
"""
function check_binding_order(A::Module, result_dir::AbstractString)::Nothing
    # Raise the binding order of the edge in which protein Y represses gene X.
    # Every shipped circuit uses an order of one, so only a cooperative edge
    # separates a generator that carries the order from one that assumes it -
    text = replace(read(PARAMETERS, String), r"(?m)^K = 3000\.0.*\nn = .*\n" => "K = 3000.0\nn = 2.0\n")
    path = write_fixture(text)
    circuit = A.build(MyCellFreeCircuitModel, joinpath(DATA, "feedback.toml"), path)
    generated, shown = save_and_load(A, circuit, joinpath(result_dir, "cooperative"))
    # Protein Y sits above its half-binding level, where the two orders disagree -
    x = [10.0, 10.0, 10.0, 6000.0, 6000.0, 6000.0]
    u = generated_controls(generated, circuit, x)
    states = ((weight(0.5, 302.15), true, ()), (weight(-3.0, 302.15), false, ((2, 3000.0, 2.0),)))
    wanted = control(x[4:6], states)
    first_order = control(x[4:6], ((weight(0.5, 302.15), true, ()), (weight(-3.0, 302.15), false, ((2, 3000.0, 1.0),))))
    expect(isapprox(u[1], wanted),
           "With the Y to X edge at binding order 2 and protein Y at 6000 nM, expected " *
           "u[1] = $wanted, got $(u[1]). A binding order of 1 would give $first_order. See $shown.")
    return nothing
end

"""
    check_self_edge(A::Module, result_dir::AbstractString) -> Nothing

Require a promoter state for an edge whose source is its own target, protein R
repressing gene R.
"""
function check_self_edge(A::Module, result_dir::AbstractString)::Nothing
    text = read(joinpath(DATA, "feedback.toml"), String) *
           "\n[[edges]]\nsource = \"R\"\ntarget = \"R\"\neffect = \"represses\"\n"
    path = write_fixture(text)
    circuit = A.build(MyCellFreeCircuitModel, path, PARAMETERS)
    generated, shown = save_and_load(A, circuit, joinpath(result_dir, "selfedge"))
    x = [10.0, 10.0, 10.0, 2000.0, 2000.0, 6000.0]
    u = generated_controls(generated, circuit, x)
    states = ((weight(5.5, 302.15), true, ()),
              (weight(-3.5, 302.15), true, ((1, 10000.0, 1.0),)),
              (weight(-3.5, 302.15), false, ((3, 5000.0, 1.0),)))
    wanted = control(x[4:6], states)
    expect(isapprox(u[3], wanted),
           "With protein R repressing gene R, expected u[3] = $wanted, got $(u[3]). See $shown.")
    return nothing
end

"""
    changed_parameters() -> String

Write a copy of `parameters.toml` with every number changed, and return its path.
"""
function changed_parameters()::String
    data = TOML.parsefile(PARAMETERS)
    for (key, value) in data["parameters"]
        data["parameters"][key] = 1.1 * value
    end
    for name in keys(data["genes"])
        for (key, value) in data["genes"][name]
            data["genes"][name][key] = 1.1 * value + 0.5
        end
    end
    for row in data["edges"]
        row["dG"] = row["dG"] - 0.75
        row["K"] = 1.3 * row["K"]
        row["n"] = row["n"] + 1.0
    end
    data["translation_half_life"] = 1.5 * data["translation_half_life"]
    path, io = mktemp()
    TOML.print(io, data)
    close(io)
    return path
end

"""
    check_no_parameter_values(A::Module) -> Nothing

Require generated source that holds the structure of the circuit and no
parameter value: changing every number in the parameter file must leave the
source unchanged.
"""
function check_no_parameter_values(A::Module)::Nothing
    shipped = A.build(MyCellFreeCircuitModel, joinpath(DATA, "feedback.toml"), PARAMETERS)
    changed = A.build(MyCellFreeCircuitModel, joinpath(DATA, "feedback.toml"), changed_parameters())
    expect(A.generate(shipped) == A.generate(changed),
           "Changing the numbers in parameters.toml changed the generated source. Read every number from P instead of writing it into the source.")
    onegene = A.build(MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), PARAMETERS)
    source = A.generate(onegene)
    for value in (repr(0.11199476276872444), "1615", "3.75")
        expect(!occursin(value, source),
               "The generated one-gene source contains the parameter value $value. Read it from P instead.")
    end
    return nothing
end

"""
    check_state_matrices(A::Module) -> Nothing

Compare the state and input matrices of the one-gene circuit with known values.
"""
function check_state_matrices(A::Module)::Nothing
    onegene = A.build(MyCellFreeCircuitModel, joinpath(DATA, "reporter.toml"), PARAMETERS)
    # Start from NaN, so an entry that statematrix! never writes shows up -
    matrix = fill(NaN, 2, 2)
    A.statematrix!(matrix, [10.0, 500.0], 0.0, onegene)
    wanted = [-3.75 0.0; 158.7245157229285 -1.0]
    expect(isapprox(matrix, wanted), "At x = [10.0, 500.0] and t = 0 h, expected A = $wanted, got $matrix.")
    A.statematrix!(matrix, [10.0, 500.0], 4.0, onegene)
    expect(isapprox(matrix[2, 1], 79.36225786146424),
           "At t = 4 h, one translation half-life, expected A[2, 1] = 79.36225786146424, got $(matrix[2, 1]).")
    B = A.inputmatrix(onegene)
    wanted = reshape([1615.4173839651678, 0.0], 2, 1)
    expect(size(B) == (2, 1) && isapprox(B, wanted), "Expected B = $wanted, got $B.")
    feedback = A.build(MyCellFreeCircuitModel, joinpath(DATA, "feedback.toml"), PARAMETERS)
    matrix = fill(NaN, 6, 6)
    A.statematrix!(matrix, [10.0, 10.0, 10.0, 100.0, 100.0, 100.0], 0.0, feedback)
    expect(!any(isnan, matrix), "statematrix! must write every entry of A, including the zeros.")
    expect(matrix[1, 4] == 0.0, "Expected A[1, 4] = 0: protein enters the mRNA balances only through the controls.")
    B = A.inputmatrix(feedback)
    expect(size(B) == (6, 3), "Expected a 6 x 3 input matrix for three genes, got $(size(B)).")
    expect(B[4, 1] == 0.0, "Expected B[4, 1] = 0: the controls set transcription, not translation.")
    return nothing
end

"""
    check_zoh_factory(A::Module) -> Nothing

Build the zero-order hold and require an error that names a bad step.
"""
function check_zoh_factory(A::Module)::Nothing
    algorithm = A.build(A.MyZeroOrderHoldAlgorithm, (step=0.02,))
    expect(algorithm.step == 0.02, "Expected step 0.02, got $(algorithm.step).")
    for bad in (0.0, -0.1, NaN, Inf)
        rejects(A.build, (A.MyZeroOrderHoldAlgorithm, (step=bad,)), "step")
    end
    return nothing
end

"""
    check_zoh_step(A::Module, result_dir::AbstractString) -> Nothing

Take one zero-order hold step of the one-gene circuit and compare it with the
known result.
"""
function check_zoh_step(A::Module, result_dir::AbstractString)::Nothing
    problem, shown = onegene_problem(A, result_dir)
    times, states = Base.invokelatest(solve, problem, A.MyZeroOrderHoldAlgorithm(0.02))
    wanted = [12.412347626856882, 525.3798651335604]
    expect(isapprox(states[:, 2], wanted; rtol=1e-10),
           "One 0.02 h step from x = [10.0, 500.0] should give $wanted, got $(states[:, 2]).")
    return nothing
end

"""
    check_reference_values(A::Module) -> Nothing

Simulate both TOML circuits with Tsit5 and with the zero-order hold, and
compare the reporter with values from an independent implementation at the
times in `data/reference.csv`.
"""
function check_reference_values(A::Module)::Nothing
    directory = mktempdir()
    for (name, column) in (("baseline", :baseline_nM), ("feedback", :feedback_nM))
        circuit = A.build(MyCellFreeCircuitModel, joinpath(DATA, name * ".toml"), PARAMETERS)
        generated, _ = save_and_load(A, circuit, joinpath(directory, name))
        problem = circuit_problem(A, circuit, generated, RUN_SETTINGS)
        tsit5 = Base.invokelatest(simulate_reporter, problem, MyTsit5Algorithm(0.02))
        zoh = Base.invokelatest(simulate_reporter, problem, A.MyZeroOrderHoldAlgorithm(0.02))
        rows = CSV.File(joinpath(DATA, "reference.csv"))
        scale = maximum(getproperty(rows, column))
        for row in rows
            want = getproperty(row, column)
            # Find the sample by its step number, since summed steps need not equal the time exactly -
            k = round(Int, row.time_h / 0.02) + 1
            expect(isapprox(tsit5.reporter[k], want; atol=1e-3, rtol=0),
                   "With Tsit5 at t = $(row.time_h) h, expected $name reporter $want nM, got $(tsit5.reporter[k]) nM.")
            expect(abs(zoh.reporter[k] - want) <= 0.03 * scale,
                   "With the zero-order hold at t = $(row.time_h) h, expected $name reporter within $(0.03 * scale) nM of $want nM (3% of the largest reference value), got $(zoh.reporter[k]) nM.")
        end
    end
    return nothing
end

# Part 3 checks: the loss and simulated annealing -

# The largest final loss a correct fit may reach: 25% above the largest loss of 40 test fits -
const FIT_LOSS_LIMIT = 0.0161158

# Every point the recording objective evaluates, for the bounds check -
const EVALUATED = Vector{Vector{Float64}}()

"""
    bowl_objective(problem, x::AbstractVector{Float64}) -> Float64

A smooth test bowl with its minimum at `[-7.0, 3.2]`, inside the bounds of the
annealing checks.
"""
function bowl_objective(problem, x::AbstractVector{Float64})::Float64
    return (x[1] + 7.0)^2 + 4.0 * (x[2] - 3.2)^2
end

"""
    outside_objective(problem, x::AbstractVector{Float64}) -> Float64

A test bowl with its minimum at `[0.0, 5.0]`, outside the bounds. It records
every point it evaluates in `EVALUATED`.
"""
function outside_objective(problem, x::AbstractVector{Float64})::Float64
    push!(EVALUATED, copy(x))
    return x[1]^2 + (x[2] - 5.0)^2
end

"""
    test_problem(objective::Function) -> MyEstimationProblemModel

Build an estimation problem on the box `[-12, -1] x [2, 4]` that starts at
`[-3.0, 2.5]` and minimizes `objective` instead of the loss. The objective
never simulates, so the problem holds an empty circuit problem, and the
annealing checks do not depend on Parts 1 and 2.
"""
function test_problem(objective::Function)::MyEstimationProblemModel
    data = (problem=MyCircuitProblemModel(), edge=1, times=[0.02], measurements=[1.0], start=[-3.0, 2.5],
            lower=[-12.0, 2.0], upper=[-1.0, 4.0], step=0.02, objective=objective)
    return build(MyEstimationProblemModel, data)
end

"""
    feedback_estimation(A::Module) -> MyEstimationProblemModel

Build the Part 3 problem: tune the Y-represses-X edge of the feedback circuit
to `data/measurements.csv`, with the zero-order hold at the run-file step.
"""
function feedback_estimation(A::Module)::MyEstimationProblemModel
    circuit = A.build(MyCellFreeCircuitModel, joinpath(DATA, "feedback.toml"), PARAMETERS)
    # A temporary folder keeps this model apart from the demo's results/feedback folder -
    generated, _ = save_and_load(A, circuit, joinpath(mktempdir(), "feedback"))
    problem = circuit_problem(A, circuit, generated, RUN_SETTINGS)
    return estimation_problem(A, problem, ESTIMATION, MEASUREMENTS; step=0.02)
end

"""
    check_annealing_factory(A::Module) -> Nothing

Build simulated annealing from `data/estimation.toml` and require an error
that names each invalid setting.
"""
function check_annealing_factory(A::Module)::Nothing
    settings = annealing_settings(ESTIMATION)
    algorithm = A.build(A.MySimulatedAnnealingAlgorithm, settings)
    expect(algorithm.candidates == settings.candidates && algorithm.seed == settings.seed &&
           algorithm.initial_temperature == settings.initial_temperature,
           "Expected the settings of data/estimation.toml in the algorithm, got $algorithm.")
    bad = ((merge(settings, (cooling_factor=1.0,)), "cooling_factor"),
           (merge(settings, (initial_temperature=1.0e-5,)), "initial_temperature"),
           (merge(settings, (candidates=0,)), "candidates"),
           (merge(settings, (step_size=0.0,)), "step_size"))
    for (data, field) in bad
        rejects(A.build, (A.MySimulatedAnnealingAlgorithm, data), field)
    end
    return nothing
end

"""
    edge_values(circuit::MyCellFreeCircuitModel) -> Vector{Tuple{Float64,Float64,Float64}}

Return the (dG, K, weight) of every edge, to detect a loss that changes the circuit.
"""
function edge_values(circuit::MyCellFreeCircuitModel)::Vector{Tuple{Float64,Float64,Float64}}
    values = Tuple{Float64,Float64,Float64}[]
    for edge in circuit.edges
        push!(values, (edge.dG, edge.K, edge.weight))
    end
    return values
end

"""
    check_loss_example(A::Module) -> Nothing

Compare the loss with known values at two points, and require a loss that
leaves the circuit of the problem unchanged.
"""
function check_loss_example(A::Module)::Nothing
    problem = feedback_estimation(A)
    before = edge_values(problem.problem.circuit)
    at_start = Base.invokelatest(A.loss, problem, problem.start)
    wanted = 2.8781629130504762
    expect(isapprox(at_start, wanted; rtol=1e-8),
           "At the starting values $(problem.start), expected loss $wanted, got $at_start.")
    elsewhere = Base.invokelatest(A.loss, problem, [-6.0, 3.5])
    wanted = 0.9039091041086298
    expect(isapprox(elsewhere, wanted; rtol=1e-8), "At x = [-6.0, 3.5], expected loss $wanted, got $elsewhere.")
    again = Base.invokelatest(A.loss, problem, problem.start)
    expect(again == at_start, "Calling loss twice at the same point gave $at_start and then $again.")
    expect(edge_values(problem.problem.circuit) == before,
           "loss changed the circuit of the problem. Change a deepcopy of the circuit problem instead.")
    return nothing
end

"""
    check_annealing_bowl(A::Module) -> Nothing

Run simulated annealing on a smooth test bowl for five seeds and require the
known minimum.
"""
function check_annealing_bowl(A::Module)::Nothing
    problem = test_problem(bowl_objective)
    for seed in 1:5
        # A fresh algorithm for each seed, so a search that changes its own settings still gets a clean start -
        algorithm = annealing_algorithm(A, ESTIMATION)
        algorithm.seed = seed
        result = solve(problem, algorithm)
        distance = sqrt((result.x[1] + 7.0)^2 + (result.x[2] - 3.2)^2)
        expect(distance <= 0.1,
               "With seed $seed, expected the minimum [-7.0, 3.2] within 0.1, got $(result.x).")
    end
    return nothing
end

"""
    check_annealing_bounds(A::Module) -> Nothing

Run simulated annealing on a bowl whose minimum lies outside the bounds, and
require every evaluated point inside them and a result at the nearest corner.
"""
function check_annealing_bounds(A::Module)::Nothing
    problem = test_problem(outside_objective)
    algorithm = annealing_algorithm(A, ESTIMATION)
    empty!(EVALUATED)
    result = solve(problem, algorithm)
    for x in EVALUATED
        inside = problem.lower[1] <= x[1] <= problem.upper[1] && problem.lower[2] <= x[2] <= problem.upper[2]
        expect(inside, "The annealing evaluated $x, outside the bounds. Redraw a candidate until it lies inside.")
    end
    distance = sqrt((result.x[1] + 1.0)^2 + (result.x[2] - 4.0)^2)
    expect(distance <= 0.1, "Expected the corner [-1.0, 4.0] within 0.1, got $(result.x).")
    return nothing
end

"""
    check_fit(A::Module) -> Nothing

Fit the Y-represses-X edge to the measurements with the settings in
`data/estimation.toml`, and require a loss at or below the limit found by the
instructor's scan.
"""
function check_fit(A::Module)::Nothing
    problem = feedback_estimation(A)
    algorithm = annealing_algorithm(A, ESTIMATION)
    result = Base.invokelatest(solve, problem, algorithm)
    expect(result.loss <= FIT_LOSS_LIMIT,
           "Expected a final loss at or below $FIT_LOSS_LIMIT, got $(result.loss) at $(result.x).")
    return nothing
end

# Part 4 checks (CHEME 5800): the text front end, with a queue, a stack, and no regular expressions -

"""
    token_queue(pairs::Vector{Tuple{String,String}}) -> MyQueue{MyToken}

Build a queue of tokens from (kind, text) pairs, so the parser checks do not
depend on the student's tokenizer.
"""
function token_queue(pairs::Vector{Tuple{String,String}})::MyQueue{MyToken}
    queue = MyQueue{MyToken}()
    for (kind, text) in pairs
        push!(queue, MyToken(kind, text))
    end
    return queue
end

"""
    check_tokenize(A::Module) -> Nothing

Tokenize a passive sentence into a queue, read keywords without regard to
case, and require an error that starts with the location for a bad character.
"""
function check_tokenize(A::Module)::Nothing
    tokens = A.tokenize("Gene R is activated by protein X.", "test.txt:1")
    expect(tokens isa MyQueue{MyToken}, "Expected tokenize to return a MyQueue{MyToken}, got a $(typeof(tokens)).")
    kinds = String[]
    texts = String[]
    while !isempty(tokens)
        token = popfirst!(tokens)
        push!(kinds, token.kind)
        push!(texts, token.text)
    end
    wanted = ["GENE", "NAME", "IS", "ACTIVATED", "BY", "PROTEIN", "NAME", "PERIOD"]
    expect(kinds == wanted, "Expected the kinds $wanted, got $kinds.")
    wanted = ["Gene", "R", "is", "activated", "by", "protein", "X", "."]
    expect(texts == wanted, "Expected the texts $wanted, got $texts.")
    tokens = A.tokenize("GENE r_2.", "test.txt:2")
    first_token = popfirst!(tokens)
    second_token = popfirst!(tokens)
    expect(first_token.kind == "GENE" && second_token.kind == "NAME" && second_token.text == "r_2",
           "Expected GENE and the name r_2 from \"GENE r_2.\", got $(first_token) and $(second_token).")
    rejects(A.tokenize, ("Gene X!", "test.txt:4"), "test.txt:4")
    rejects(A.tokenize, ("Gene Ä.", "test.txt:5"), "test.txt:5")
    return nothing
end

"""
    check_parsestatement(A::Module) -> Nothing

Parse each statement form from a queue of tokens with the supplied grammar,
and require an error that starts with the location for a bad statement.
"""
function check_parsestatement(A::Module)::Nothing
    start, table = read_grammar()
    cases = (([("GENE", "Gene"), ("NAME", "X"), ("PERIOD", ".")],
              Dict("statement" => "gene", "name" => "X")),
             ([("REPORTER", "Reporter"), ("NAME", "R"), ("PERIOD", ".")],
              Dict("statement" => "reporter", "name" => "R")),
             ([("PROTEIN", "Protein"), ("NAME", "X"), ("ACTIVATES", "activates"), ("GENE", "gene"), ("NAME", "Y"), ("PERIOD", ".")],
              Dict("statement" => "edge", "source" => "X", "target" => "Y", "effect" => "activates")),
             ([("PROTEIN", "Protein"), ("NAME", "Y"), ("REPRESSES", "represses"), ("GENE", "gene"), ("NAME", "X"), ("PERIOD", ".")],
              Dict("statement" => "edge", "source" => "Y", "target" => "X", "effect" => "represses")),
             ([("GENE", "Gene"), ("NAME", "R"), ("IS", "is"), ("ACTIVATED", "activated"), ("BY", "by"), ("PROTEIN", "protein"), ("NAME", "X"), ("PERIOD", ".")],
              Dict("statement" => "edge", "source" => "X", "target" => "R", "effect" => "activates")),
             ([("GENE", "Gene"), ("NAME", "X"), ("IS", "is"), ("REPRESSED", "repressed"), ("BY", "by"), ("PROTEIN", "protein"), ("NAME", "Y"), ("PERIOD", ".")],
              Dict("statement" => "edge", "source" => "Y", "target" => "X", "effect" => "represses")))
    for (pairs, wanted) in cases
        found = A.parsestatement(token_queue(pairs), start, table, "test.txt:1")
        expect(found == wanted, "For the tokens $pairs, expected $wanted, got $found.")
    end
    # A NAME where the grammar expects the word gene, a statement that ends early, and extra tokens -
    bad = ([("PROTEIN", "Protein"), ("NAME", "X"), ("ACTIVATES", "activates"), ("NAME", "X")],
           [("GENE", "Gene"), ("NAME", "X")],
           [("REPORTER", "Reporter"), ("NAME", "R"), ("PERIOD", "."), ("PERIOD", ".")])
    for pairs in bad
        rejects(A.parsestatement, (token_queue(pairs), start, table, "test.txt:7"), "test.txt:7")
    end
    return nothing
end

"""
    check_sentence_forms(A::Module) -> Nothing

Parse the feedback text file, which uses both the active and passive sentence forms.
"""
function check_sentence_forms(A::Module)::Nothing
    genes, reporter, edges = A.parsecircuit(joinpath(DATA, "feedback.txt"))
    expect(genes == ["X", "Y", "R"], "Expected genes [\"X\", \"Y\", \"R\"], got $genes.")
    expect(reporter == "R", "Expected reporter \"R\", got \"$reporter\".")
    found = record_edges(edges)
    wanted = Set([("X", "Y", "activates"), ("X", "R", "activates"), ("Y", "X", "represses")])
    expect(found == wanted, "Expected (source, target, effect) edges $wanted, got $found.")
    return nothing
end

"""
    check_forward_references(A::Module) -> Nothing

Parse `data/example.txt`, whose edge comes before its gene declarations, and
check the genes, the reporter, and the edge.
"""
function check_forward_references(A::Module)::Nothing
    genes, reporter, edges = A.parsecircuit(joinpath(DATA, "example.txt"))
    expect(genes == ["R", "X"], "Expected genes [\"R\", \"X\"], got $genes.")
    expect(reporter == "R", "Expected reporter \"R\", got \"$reporter\".")
    found = record_edges(edges)
    wanted = Set([("X", "R", "activates")])
    expect(length(edges) == 1, "Expected one edge, got $(length(edges)).")
    expect(found == wanted, "Expected the (source, target, effect) edge $wanted, got $found.")
    return nothing
end

"""
    check_unknown_gene_line(A::Module) -> Nothing

Require an error that starts with the file path and line 3 for an undeclared gene.
"""
function check_unknown_gene_line(A::Module)::Nothing
    path = write_fixture("Gene R.\nReporter R.\nProtein Z activates gene R.\n")
    rejects(A.parsecircuit, (path,), "$path:3")
    return nothing
end

"""
    check_bad_statements(A::Module) -> Nothing

Require errors with the file path and line 3 for an unrecognized statement
and for a duplicate gene.
"""
function check_bad_statements(A::Module)::Nothing
    path = write_fixture("Gene R.\nReporter R.\nR activates.\n")
    rejects(A.parsecircuit, (path,), "$path:3")
    path = write_fixture("Gene R.\nReporter R.\nGene R.\n")
    rejects(A.parsecircuit, (path,), "$path:3")
    return nothing
end

"""
    check_normalize(A::Module) -> Nothing

Normalize the feedback text file and compare the result with the TOML
description of the same circuit. Check the edge order separately.
"""
function check_normalize(A::Module)::Nothing
    structured = TOML.parsefile(joinpath(DATA, "feedback.toml"))
    result = TOML.parse(A.normalize(joinpath(DATA, "feedback.txt"), PARAMETERS))
    expect(result["genes"] == structured["genes"], "Expected genes $(structured["genes"]), got $(result["genes"]).")
    expect(result["reporter"] == structured["reporter"], "Expected reporter \"R\", got \"$(result["reporter"])\".")
    found = record_edges(result["edges"])
    wanted = record_edges(structured["edges"])
    expect(found == wanted, "Expected (source, target, effect) edges $wanted, got $found.")
    order = NTuple{3,String}[]
    for row in result["edges"]
        push!(order, (row["target"], row["source"], row["effect"]))
    end
    expect(issorted(order), "Expected the edges sorted by target, source, and effect, got $order.")
    return nothing
end

"""
    check_missing_edge_parameters(A::Module) -> Nothing

Require an error that names a gene when an edge has no parameters.
"""
function check_missing_edge_parameters(A::Module)::Nothing
    text = replace(read(joinpath(DATA, "feedback.txt"), String),
                   "Gene X is repressed by protein Y." => "Gene X is activated by protein Y.")
    path = write_fixture(text)
    rejects(A.normalize, (path, PARAMETERS), "Y")
    return nothing
end

"""
    check_formats_agree(A::Module) -> Nothing

Compile the text and TOML descriptions of the feedback circuit and compare
their reporter trajectories with the zero-order hold.
"""
function check_formats_agree(A::Module)::Nothing
    directory = mktempdir()
    structured_problem = compile_circuit(A, joinpath(DATA, "feedback.toml"), joinpath(directory, "structured"))
    text_problem = compile_circuit(A, joinpath(DATA, "feedback.txt"), joinpath(directory, "text"))
    hold = A.MyZeroOrderHoldAlgorithm(0.02)
    structured = Base.invokelatest(simulate_reporter, structured_problem, hold)
    text = Base.invokelatest(simulate_reporter, text_problem, hold)
    expect(length(structured.time) == length(text.time), "Expected the same sample times for both descriptions.")
    difference = maximum(abs.(structured.reporter .- text.reporter))
    expect(difference <= 1e-8, "Expected the same reporter trajectory, but the largest difference is $difference nM.")
    return nothing
end

"""
    is_identifier_character(c::Char) -> Bool

Return `true` for a character that can be part of a Julia name.
"""
function is_identifier_character(c::Char)::Bool
    return isletter(c) || isdigit(c) || c == '_' || c == '!'
end

"""
    code_uses_regex(code::AbstractString) -> Bool

Return `true` when the code of one line, with its strings and comments
removed, calls `Regex`, `match`, or `eachmatch`, or uses the `@r_str` macro.
"""
function code_uses_regex(code::AbstractString)::Bool
    if occursin("@r_str", code)
        return true
    end
    return occursin(r"(^|[^A-Za-z0-9_!])(Regex|match|eachmatch)\s*\(", code)
end

"""
    regex_hits(text::AbstractString) -> Vector{String}

Return the lines of Julia source `text` that use a regular expression: a
regex literal `r"..."`, the `@r_str` macro, or a call to `Regex`, `match`,
or `eachmatch`.

The scan walks the characters and tracks whether each one sits in code, in a
string, in a docstring or other triple-quoted string, in a character
literal, or in a comment. Only code counts, so `"\\r"`, a string that ends
in the letter r, and a docstring that mentions `match` cannot trip it, and a
one-line docstring cannot switch the scan off.
"""
function regex_hits(text::AbstractString)::Vector{String}
    hits = String[]
    lines = split(text, '\n')
    characters = collect(text)
    n = length(characters)
    state = "code"      # one of code, string, triple, comment, block
    line_number = 1
    code = Char[]       # the code characters of the current line
    flagged = false     # a regex literal started on this line
    i = 1
    while i <= n
        c = characters[i]
        if c == '\n'
            # Finish the line: record it when its code uses a regular expression -
            if flagged || code_uses_regex(String(code))
                push!(hits, String(strip(lines[line_number])))
            end
            line_number = line_number + 1
            code = Char[]
            flagged = false
            if state == "comment"
                state = "code"
            end
            i = i + 1
        elseif state == "code"
            if c == '#' && i < n && characters[i + 1] == '='
                state = "block"
                i = i + 2
            elseif c == '#'
                state = "comment"
                i = i + 1
            elseif c == '"'
                # A quote right after a lone r opens a regex literal -
                if !isempty(code) && code[end] == 'r'
                    if length(code) == 1 || !is_identifier_character(code[end - 1])
                        flagged = true
                    end
                end
                if i + 2 <= n && characters[i + 1] == '"' && characters[i + 2] == '"'
                    state = "triple"
                    i = i + 3
                else
                    state = "string"
                    i = i + 1
                end
            elseif c == '\''
                previous = ' '
                if !isempty(code)
                    previous = code[end]
                end
                if is_identifier_character(previous) || previous in (')', ']', '}', '\'')
                    # After a name or a bracket, a quote is the adjoint operator -
                    push!(code, c)
                    i = i + 1
                else
                    # A character literal: skip to its closing quote -
                    j = i + 1
                    if j <= n && characters[j] == '\\'
                        j = j + 1
                    end
                    j = j + 1
                    while j <= n && characters[j] != '\'' && characters[j] != '\n'
                        j = j + 1
                    end
                    push!(code, ' ')
                    i = j + 1
                end
            else
                push!(code, c)
                i = i + 1
            end
        elseif state == "string" || state == "triple"
            if c == '\\' && i < n && characters[i + 1] != '\n'
                # An escaped character cannot close the string -
                i = i + 2
            elseif c == '"' && state == "string"
                state = "code"
                push!(code, ' ')
                i = i + 1
            elseif c == '"' && i + 2 <= n && characters[i + 1] == '"' && characters[i + 2] == '"'
                state = "code"
                push!(code, ' ')
                i = i + 3
            else
                i = i + 1
            end
        elseif state == "block"
            if c == '=' && i < n && characters[i + 1] == '#'
                state = "code"
                i = i + 2
            else
                i = i + 1
            end
        else
            # A line comment runs to the end of the line -
            i = i + 1
        end
    end
    if flagged || code_uses_regex(String(code))
        push!(hits, String(strip(lines[line_number])))
    end
    return hits
end

"""
    included_files(text::AbstractString) -> Vector{String}

Return the paths named by the `include("...")` lines of Julia source `text`,
with or without a semicolon or a comment after the call.
"""
function included_files(text::AbstractString)::Vector{String}
    names = String[]
    for line in split(text, '\n')
        stripped = strip(line)
        if startswith(stripped, "include(\"")
            stop = findnext("\")", stripped, 10)
            if stop !== nothing
                push!(names, String(stripped[10:(first(stop) - 1)]))
            end
        end
    end
    return names
end

"""
    check_no_regex(A::Module) -> Nothing

Require a working text front end with no regular expressions in
`src/Standard.jl`, `src/Advanced.jl`, or any file they include. The front end
must parse the feedback text file first, so an unfinished stub earns no credit
here.
"""
function check_no_regex(A::Module)::Nothing
    genes, _, _ = A.parsecircuit(joinpath(DATA, "feedback.txt"))
    expect(genes == ["X", "Y", "R"], "Expected the front end to parse data/feedback.txt before the scan.")
    # The scan must pass ordinary strings and catch every kind of regex use -
    expect(isempty(regex_hits("message = \"invalid character\"")), "The regex scan flagged an ordinary string.")
    expect(isempty(regex_hits("clean = replace(line, \"\\r\" => \"\")")), "The regex scan flagged \"\\r\".")
    expect(isempty(regex_hits("spaced = \" r\" * \"\$(name)r\"")), "The regex scan flagged a string that ends in r.")
    expect(!isempty(regex_hits("pattern = r\"[A-Z]+\"")), "The regex scan missed a regex literal.")
    expect(!isempty(regex_hits("\"\"\"One-line docstring.\"\"\"\npattern = r\"[A-Z]+\"")),
           "The regex scan missed a regex literal after a one-line docstring.")
    expect(!isempty(regex_hits("pattern = @r_str(\"[A-Z]+\")")), "The regex scan missed @r_str.")
    expect(included_files("    include(\"helpers.jl\");  # helpers") == ["helpers.jl"],
           "The regex scan did not follow an include ending in a semicolon.")
    # Both files load into one module, so scan both and every file they include -
    folder = A._PRACTICUM_SOURCE_FOLDER
    files = [joinpath(folder, "Advanced.jl"), joinpath(folder, "Standard.jl")]
    for name in included_files(read(files[1], String))
        push!(files, joinpath(folder, name))
    end
    for name in included_files(read(files[2], String))
        push!(files, joinpath(folder, name))
    end
    for file in files
        hits = regex_hits(read(file, String))
        expect(isempty(hits), "$(relpath(file, ROOT)) uses a regular expression: $(first(hits, 3)). Scan the characters instead.")
    end
    return nothing
end

"""
    run_checks(A::Module, track::AbstractString, result_dir::AbstractString) -> Vector{NamedTuple}

Run the checks for one course in report order.

### Arguments
- `A` is the module with the student's methods.
- `track` is `"4800"` or `"5800"`. CHEME 5800 runs the CHEME 4800 checks
  and then the text front-end checks.
- `result_dir` is the results folder, where the Part 2 checks save the
  generated models that they test.

### Returns
One check record per check. The other temporary files and generated models
stay outside the data directory.
"""
function run_checks(A::Module, track::AbstractString, result_dir::AbstractString)::Vector{NamedTuple}
    results = NamedTuple[]
    # Part 1: build a circuit model from TOML -
    push!(results, check(check_one_gene, (A,), 1, "Read a one-gene model and resolve the reporter"))
    push!(results, check(check_feedback_order, (A,), 1, "Preserve declaration order and feedback"))
    push!(results, check(check_duplicate_gene, (A,), 1, "Reject duplicate gene names"))
    push!(results, check(check_undeclared_regulator, (A,), 1, "Reject an undeclared regulator"))
    push!(results, check(check_missing_parameter, (A,), 1, "Reject missing and invalid numerical parameters"))
    # Part 2: the generated controls, the state-space matrices, and the zero-order hold -
    push!(results, check(check_controls_example, (A, result_dir), 2, "Generated one-gene controls match the reference file"))
    push!(results, check(check_binding_order, (A, result_dir), 2, "Carry each regulator's binding order"))
    push!(results, check(check_self_edge, (A, result_dir), 2, "Generate a promoter state for a self-edge"))
    push!(results, check(check_no_parameter_values, (A,), 2, "Generated source contains no parameter values"))
    push!(results, check(check_state_matrices, (A,), 2, "State and input matrices match the one-gene values"))
    push!(results, check(check_zoh_factory, (A,), 2, "Build the zero-order hold and reject a bad step"))
    push!(results, check(check_zoh_step, (A, result_dir), 2, "One zero-order hold step matches the one-gene values"))
    push!(results, check(check_reference_values, (A,), 2, "Both circuits match independent numerical reference values"))
    # Part 3: the loss and simulated annealing -
    push!(results, check(check_annealing_factory, (A,), 3, "Build simulated annealing from estimation.toml and reject bad settings"))
    push!(results, check(check_loss_example, (A,), 3, "The loss matches known values at two points"))
    push!(results, check(check_annealing_bowl, (A,), 3, "Find the minimum of a test bowl"))
    push!(results, check(check_annealing_bounds, (A,), 3, "Keep every candidate inside the bounds"))
    push!(results, check(check_fit, (A,), 3, "Fit the feedback edge to the measurements"))
    # Part 4 (CHEME 5800): the text front end -
    if track == "5800"
        push!(results, check(check_tokenize, (A,), 4, "Tokenize a line into a queue"))
        push!(results, check(check_parsestatement, (A,), 4, "Parse each statement form with the stack"))
        push!(results, check(check_sentence_forms, (A,), 4, "Parse declarations and feedback in both sentence forms"))
        push!(results, check(check_forward_references, (A,), 4, "Resolve forward references and ignore comments"))
        push!(results, check(check_unknown_gene_line, (A,), 4, "Point to an unknown gene on the correct line"))
        push!(results, check(check_bad_statements, (A,), 4, "Point to invalid text and duplicate declarations"))
        push!(results, check(check_normalize, (A,), 4, "Normalize to the same circuit as the TOML file"))
        push!(results, check(check_missing_edge_parameters, (A,), 4, "Reject a circuit with missing edge parameters"))
        push!(results, check(check_formats_agree, (A,), 4, "Text and TOML descriptions give the same reporter trajectory"))
        push!(results, check(check_no_regex, (A,), 4, "Use no regular expressions"))
    end
    return results
end
