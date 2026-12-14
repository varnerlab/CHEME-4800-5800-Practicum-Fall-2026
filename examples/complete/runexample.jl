# The worked circuit connects three genes. Protein A activates B, and protein B
# both represses A and activates reporter G. Parts 1–3 build the circuit,
# simulate G, and fit the feedback from B to A using measurements of G.
# Part 4 reads the same wiring from sentences.
include("Include.jl"); # selected_track reads TRACK.txt and load_assignment loads that course's methods
include("src/Workflow.jl"); # defines compile_circuit, simulate_reporter, and estimation_problem

# ----------------------------------------------------------------------------
# Display helpers
# ----------------------------------------------------------------------------

"""
    show_circuit(problem::MyCircuitProblemModel) -> Nothing

Print the wiring of the compiled circuit. The `compile_circuit(...)` function
returns a `MyCircuitProblemModel` containing the circuit, state labels, reporter
row, initial concentrations (nM), duration (h), and functions used by the solver.
Each edge stores its source and target as gene indices. The printed sentence identifies
which protein regulates which gene and whether it activates or represses it.

The reporter index refers to a row of the full state vector. In the worked
circuit, genes A, B, and G have indices 1, 2, and 3. The three mRNA rows
come first, followed by the three protein rows, so protein G is in row 6.
"""
function show_circuit(problem::MyCircuitProblemModel)::Nothing

    # Store one name per gene so the edge indices can be read as sentences -
    names::Vector{String} = String[]; # names[j] will hold the name of the gene at index j in the circuit model

    # Collect the gene names in the order used for circuit indices -
    for gene ∈ problem.circuit.genes
        push!(names, gene.name)
    end

    # Show the gene order beside the reporter protein's solution row -
    println("Genes in declaration order: ", join(names, ", "))
    println("Reporter state: ", problem.reporter, " (", problem.labels[problem.reporter], ")") # labels maps solution rows to state names, e.g., row 6 to p_G

    # In the worked circuit, source 2 and target 1 mean protein B regulates gene A.
    # The effect field supplies the verb "activates" or "represses".
    for edge ∈ problem.circuit.edges
        println("Protein ", names[edge.source], " ", edge.effect, " gene ", names[edge.target], ".")
    end

    return nothing
end

"""
    show_control_example(circuit::MyCellFreeCircuitModel) -> Nothing

Read one term of the generated promoter control. In the supplied circuit,
the line for `u[1]` computes gene A's promoter activity. The first edge,
`P.edges[1]`, supplies the parameters for B binding to A. Its binding tuple
starts with 2 because `proteins[2]` holds the concentration of protein B.
"""
function show_control_example(circuit::MyCellFreeCircuitModel)::Nothing

    # With no regulatory edges, each generated control contains only the leak term -
    if isempty(circuit.edges)
        println("Each control contains a leak state. The empty tuple () means it binds no protein.")
        return nothing
    end

    # Follow the first compiled edge from its target promoter to its regulator concentration -
    edge::MyRegulatoryEdgeModel = circuit.edges[1]; # P.edges[1] in the generated code
    target::String = circuit.genes[edge.target].name; # gene whose activity is written to u
    source::String = circuit.genes[edge.source].name; # gene that makes the protein bound to the promoter
    protein_row::Int = length(circuit.genes) + edge.source; # all mRNA rows precede the protein rows in x
    println("\nRead the line for u[", edge.target, "], the promoter activity of gene ", target, ".")
    println("  The leak term (leak_weight, true, ()) can transcribe with no protein bound.")
    println("  P.edges[1] supplies the weight, half-binding concentration K, and Hill exponent n for protein ", source, ".")
    println("  The binding tuple starts with ", edge.source, ", so control reads proteins[", edge.source,
        "] = x[", protein_row, "], the concentration of protein ", source, ".")

    # Promoter activity is the fraction of the total state weight that can transcribe -
    println("  Promoter activity = weight of active states / weight of all states.")

    # Only an activating edge adds its bound state's weight to the active fraction's numerator -
    if edge.effect == "represses"
        println("  false means the bound promoter cannot transcribe. Its weight counts only in the denominator.")
    else
        println("  true means the bound promoter can transcribe. Its weight counts in both numerator and denominator.")
    end

    return nothing
end

"""
    show_initial_reporter_rates(problem::MyCircuitProblemModel,
                                A::Matrix{Float64}, B::Matrix{Float64}) -> Nothing

Use the reporter rows of the two matrices to calculate production at time zero.
For reporter gene j, transcription uses its promoter activity u[j]. Translation
uses its mRNA concentration x[j]. Each product gives a production rate in nM/h.
The diagonal entries of A account separately for mRNA and protein decay.
"""
function show_initial_reporter_rates(
    problem::MyCircuitProblemModel,
    A::Matrix{Float64},
    B::Matrix{Float64},
)::Nothing

    # Find the reporter's mRNA and protein rows, then evaluate the promoter activities at the initial concentrations -
    j::Int = problem.circuit.reporter; # gene j also occupies mRNA row j
    protein_row::Int = problem.reporter; # row of the reporter protein in x and A
    name::String = problem.circuit.genes[j].name; # reporter gene in declaration order
    u::Vector{Float64} = zeros(length(problem.circuit.genes)); # one promoter activity per gene
    problem.controls!(u, problem.initial, problem.circuit);

    # Transcription scales the fully active transcription rate by the fraction of active promoters -
    tx_limit::Float64 = B[j, j]; # maximum reporter mRNA production rate (nM/h)
    activity::Float64 = u[j]; # active fraction for this reporter promoter at 0 h
    @printf("%s mRNA production at 0 h: B[%d,%d] × u[%d] = %.2f nM/h × %.5f = %.2f nM/h\n",
        name, j, j, j, tx_limit, activity, tx_limit * activity)

    # Translation scales the current protein production rate per mRNA by the amount of reporter mRNA -
    tl_coefficient::Float64 = A[protein_row, j]; # reporter protein production per unit of reporter mRNA (1/h)
    mrna::Float64 = problem.initial[j]; # reporter mRNA concentration at 0 h (nM)
    @printf("%s protein production at 0 h: A[%d,%d] × x[%d] = %.3f /h × %.2f nM = %.2f nM/h\n",
        name, protein_row, j, j, tl_coefficient, mrna, tl_coefficient * mrna)

    return nothing
end

"""
    print_rows(label::AbstractString, matrix::AbstractMatrix{<:Real}) -> Nothing

Print `label` above `matrix`, with one state per row and four digits after
the decimal point. The state labels printed by `show_simulation(...)` give
the row order for both matrices. Columns of the state matrix correspond
to states. Columns of the input matrix correspond to genes.
"""
function print_rows(label::AbstractString, matrix::AbstractMatrix{<:Real})::Nothing

    println(label)

    # Print one matrix row per state in the solution -
    for row ∈ axes(matrix, 1)

        # Place the entries for this state side by side in column order -
        for column ∈ axes(matrix, 2)

            # @printf prints the number to the screen. Here "%12.4f" shows four decimal
            # places and pads the entry to at least 12 characters so the columns line up.
            @printf("%12.4f", matrix[row, column])
        end
        println()
    end

    return nothing
end

"""
    show_solver_comparison(assignment::Module, problem::MyCircuitProblemModel,
                           starting::MyReporterTrajectoryModel, reference_step::Float64,
                           comparison_steps::Vector{Float64}) -> Nothing

Compare predicted reporter concentrations (nM) at times sampled by both
solvers. The starting trajectory already contains the zero-order hold prediction
at the reference step (h). Run Tsit5 at that step, then report the largest
absolute difference at a shared time for each requested zero-order hold step.

For example, if Tsit5 samples every 0.025 h, its first three samples are at
0, 0.025, and 0.050 h. A zero-order hold sample at 0.050 h can be compared
with Tsit5 sample 3. A sample at 0.040 h has no Tsit5 sample at the same time.
"""
function show_solver_comparison(
    assignment::Module,
    problem::MyCircuitProblemModel,
    starting::MyReporterTrajectoryModel,
    reference_step::Float64,
    comparison_steps::Vector{Float64},
)::Nothing

    # Simulate the reporter with Tsit5 at reference_step. Each zero-order hold run
    # will be compared with these concentrations at the times the two runs share.
    tsit5 = MyTsit5Algorithm(reference_step);
    reference = simulate_reporter(problem, tsit5);
    println("Zero-order hold step (h)\tLargest difference from Tsit5 at shared sample times (nM)")

    # Compare the starting trajectory or a trajectory computed at another step size -
    for step ∈ comparison_steps

        # The starting simulation used reference_step. Reuse those concentrations when the steps agree -
        comparison::MyReporterTrajectoryModel = starting;

        # A different step changes when the zero-order hold updates the concentrations -
        if step != reference_step
            hold::AbstractSimulationAlgorithm = assignment.MyZeroOrderHoldAlgorithm(step);
            comparison = simulate_reporter(problem, hold);
        end

        # Accumulate the maximum reporter difference for this step size -
        largest = 0.0; # largest absolute difference (nM) for this step size

        # Find the largest reporter difference among samples shared with Tsit5 -
        for i ∈ eachindex(comparison.time)

            # Time zero is reference sample 1, so add one to the number of elapsed steps -
            time = comparison.time[i]; # elapsed time (h) of sample i in this zero-order hold run
            elapsed_steps = round(Int, time / reference_step);
            j = elapsed_steps + 1; # the initial reporter sample has index 1

            # Skip times between reference samples. Allow 1e-10 h for floating-point roundoff -
            if abs(time - reference.time[j]) > 1.0e-10
                continue
            end

            # Keep the largest concentration difference found at a shared time -
            difference = abs(comparison.reporter[i] - reference.reporter[j]); # reporter concentrations (nM) at the same time on the two grids
            largest = max(largest, difference);
        end

        # Print the maximum difference for this zero-order hold step -
        @printf("%.3f\t%.4f\n", step, largest)
    end

    return nothing
end

"""
    show_simulation(assignment::Module, problem::MyCircuitProblemModel,
                    settings::AbstractString, output::AbstractString) -> MyReporterTrajectoryModel

Simulate the reporter in the compiled `problem` using the zero-order hold from
the course module `assignment`. The file at `settings` supplies the step sizes,
and `output` is the folder that contains the generated controls.

### Reading the matrices
At time zero the concentration balance is `dx/dt = A * x + B * u`, where
`x` contains mRNA and protein concentrations (nM) and `u` contains one
promoter activity per gene. The entries of `A` (1/h) multiply concentrations.
For example, in the worked circuit, multiplying `A[6, 3]` by the concentration
of G mRNA gives the rate of G protein production (nM/h). With the default
initial conditions, this rate starts at zero because G mRNA starts at zero.
The entry `B[3, 3]` multiplies G's promoter activity to give the rate of
G mRNA production (nM/h).

### Reading the simulation results
The `simulate_reporter(...)` function solves for all concentrations and takes
the reporter protein's row across all sample times. This is the trajectory
before fitting. Save it in `reporter.csv`, print its peak, and return it so
Part 3 can compare the same predictions with the fitted curve and measurements.

The zero-order hold keeps the state matrix and promoter activities fixed
during each step. The `show_solver_comparison(...)` function shows how the
reporter prediction changes with step size by comparing it with Tsit5.
"""
function show_simulation(
    assignment::Module,
    problem::MyCircuitProblemModel,
    settings::AbstractString,
    output::AbstractString,
)::MyReporterTrajectoryModel

    # Print the Julia code that computes each gene's promoter activity from regulator concentrations -
    model_path::String = joinpath(output, "GeneratedModel.jl");
    println("Generated model: ", model_path)
    print(read(model_path, String))
    show_control_example(problem.circuit)

    # The state labels identify the rows of both matrices. For reporter G in this example,
    # A[6, 3] multiplies G mRNA to give protein production, and B[3, 3] multiplies
    # G's promoter activity to give mRNA production. Both products are in nM/h.
    println("\nState order: ", join(problem.labels, ", "))
    println("Initial concentrations (nM): ", join(problem.initial, "\t"))
    state_count::Int = length(problem.initial);
    A::Matrix{Float64} = zeros(state_count, state_count); # one row and one column for each state
    problem.statematrix!(A, problem.initial, 0.0, problem.circuit); # fill A at time zero (1/h)
    B::Matrix{Float64} = problem.inputmatrix(problem.circuit); # one column per gene's transcription control (nM/h)
    print_rows("State matrix A at 0 h", A)
    print_rows("Input matrix B at 0 h (columns in gene order)", B)
    show_initial_reporter_rates(problem, A, B)

    # Simulate with the edge parameters from the input file to get the starting reporter curve -
    run_settings::Dict{String,Any} = TOML.parsefile(settings);
    step::Float64 = run_settings["step"]; # hours per integration step
    hold::AbstractSimulationAlgorithm = assignment.MyZeroOrderHoldAlgorithm(step);
    starting::MyReporterTrajectoryModel = simulate_reporter(problem, hold);

    # Read the highest sampled reporter concentration and the time of that same sample -
    peak_sample::Int = argmax(starting.reporter); # position of the peak in the simulated reporter vector
    peak::Float64 = starting.reporter[peak_sample]; # peak reporter protein concentration (nM)
    peak_time::Float64 = starting.time[peak_sample]; # elapsed time at the peak (h)
    @printf("\nZero-order hold peak: %.4f nM at %.3f h (step %.3f h)\n", peak, peak_time, step)

    # Each CSV row pairs a sample time with its predicted reporter concentration -
    table::DataFrame = DataFrame();
    table.time_h = starting.time; # elapsed time (h)
    table.reporter_nM = starting.reporter; # reporter concentration before fitting (nM)
    reporter_path::String = joinpath(output, "reporter.csv");
    CSV.write(reporter_path, table);
    println("Starting reporter trajectory: ", reporter_path)

    # Compare each requested zero-order hold step with Tsit5 at the run-file step -
    comparison_steps::Vector{Float64} = run_settings["comparison_steps"]; # zero-order hold step sizes (h)
    show_solver_comparison(assignment, problem, starting, step, comparison_steps)

    return starting
end

"""
    show_fit_comparison(estimation::MyEstimationProblemModel, starting::MyReporterTrajectoryModel,
                        fitted::MyReporterTrajectoryModel, output::AbstractString) -> Nothing

Pair each reporter measurement with the starting and fitted predictions at the
same time. Write all pairs to `fit.csv` and print one observation from the middle
of the table. For the supplied data this is the measurement at 3 h.
"""
function show_fit_comparison(
    estimation::MyEstimationProblemModel,
    starting::MyReporterTrajectoryModel,
    fitted::MyReporterTrajectoryModel,
    output::AbstractString,
)::Nothing

    # Make space for one starting and one fitted prediction per measurement -
    count::Int = length(estimation.times);
    before::Vector{Float64} = zeros(count);
    after::Vector{Float64} = zeros(count);

    # Visit the same measurement rows as the loss function, including the first observation -
    measurement_rows::Vector{Int} = range(1, stop=count) |> collect;

    # Read each trajectory at the simulation sample that corresponds to this measurement time -
    for row ∈ measurement_rows
        t::Float64 = estimation.times[row]; # elapsed time (h) in this measurement row
        sample::Int = 1 + round(Int, t / estimation.step); # sample 1 is at 0 h
        before[row] = starting.reporter[sample]; # prediction at t with the input parameters (nM)
        after[row] = fitted.reporter[sample]; # prediction at t with the fitted parameters (nM)
    end

    # Keep times, predictions and observations side by side so students can plot both curves against the data -
    table::DataFrame = DataFrame();
    table.time_h = estimation.times; # observation times from the measurement file (h)
    table.starting_nM = before; # predicted reporter before fitting (nM)
    table.fitted_nM = after; # predicted reporter after fitting (nM)
    table.measured_nM = estimation.measurements; # observed reporter at the same times (nM)
    path::String = joinpath(output, "fit.csv");
    CSV.write(path, table);

    # Print one row in full. For 24 measurements the first middle row is row 12 -
    middle::Int = (count + 1) ÷ 2; # integer division gives row 12 for 24 measurements and row 13 for 25
    @printf("Reporter at %.3f h: starting %.2f nM, fitted %.2f nM, measured %.2f nM\n",
        estimation.times[middle], before[middle], after[middle], estimation.measurements[middle])
    println("Comparison at every measurement time: ", path)

    return nothing
end

"""
    show_fit(assignment::Module, problem::MyCircuitProblemModel, settings::AbstractString,
             estimation_file::AbstractString, measurement_file::AbstractString,
             starting::MyReporterTrajectoryModel, output::AbstractString) -> Nothing

Estimate two parameters for the edge selected in `estimation_file`. In the
worked example, the question is how strongly protein B represses gene A.
Changing that feedback changes how much B is available to activate G, so
the synthetic measurements of reporter G tell us how well a trial pair fits.

The loss function is the objective function that simulated annealing tries
to minimize. For each trial, the solver runs `problem` with the proposed
parameters and the step from `settings`. At each time in `measurement_file`,
the loss adds `((measured - predicted) / mbig)^2`, where `mbig` is the
largest measured reporter concentration. A smaller sum means the trial
predicts the measurements more closely overall.

The starting line reports the edge parameters from the circuit. The fitted
line reports the best pair found by the search. Both lines give the Gibbs
energy `dG` of the bound promoter state (kJ/mol), the regulator concentration
at half binding `K` (nM), and the loss at that pair. Simulate the best pair
once more to compare its reporter concentrations with the starting curve and
the measurements in `fit.csv`.
"""
function show_fit(
    assignment::Module,
    problem::MyCircuitProblemModel,
    settings::AbstractString,
    estimation_file::AbstractString,
    measurement_file::AbstractString,
    starting::MyReporterTrajectoryModel,
    output::AbstractString,
)::Nothing

    # The time_h and reporter_nM columns in measurements.csv give the points to fit.
    # In this example, the [fit] table in estimation.toml selects B repressing A
    # and sets the allowed range for each of its two parameters, dG and K.
    estimation::MyEstimationProblemModel = estimation_problem(
        assignment, # course module that supplies the loss function
        problem, # compiled circuit whose reporter predictions will be scored
        estimation_file, # names the edge to fit and gives its parameter bounds
        measurement_file; # sample times (h) and measured reporter concentrations (nM)
        step=run_step(settings) # integrate the trial circuit at the run-file step (h)
    );

    # Print the regulatory interaction whose parameters will be fitted -
    edge::MyRegulatoryEdgeModel = problem.circuit.edges[estimation.edge]; # estimation.edge is the position of the edge to fit
    source::String = problem.circuit.genes[edge.source].name; # gene that produces the regulator protein
    target::String = problem.circuit.genes[edge.target].name; # gene whose promoter the regulator binds
    println("\nPart 3 — Fit the edge where protein ", source, " ", edge.effect, " gene ", target)
    println("Edge and bounds from ", relpath(estimation_file, ROOT), ", reporter measurements from ", relpath(measurement_file, ROOT))

    # Compute the starting loss by comparing the reporter predictions at the
    # measurement times with the measured concentrations, using dG and K from parameters.toml.
    start_loss::Float64 = estimation.objective(estimation, estimation.start);
    @printf("Starting dG = %.4f kJ/mol, K = %.2f nM, loss = %.6g\n", edge.dG, edge.K, start_loss)
    @printf("Starting search coordinates [dG, log10(K)] = [%.4f, %.4f]\n",
        estimation.start[1], # Gibbs energy from the parameter file (kJ/mol)
        estimation.start[2] # base-10 logarithm of the numerical K in nM
    )

    # At each trial, simulate the reporter with a proposed dG and K. The search returns
    # the pair with the smallest loss it found against the measured reporter concentrations.
    algorithm::AbstractEstimationAlgorithm = annealing_algorithm(assignment, estimation_file);
    result::NamedTuple = solve(estimation, algorithm);

    # The search uses [dG, log10(K)]. Convert the second coordinate back to K for the printed result -
    @printf("Fitted dG = %.4f kJ/mol, K = %.2f nM, loss = %.6g\n",
        result.x[1], # Gibbs energy of the regulator-bound state (kJ/mol)
        10.0^result.x[2], # regulator concentration at half binding (nM)
        result.loss # scaled sum of squared reporter errors at this pair
    );

    # A percentage needs a positive starting loss. A zero loss means every sampled prediction already fits -
    if start_loss > 0
        reduction::Float64 = 100 * (start_loss - result.loss) / start_loss;
        @printf("Loss reduction from the starting guess = %.2f%%\n", reduction)
    end

    # Run the circuit with the best pair so we can see which reporter concentrations produced the fitted loss -
    fitted_problem::MyCircuitProblemModel = deepcopy(problem);
    setedge!(fitted_problem.circuit, estimation.edge, result.x); # install the fitted dG and K on the selected edge
    hold::AbstractSimulationAlgorithm = assignment.MyZeroOrderHoldAlgorithm(estimation.step);
    fitted::MyReporterTrajectoryModel = simulate_reporter(fitted_problem, hold);
    show_fit_comparison(estimation, starting, fitted, output)

    return nothing
end

"""
    show_parser(assignment::Module, text_file::AbstractString,
                parameters::AbstractString, output::AbstractString) -> Nothing

Show how the CHEME 5800 functions in `assignment` translate the sentences in
`text_file` into circuit TOML. For the first statement, the terminal shows
each token's kind and its original text. For example, the line `Gene A.`
produces the three kinds `GENE`, `NAME`, and `PERIOD`.

The next block pairs each sentence with the record the parser builds from it.
For example, the sentence `Gene A is repressed by protein B.` gives an edge
with source B, target A, and effect `"represses"`. The circuit builder checks
the translated circuit against the file at `parameters` before the script
writes `Circuit.toml` in the `output` folder.
"""
function show_parser(
    assignment::Module,
    text_file::AbstractString,
    parameters::AbstractString,
    output::AbstractString,
)::Nothing

    records = String[]; # each input statement alongside its parsed record
    path = joinpath(output, "Circuit.toml"); # TOML file for the genes, reporter, and edges read from text_file

    println("\nPart 4 — Translate ", relpath(text_file, ROOT), " into ", relpath(path, ROOT), " (CHEME 5800 only)")
    start, table = read_grammar(); # data/grammar.toml specifies which words can follow "Gene", "Protein", or "Reporter"

    # Parse the circuit one source line at a time so errors retain their line numbers -
    for (number, raw) ∈ enumerate(eachline(text_file))

        # Drop the comment, keeping the original line number for parser errors -
        line = strip(first(split(raw, '#'; limit=2)))

        # Skip lines with no statement after removing the comment -
        if isempty(line)
            continue
        end

        # Convert this sentence to the queue that the parser will consume -
        location::String = "$text_file:$number";
        tokens::MyQueue{MyToken} = assignment.tokenize(line, location);

        # Show the first statement's tokens in reading order before the parser removes them -
        if isempty(records)
            println("Tokens for ", line)
            println("Kind\tText")

            # The queue stores the next unread token first in its items vector -
            for token ∈ tokens.items
                println(token.kind, "\t", token.text)
            end
        end

        # Parse this queue and keep the record alongside its source sentence -
        record = assignment.parsestatement(tokens, start, table, location)
        push!(records, "$line  $record")
    end

    println("\nStatement records")

    # Print each source sentence beside its parsed record -
    for row ∈ records
        println(row)
    end

    # Translate the sentences to TOML. Before returning that text, normalize checks
    # that the parameter file supplies values for the declared genes and regulatory edges.
    source = assignment.normalize(text_file, parameters)
    write(path, source)
    println("\nNormalized TOML: ", path)
    print(source)

    return nothing
end

# ----------------------------------------------------------------------------
# Run the worked example
# ----------------------------------------------------------------------------

# Both tracks use Standard.jl for Parts 1–3. The 5800 track also loads Advanced.jl for Part 4 -
track::String = selected_track(String[]); # course number in TRACK.txt
assignment::Module = load_assignment(track);
output::String = joinpath(ROOT, "results"); # destination for the generated controls, simulation and fit

# Read the genes and regulatory edges from data/circuit.toml and their parameter values from
# data/parameters.toml. From those edges, write the controls! function in results/GeneratedModel.jl.
# For example, the B-represses-A edge tells controls! to use protein B's concentration when
# computing gene A's promoter activity. The compiler loads the file and stores the function in `problem.controls!`.
circuit_file::String = joinpath(DATA, "circuit.toml");
println("Part 1 — Build the circuit from ", relpath(circuit_file, ROOT), " and ", relpath(PARAMETERS, ROOT))
problem::MyCircuitProblemModel = compile_circuit(
    assignment, # supplies the worked circuit builder, code generator, and matrix functions
    circuit_file, # declares A, B, and G, selects reporter G, and lists the three edges
    output; # GeneratedModel.jl also records the state labels and the reporter's row index
    parameters=PARAMETERS, # supplies reaction conditions, gene parameters, and binding parameters for each edge
    settings=RUN_SETTINGS # data/run.toml supplies the initial concentrations (nM) and simulation duration (h)
);
show_circuit(problem)

# Simulate the circuit from Part 1 with the starting concentrations and solver step in the run file -
println("\nPart 2 — Simulate the circuit from Part 1 using ", relpath(RUN_SETTINGS, ROOT))
starting::MyReporterTrajectoryModel = show_simulation(assignment, problem, RUN_SETTINGS, output);

# Compare the starting and fitted predictions for that circuit at the times sampled in the measurement file -
show_fit(assignment, problem, RUN_SETTINGS, ESTIMATION, MEASUREMENTS, starting, output)

# In Part 4, translate data/circuit.txt into results/Circuit.toml using the 5800 parser -
if track == "5800"
    show_parser(assignment, joinpath(DATA, "circuit.txt"), PARAMETERS, output)
end
