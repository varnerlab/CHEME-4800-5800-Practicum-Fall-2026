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

    names = String[]; # names[j] will hold the name of the gene at index j in the circuit model

    println("Part 1 — Build the circuit")
    for gene ∈ problem.circuit.genes
        push!(names, gene.name)
    end
    println("Genes in declaration order: ", join(names, ", "))
    println("Reporter state: ", problem.reporter, " (", problem.labels[problem.reporter], ")")

    # In the worked circuit, source 2 and target 1 mean protein B regulates gene A.
    # The effect field supplies the verb "activates" or "represses".
    for edge ∈ problem.circuit.edges
        println("Protein ", names[edge.source], " ", edge.effect, " gene ", names[edge.target], ".")
    end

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
    for row ∈ axes(matrix, 1)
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
                           reference_step::Float64, comparison_steps::Vector{Float64}) -> Nothing

Compare predicted reporter concentrations (nM) at times sampled by both
solvers. Run Tsit5 once with the reference step (h). For each zero-order hold
step, print the largest absolute concentration difference at a shared time.

For example, if Tsit5 samples every 0.025 h, its first three samples are at
0, 0.025, and 0.050 h. A zero-order hold sample at 0.050 h can be compared
with Tsit5 sample 3. A sample at 0.040 h has no Tsit5 sample at the same time.
"""
function show_solver_comparison(
    assignment::Module,
    problem::MyCircuitProblemModel,
    reference_step::Float64,
    comparison_steps::Vector{Float64},
)::Nothing

    # Simulate the reporter with Tsit5 at reference_step. Each zero-order hold run
    # will be compared with these concentrations at the times the two runs share.
    tsit5 = MyTsit5Algorithm(reference_step);
    reference = simulate_reporter(problem, tsit5);
    println("Zero-order hold step (h)\tLargest difference from Tsit5 at shared sample times (nM)")

    for step ∈ comparison_steps
        hold = assignment.MyZeroOrderHoldAlgorithm(step);
        comparison = simulate_reporter(problem, hold);
        largest = 0.0; # largest absolute difference (nM) for this step size

        for i ∈ eachindex(comparison.time)
            # Time zero is reference sample 1, so add one to the number of elapsed steps -
            time = comparison.time[i];
            elapsed_steps = round(Int, time / reference_step);
            j = elapsed_steps + 1;

            # Skip times between reference samples. Allow 1e-10 h for floating-point roundoff -
            if abs(time - reference.time[j]) > 1.0e-10
                continue
            end

            difference = abs(comparison.reporter[i] - reference.reporter[j]);
            largest = max(largest, difference);
        end

        @printf("%.3f\t%.4f\n", step, largest)
    end

    return nothing
end

"""
    show_simulation(assignment::Module, problem::MyCircuitProblemModel,
                    settings::AbstractString, output::AbstractString) -> Nothing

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
The `solve(...)` function returns the sample times and a concentration matrix.
Each column of `model` is one sample. For example, `model[6, 1]` gives the
initial G protein concentration in the worked circuit. Taking the reporter
row across all columns gives the concentrations saved in `reporter.csv`.
The terminal shows the largest of those concentrations and the time it occurred.

The zero-order hold keeps the state matrix and promoter activities fixed
during each step. The `show_solver_comparison(...)` function shows how the
reporter prediction changes with step size by comparing it with Tsit5.
"""
function show_simulation(
    assignment::Module,
    problem::MyCircuitProblemModel,
    settings::AbstractString,
    output::AbstractString,
)::Nothing

    # Print the Julia code that computes each gene's promoter activity from regulator concentrations -
    model_path = joinpath(output, "GeneratedModel.jl");
    println("\nPart 2 — Generate the controls and simulate the reporter")
    println("Generated model: ", model_path)
    print(read(model_path, String))

    # The state labels identify the rows of both matrices. For reporter G in this example,
    # A[6, 3] multiplies G mRNA to give protein production, and B[3, 3] multiplies
    # G's promoter activity to give mRNA production. Both products are in nM/h.
    println("\nState order: ", join(problem.labels, ", "))
    println("Initial concentrations (nM): ", join(problem.initial, "\t"))
    state_count = length(problem.initial);
    A = zeros(state_count, state_count); # one row and one column for each state
    problem.statematrix!(A, problem.initial, 0.0, problem.circuit); # fill A at time zero (1/h)
    B = problem.inputmatrix(problem.circuit); # one column per gene's transcription control (nM/h)
    print_rows("State matrix A at 0 h", A)
    print_rows("Input matrix B at 0 h (columns in gene order)", B)

    # Starting from problem.initial, advance the mRNA and protein concentrations
    # by step hours at a time. Column k of model holds those concentrations at time[k].
    run_settings = TOML.parsefile(settings);
    step::Float64 = run_settings["step"]; # hours per integration step
    hold = assignment.MyZeroOrderHoldAlgorithm(step);
    time, model = solve(problem, hold);

    # Read one row of the solution. The colon selects every time sample in that row -
    reporter_row = problem.reporter;
    reporter = model[reporter_row, :]; # predicted reporter protein concentrations (nM)
    peak_sample = argmax(reporter); # index of the highest sampled concentration
    peak = reporter[peak_sample];
    peak_time = time[peak_sample]; # time and concentration use the same sample index
    @printf("\nZero-order hold peak: %.4f nM at %.3f h (step %.3f h)\n", peak, peak_time, step)

    # Each CSV row pairs a sample time with its predicted reporter concentration -
    table = DataFrame();
    table.time_h = time; # elapsed time (h)
    table.reporter_nM = reporter; # concentration at that time (nM)
    reporter_path = joinpath(output, "reporter.csv");
    CSV.write(reporter_path, table);
    println("Reporter trajectory: ", reporter_path)

    comparison_steps::Vector{Float64} = run_settings["comparison_steps"]; # zero-order hold step sizes (h)
    show_solver_comparison(assignment, problem, step, comparison_steps)

    return nothing
end

"""
    show_fit(assignment::Module, problem::MyCircuitProblemModel, settings::AbstractString,
             estimation_file::AbstractString, measurement_file::AbstractString) -> Nothing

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
at half binding `K` (nM), and the loss at that pair.
"""
function show_fit(
    assignment::Module,
    problem::MyCircuitProblemModel,
    settings::AbstractString,
    estimation_file::AbstractString,
    measurement_file::AbstractString,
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

    edge = problem.circuit.edges[estimation.edge]; # estimation.edge is the position of the edge to fit
    source = problem.circuit.genes[edge.source].name; # gene that produces the regulator protein
    target = problem.circuit.genes[edge.target].name; # gene whose promoter the regulator binds
    println("\nPart 3 — Fit the edge where protein ", source, " ", edge.effect, " gene ", target)

    # Compute the starting loss by comparing the reporter predictions at the
    # measurement times with the measured concentrations, using dG and K from parameters.toml.
    start_loss = estimation.objective(estimation, estimation.start)
    @printf("Starting dG = %.4f kJ/mol, K = %.2f nM, loss = %.6g\n", edge.dG, edge.K, start_loss)

    # At each trial, simulate the reporter with a proposed dG and K. The search returns
    # the pair with the smallest loss it found against the measured reporter concentrations.
    algorithm = annealing_algorithm(assignment, estimation_file)
    result = solve(estimation, algorithm)

    # The search uses [dG, log10(K)]. Convert the second coordinate back to K for the printed result -
    @printf("Fitted dG = %.4f kJ/mol, K = %.2f nM, loss = %.6g\n",
        result.x[1], # Gibbs energy of the regulator-bound state (kJ/mol)
        10.0^result.x[2], # regulator concentration at half binding (nM)
        result.loss # scaled sum of squared reporter errors at this pair
    );

    # A percentage needs a positive starting loss. A zero loss means every sampled prediction already fits -
    if start_loss > 0
        reduction = 100 * (start_loss - result.loss) / start_loss;
        @printf("Loss reduction from the starting guess = %.2f%%\n", reduction)
    end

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

    println("\nPart 4 — Compile the circuit from text (CHEME 5800 only)")
    start, table = read_grammar(); # data/grammar.toml specifies which words can follow "Gene", "Protein", or "Reporter"

    for (number, raw) ∈ enumerate(eachline(text_file))
        # Drop the comment, keeping the original line number for parser errors -
        line = strip(first(split(raw, '#'; limit=2)))
        if isempty(line)
            continue
        end
        location = "$text_file:$number"

        # Display the tokens of the first statement in the order they leave the queue -
        if isempty(records)
            println("Tokens for ", line)
            println("Kind\tText")
            tokens = assignment.tokenize(line, location)
            while !isempty(tokens)
                token = popfirst!(tokens)
                println(token.kind, "\t", token.text)
            end
        end

        # Displaying the first line emptied its queue. Tokenize each line here for the parser -
        tokens = assignment.tokenize(line, location)
        record = assignment.parsestatement(tokens, start, table, location)
        push!(records, "$line  $record")
    end

    println("\nStatement records")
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
output::String = joinpath(ROOT, "results"); # destination for the generated Julia code and reporter.csv

# Read the genes and regulatory edges from data/circuit.toml and their parameter values from
# data/parameters.toml. From those edges, write the controls! function in results/GeneratedModel.jl.
# For example, the B-represses-A edge tells controls! to use protein B's concentration when
# computing gene A's promoter activity. The compiler loads the file and stores the function in `problem.controls!`.
problem::MyCircuitProblemModel = compile_circuit(
    assignment, # supplies the worked circuit builder, code generator, and matrix functions
    joinpath(DATA, "circuit.toml"), # declares A, B, and G, selects reporter G, and lists the three edges
    output; # GeneratedModel.jl also records the state labels and the reporter's row index
    parameters=PARAMETERS, # supplies reaction conditions, gene parameters, and binding parameters for each edge
    settings=RUN_SETTINGS # data/run.toml supplies the initial concentrations (nM) and simulation duration (h)
);
show_circuit(problem)

# When these calls start, compile_circuit has already loaded controls! from results/GeneratedModel.jl.
# The simulation and each fitting trial use it to compute promoter activity from the current protein concentrations.
show_simulation(assignment, problem, RUN_SETTINGS, output)
show_fit(assignment, problem, RUN_SETTINGS, ESTIMATION, MEASUREMENTS)

# In Part 4, translate data/circuit.txt into results/Circuit.toml using the 5800 parser -
if track == "5800"
    show_parser(assignment, joinpath(DATA, "circuit.txt"), PARAMETERS, output)
end
