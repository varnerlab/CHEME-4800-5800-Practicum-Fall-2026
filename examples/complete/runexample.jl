include("Include.jl"); # load the practicum environment and track selection functions
include("src/Workflow.jl"); # load the circuit compilation, simulation, and fitting functions

"""
    show_circuit(problem)

Print the gene names in declaration order, the reporter's state index, and the wiring.
"""
function show_circuit(problem)

    # initialize -
    names = String[]; # look up each edge's source and target by gene index

    # The factory stores genes in the order given in the circuit file -
    println("Part 1 — Build the circuit")
    for gene ∈ problem.circuit.genes
        push!(names, gene.name)
    end
    println("Genes in declaration order: ", join(names, ", "))
    println("Reporter state: ", problem.reporter, " (", problem.labels[problem.reporter], ")")

    # Translate the stored gene indices back to names for each regulatory edge -
    for edge ∈ problem.circuit.edges
        println("Protein ", names[edge.source], " ", edge.effect, " gene ", names[edge.target], ".")
    end
end

"""
    print_rows(label, matrix)

Print a matrix one row per line, in the state order used by the simulation.
"""
function print_rows(label, matrix)

    # Align the columns so students can follow a gene's row across the matrix -
    println(label)
    for row ∈ axes(matrix, 1)
        for column ∈ axes(matrix, 2)
            @printf("%12.4f", matrix[row, column])
        end
        println()
    end
end

"""
    show_simulation(assignment, problem, settings, output)

Show the generated controls, the initial matrices, and the reporter simulations.
Save the reporter trajectory at the step in the run file.
"""
function show_simulation(assignment, problem, settings, output)

    # initialize -
    count = length(problem.initial); # one concentration per state
    A = zeros(count, count); # state matrix at the initial concentrations
    model_path = joinpath(output, "GeneratedModel.jl");
    reporter_path = joinpath(output, "reporter.csv");

    # Show the actual source file used by the simulation -
    println("\nPart 2 — Generate the controls and simulate the reporter")
    println("Generated model: ", model_path)
    print(read(model_path, String))

    # Evaluate the two matrices at the initial state, before the first time step -
    println("\nState order: ", join(problem.labels, ", "))
    println("Initial concentrations (nM): ", join(problem.initial, "\t"))
    problem.statematrix!(A, problem.initial, 0.0, problem.circuit)
    print_rows("State matrix A at 0 h", A)
    print_rows("Input matrix B at 0 h (columns in gene order)",
        problem.inputmatrix(problem.circuit) # one transcription control per column
    );

    # Simulate in the latest method world so Julia can call the newly generated controls -
    step = run_step(settings); # integration step in run.toml (h)
    hold = build(assignment.MyZeroOrderHoldAlgorithm,
        (step=step,) # integration step (h) for the saved reporter trajectory
    );
    trace = Base.invokelatest(simulate_reporter, problem, hold)
    peak, index = findmax(trace.reporter); # concentration and sample index of the peak
    @printf("\nZero-order hold peak: %.4f nM at %.3f h (step %.3f h)\n", peak, trace.time[index], step)

    # Write both columns of the trajectory, including the initial sample -
    CSV.write(reporter_path,
        DataFrame(time_h=trace.time, reporter_nM=trace.reporter)
    );
    println("Reporter trajectory: ", reporter_path)

    # Keep the Tsit5 reference at the run-file step as the zero-order hold step changes -
    reference = Base.invokelatest(simulate_reporter, problem,
        MyTsit5Algorithm(step) # fixed integration step (h) for the reference trajectory
    );
    println("Zero-order hold step (h)\tLargest difference from Tsit5 at shared sample times (nM)")
    for comparison_step ∈ TOML.parsefile(settings)["comparison_steps"]
        hold = build(assignment.MyZeroOrderHoldAlgorithm,
            (step=comparison_step,) # integration step (h) for this zero-order hold comparison
        )
        comparison = Base.invokelatest(simulate_reporter, problem, hold)

        # Compare only samples at the same time on both grids -
        largest = 0.0; # largest absolute reporter difference (nM) at this step size
        for k ∈ eachindex(comparison.time)
            t = comparison.time[k]
            j = round(Int, t / step) + 1; # nearest reference sample, with time zero at index 1
            if isapprox(t, reference.time[j]; atol=1.0e-10, rtol=0)
                difference = abs(comparison.reporter[k] - reference.reporter[j])
                largest = max(largest, difference)
            end
        end
        @printf("%.3f\t%.4f\n", comparison_step, largest)
    end
end

"""
    show_fit(assignment, problem, settings, estimation_file, measurement_file)

Fit the edge named in the estimation file and print the starting and fitted values.
"""
function show_fit(assignment, problem, settings, estimation_file, measurement_file)

    # Build the fitting problem from the measurements and edge bounds in the example files -
    estimation = estimation_problem(
        assignment, # supplies the loss function for fitting
        problem, # compiled circuit to simulate at each trial point
        estimation_file, # names the edge to fit and gives its parameter bounds
        measurement_file; # sample times (h) and measured reporter concentrations (nM)
        step=run_step(settings) # integrate the trial circuit at the run-file step (h)
    );
    edge = problem.circuit.edges[estimation.edge]; # the feedback edge selected in estimation.toml
    source = problem.circuit.genes[edge.source].name
    target = problem.circuit.genes[edge.target].name
    println("\nPart 3 — Fit the edge where protein ", source, " ", edge.effect, " gene ", target)

    # Evaluate the loss at the starting edge parameters -
    start_loss = Base.invokelatest(estimation.objective, estimation, estimation.start)
    @printf("Starting dG = %.4f kJ/mol, K = %.2f nM, loss = %.6g\n", edge.dG, edge.K, start_loss)

    # Run the annealing search with the same generated controls -
    algorithm = annealing_algorithm(assignment, estimation_file)
    result = Base.invokelatest(solve, estimation, algorithm)

    # Convert the second search coordinate from log10(K) back to nM -
    @printf("Fitted dG = %.4f kJ/mol, K = %.2f nM, loss = %.6g\n",
        result.x[1], 10.0^result.x[2], result.loss
    );
    if start_loss > 0
        reduction = 100 * (start_loss - result.loss) / start_loss;
        @printf("Loss reduction from the starting guess = %.2f%%\n", reduction)
    end
end

"""
    show_parser(assignment, text_file, parameters, output)

Print a token queue, the record for each statement, and the normalized circuit TOML.
"""
function show_parser(assignment, text_file, parameters, output)

    # initialize -
    records = String[]; # each input statement alongside its parsed record
    path = joinpath(output, "Circuit.toml"); # destination for the normalized circuit

    # Read the same grammar the text compiler uses -
    println("\nPart 4 — Compile the circuit from text (CHEME 5800 only)")
    start, table = read_grammar(); # start symbol and parse table for one statement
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

        # Give the parser a fresh queue and keep the resulting record beside its statement -
        tokens = assignment.tokenize(line, location)
        record = assignment.parsestatement(tokens, start, table, location)
        push!(records, "$line  $record")
    end
    println("\nStatement records")
    for row ∈ records
        println(row)
    end

    # Save the validated TOML and print the same text in the terminal -
    source = assignment.normalize(text_file, parameters)
    write(path, source)
    println("\nNormalized TOML: ", path)
    print(source)
end

# Load the worked methods selected by the course number in the extracted folder -
track = selected_track(String[]); # course number in TRACK.txt
assignment = load_assignment(track); # worked methods for this track
output = joinpath(ROOT, "results"); # folder for the files produced by this run

# Compile the example's structured circuit once for Parts 1 through 3 -
problem = compile_circuit(
    assignment, # supplies the worked circuit builder, code generator, and matrix functions
    joinpath(DATA, "circuit.toml"), # gene declarations, reporter name, and regulatory edges
    output; # folder where the compiler writes GeneratedModel.jl
    parameters=PARAMETERS, # shared reaction values, translation half-life, and gene and edge parameters
    settings=RUN_SETTINGS # initial concentrations and simulation duration
);
show_circuit(problem)
show_simulation(assignment, problem, RUN_SETTINGS, output)
show_fit(assignment, problem, RUN_SETTINGS, ESTIMATION, MEASUREMENTS)

# Only the 5800 track loads the text front end -
if track == "5800"
    show_parser(assignment, joinpath(DATA, "circuit.txt"), PARAMETERS, output)
end
