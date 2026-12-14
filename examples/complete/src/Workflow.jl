# ----------------------------------------------------------------------------
# Input files
# ----------------------------------------------------------------------------

# Resolve the input paths from the folder that contains Include.jl.
const DATA = joinpath(ROOT, "data");
const PARAMETERS = joinpath(DATA, "parameters.toml");
const RUN_SETTINGS = joinpath(DATA, "run.toml");
const ESTIMATION = joinpath(DATA, "estimation.toml");
const MEASUREMENTS = joinpath(DATA, "measurements.csv");

# ----------------------------------------------------------------------------
# Simulation and estimation for the worked example
# ----------------------------------------------------------------------------

"""
    circuit_problem(assignment::Module, circuit::MyCellFreeCircuitModel,
                    generated::Module, settings::AbstractString) -> MyCircuitProblemModel

Assemble the inputs for the balance `dx/dt = A * x + B * u`. The generated
file supplies the state labels, the row of the reporter protein, and the
function that computes promoter activities `u`. The worked methods in
`Standard.jl` supply the matrices `A` and `B`. The file at `settings`
gives the duration and initial concentrations. For the A/B/G circuit, the
reporter gene is third in the circuit, and protein G is sixth in the state.
"""
function circuit_problem(
    assignment::Module,
    circuit::MyCellFreeCircuitModel,
    generated::Module,
    settings::AbstractString,
)::MyCircuitProblemModel

    # The call to compile_circuit is still running and has just loaded GeneratedModel.jl.
    # Base.invokelatest lets Julia read the bindings created by that file.
    labels = Base.invokelatest(getproperty, generated, :STATE_LABELS);
    reporter = Base.invokelatest(getproperty, generated, :REPORTER_INDEX);
    controls! = Base.invokelatest(getproperty, generated, :controls!);

    # Read initial concentrations in the row order supplied by the generated model -
    run = build(MySimulationModel, settings, labels);

    # Combine the generated controls and the course matrix functions into the simulation problem -
    data = (
        circuit=circuit, # genes, edges, and kinetic parameters for this simulation
        labels=labels, # mRNA rows first, then protein rows in gene order
        reporter=reporter, # row containing the reporter protein in the solution
        initial=run.initial, # concentrations at time zero in label order (nM)
        duration=run.duration, # last simulation time (h)
        controls! = controls!, # computes promoter activities u from current protein levels
        statematrix! = assignment.statematrix!, # computes the translation and decay entries of A
        inputmatrix=assignment.inputmatrix # computes the fully active transcription rates in B
    );

    return build(MyCircuitProblemModel, data);
end

"""
    simulate_reporter(problem::MyCircuitProblemModel,
                      algorithm::AbstractSimulationAlgorithm) -> MyReporterTrajectoryModel

Simulate all mRNA and protein concentrations with the requested algorithm.
Keep the time vector (h) and the row of the reporter protein (nM). For
example, in the A/B/G circuit, column 1 of row 6 gives protein G at time zero.
"""
function simulate_reporter(
    problem::MyCircuitProblemModel,
    algorithm::AbstractSimulationAlgorithm,
)::MyReporterTrajectoryModel

    # Simulate all states, then extract the reporter protein's row -
    times, states = solve(problem, algorithm);
    data = (
        time=times, # one elapsed time for each solution column (h)
        reporter=states[problem.reporter, :] # reporter concentration across those columns (nM)
    );

    return build(MyReporterTrajectoryModel, data);
end

"""
    estimation_problem(assignment::Module, problem::MyCircuitProblemModel,
                       estimation_file::AbstractString, measurement_file::AbstractString;
                       step::Float64) -> MyEstimationProblemModel

Prepare the experiment for fitting one edge. In the worked circuit the CSV
contains protein G measurements, while the two unknowns describe B binding
the promoter of A. Each trial changes that edge, simulates the circuit, and
compares predicted G with measured G at the same times.

The `[fit]` table identifies the edge by source, target, and effect, and gives
bounds for the Gibbs energy `dG` (kJ/mol) and half-binding concentration `K`
(nM). The starting pair comes from the circuit. The optimizer searches in
`[dG, log10(K)]`, so the starting value of K and both K bounds are converted
to that scale. The loss function in `Standard.jl` scores each trial.

The CSV columns are `time_h` and `reporter_nM`. The measurement times must
fall on the simulation grid with spacing `step` (h).
"""
function estimation_problem(
    assignment::Module,
    problem::MyCircuitProblemModel,
    estimation_file::AbstractString,
    measurement_file::AbstractString;
    step::Float64,
)::MyEstimationProblemModel

    # Read the interaction and parameter bounds specified for this fit -
    fit = TOML.parsefile(estimation_file)["fit"];

    # The TOML names the source and target. Each circuit edge stores their gene indices -
    edge = 0; # an edge position is always at least 1
    circuit = problem.circuit;

    # Locate the regulatory edge named in the fit table -
    for position ∈ eachindex(circuit.edges)
        candidate = circuit.edges[position]; # one regulatory edge from the circuit's edge vector, still to be checked against the fit table
        source = circuit.genes[candidate.source].name; # source gene index selects the regulator's gene model, whose name the fit table uses
        target = circuit.genes[candidate.target].name; # target gene index selects the model of the gene whose promoter is regulated

        # Select the edge only when its source, target, and effect all agree -
        if source == fit["source"] && target == fit["target"] && candidate.effect == fit["effect"]
            edge = position;
        end
    end

    # Report the interaction named in the fit table if the circuit has no such edge -
    if edge == 0
        throw(ArgumentError("The circuit has no edge in which protein $(fit["source"]) $(fit["effect"]) gene $(fit["target"])"))
    end

    # Search in dG and log10(K), starting from the values in the parameter file -
    current = circuit.edges[edge]; # model for the interaction named in [fit], with its starting dG and K from the parameter file
    start = [current.dG, log10(current.K)];
    lower = [Float64(fit["dG_lower"]), log10(Float64(fit["K_lower"]))];
    upper = [Float64(fit["dG_upper"]), log10(Float64(fit["K_upper"]))];

    # Keep the time and reporter concentration from each row together by position -
    times = Float64[];
    measurements = Float64[];

    # Append each measured concentration beside its sampling time -
    for row ∈ CSV.File(measurement_file)
        push!(times, row.time_h);
        push!(measurements, row.reporter_nM);
    end

    # Check that the run lasts through the last measurement -
    if times[end] > problem.duration # end selects the time (h) from the last row of the measurement file
        throw(ArgumentError("measurement time $(times[end]) h lies past the end of the run"))
    end

    # Associate the measured reporter values with the circuit and the two search coordinates -
    data = (
        problem=problem, # circuit to simulate at each candidate parameter pair
        edge=edge, # position of the edge whose dG and K will change
        times=times, # elapsed time of each measurement (h)
        measurements=measurements, # experimental reporter concentrations at those times (nM)
        start=start, # initial [dG, log10(K)] from the circuit
        lower=lower, # smallest allowed value for each coordinate
        upper=upper, # largest allowed value for each coordinate
        step=step, # integration step used in every trial (h)
        objective=assignment.loss # scores the agreement between simulated and measured reporter
    );

    return build(MyEstimationProblemModel, data);
end

"""
    annealing_settings(estimation_file::AbstractString) -> NamedTuple

Read the search settings from the `[annealing]` table. The annealing
temperature controls the chance of accepting a trial with higher loss.
The seed fixes the sequence of random proposals for a repeatable fit.
"""
function annealing_settings(estimation_file::AbstractString)::NamedTuple

    # Read the settings that control the annealing temperature and random proposals -
    table = TOML.parsefile(estimation_file)["annealing"];

    return (
        initial_temperature=Float64(table["initial_temperature"]), # temperature for the first set of proposals
        final_temperature=Float64(table["final_temperature"]), # stop at or below this temperature
        cooling_factor=Float64(table["cooling_factor"]), # multiply temperature by this after each set
        candidates=table["candidates"], # number of parameter pairs to try at each temperature
        step_size=Float64(table["step_size"]), # standard deviation of each proposed coordinate change
        seed=table["seed"] # reproduces the random draws used during the search
    );
end

"""
    annealing_algorithm(assignment::Module, estimation_file::AbstractString) -> AbstractEstimationAlgorithm

Build the simulated annealing algorithm used by the selected course.
The `build(...)` method in `Standard.jl` checks the settings, including that
the cooling factor lies strictly between zero and one.
"""
function annealing_algorithm(
    assignment::Module,
    estimation_file::AbstractString,
)::AbstractEstimationAlgorithm

    settings = annealing_settings(estimation_file);
    return assignment.build(assignment.MySimulatedAnnealingAlgorithm, settings);
end

"""
    compile_circuit(assignment::Module, input::AbstractString, out::AbstractString;
                    parameters::AbstractString=PARAMETERS,
                    settings::AbstractString=RUN_SETTINGS) -> MyCircuitProblemModel

Turn a circuit description and its numerical parameters into a problem
the solver can run. A TOML circuit names genes, the reporter, and regulatory
edges. With the CHEME 5800 parser, a text circuit can describe the same
edges in sentences. Text input first produces `Circuit.toml` in `out`.

The generator writes `GeneratedModel.jl` in `out`. For example, the
B-represses-A edge makes protein B an input to gene A's promoter activity.
The compiler loads those controls and combines them with the initial
concentrations and duration from `settings`. The resulting problem is the
one passed to `solve(...)` in the worked example.
"""
function compile_circuit(
    assignment::Module,
    input::AbstractString,
    out::AbstractString;
    parameters::AbstractString=PARAMETERS,
    settings::AbstractString=RUN_SETTINGS,
)::MyCircuitProblemModel

    # Both front ends feed the same TOML circuit builder. The text front end writes its translation here -
    mkpath(out)
    circuit_file = input;

    # Translate a sentence-based circuit into the TOML input the builder reads -
    if endswith(input, ".txt")

        # Require the text parser before trying to translate a sentence -
        if !isdefined(assignment, :parsecircuit)
            throw(ArgumentError("This assignment has no text front end; pass a .toml circuit file"))
        end
        circuit_file = joinpath(out, "Circuit.toml");
        write(circuit_file, assignment.normalize(input, parameters))
    end

    # Generate the controls from the declared edges and load the function that evaluates them -
    circuit = assignment.build(MyCellFreeCircuitModel, circuit_file, parameters);
    output = joinpath(out, "GeneratedModel.jl");
    write(output, assignment.generate(circuit))
    generated = load_generated(output);
    return circuit_problem(assignment, circuit, generated, settings);
end

"""
    run_step(settings::AbstractString=RUN_SETTINGS) -> Float64

Read the time between simulation samples (h) from the run file. The fit uses
this same interval to locate the reporter prediction for each measurement.
"""
function run_step(settings::AbstractString=RUN_SETTINGS)::Float64

    return Float64(TOML.parsefile(settings)["step"]);
end

# ----------------------------------------------------------------------------
# Baseline and feedback comparison for the full practicum
# ----------------------------------------------------------------------------

"""
    fitted_parameters(path::AbstractString, estimation_file::AbstractString,
                      x::Vector{Float64}) -> Nothing

Write a copy of the parameter file to `path` using the fitted values for the
edge named in the `[fit]` table. The optimizer returns `x = [dG, log10(K)]`.
The TOML edge stores Gibbs energy in kJ/mol and K in nM, so the second
coordinate must be converted back with `10^x[2]`.
"""
function fitted_parameters(
    path::AbstractString,
    estimation_file::AbstractString,
    x::Vector{Float64},
)::Nothing

    # Read the original parameters and the identity of the fitted edge -
    data = TOML.parsefile(PARAMETERS);
    fit = TOML.parsefile(estimation_file)["fit"];

    # Find the fitted edge in the parameter rows that will be written to disk -
    for row ∈ data["edges"]

        # Replace the two fitted values on the row for this interaction -
        if row["source"] == fit["source"] && row["target"] == fit["target"] && row["effect"] == fit["effect"]
            row["dG"] = x[1] # first entry of the fitted pair, the Gibbs energy of the bound state (kJ/mol)
            row["K"] = 10.0^x[2] # convert the fitted log10(K) back to a concentration in nM
        end
    end

    # Write the updated parameter tables to the requested output file -
    open(path, "w") do io
        TOML.print(io, data);
    end

    return nothing;
end

"""
    fit_feedback(assignment::Module, destination::AbstractString) -> NamedTuple

Fit the feedback circuit used in the full practicum report. Its data files
name the edge and supply the reporter measurements. Save the fitted
parameters to `parameters-fitted.toml` in `destination`. The report uses the
returned Gibbs energy (kJ/mol), half-binding concentration (nM), and loss.
The worked A/B/G example runs its fit in `show_fit(...)` in `runexample.jl`.
"""
function fit_feedback(assignment::Module, destination::AbstractString)::NamedTuple

    # Compile the feedback circuit and prepare its fit to the reporter measurements -
    problem = compile_circuit(assignment, joinpath(DATA, "feedback.toml"), joinpath(destination, "fit"));
    estimation = estimation_problem(assignment, problem, ESTIMATION, MEASUREMENTS; step=run_step());
    algorithm = annealing_algorithm(assignment, ESTIMATION);

    # This function called the compiler and is still running. Base.invokelatest lets the
    # fitting simulations call controls! from the GeneratedModel.jl file just loaded.
    result = Base.invokelatest(solve, estimation, algorithm);
    path = joinpath(destination, "parameters-fitted.toml");
    fitted_parameters(path, ESTIMATION, result.x)

    return (
        dG=result.x[1], # fitted Gibbs energy of the feedback state (kJ/mol)
        K=10.0^result.x[2], # fitted half-binding concentration (nM)
        loss=result.loss, # scaled sum of squared reporter errors for the fitted pair
        path=path, # parameter file to read when simulating the two circuits
        problem=estimation # source of the measurement times and concentrations for the report
    );
end

"""
    largest_difference(a::MyReporterTrajectoryModel, b::MyReporterTrajectoryModel,
                       times::Any) -> Float64

Compare the predicted reporter concentrations in two trajectories at the
specified shared sample times (h). Each trajectory starts at time zero and
has its own uniform grid. Return the largest absolute difference in nM.
For example, 0.5 h is sample 21 at a step of 0.025 h, or sample 11 at 0.05 h.
"""
function largest_difference(
    a::MyReporterTrajectoryModel,
    b::MyReporterTrajectoryModel,
    times::Any,
)::Float64

    # Determine the sample spacing separately for each trajectory -
    step_a = a.time[2] - a.time[1]; # interval (h) between the first two saved times of trajectory a
    step_b = b.time[2] - b.time[1]; # corresponding interval on trajectory b's own time grid
    largest = 0.0;

    # Compare both reporters at each requested time using their own sample grids -
    for t ∈ times
        sample_a = 1 + round(Int, t / step_a); # sample 1 is time zero on the first grid
        sample_b = 1 + round(Int, t / step_b); # the second grid can have a different spacing
        difference = abs(a.reporter[sample_a] - b.reporter[sample_b]); # both entries are reporter concentrations (nM) at time t
        largest = max(largest, difference);
    end
    return largest;
end

"""
    run_demo(assignment::Module, track::AbstractString, destination::AbstractString) -> NamedTuple

Produce the baseline and feedback comparison for the full practicum. This
report uses the practicum's baseline and feedback circuit files and the
plotting functions in `Reporting.jl`. The worked example uses its own
A/B/G circuit and prints its results from `runexample.jl`.

Fit the feedback edge, then simulate both circuits with the fitted parameter
file. For each requested zero-order hold step, compare the two solvers at
half-hour intervals. For the CHEME 5800 text input, also compare reporter
concentrations with those from the equivalent TOML circuit.

Write the simulated trajectories, measured and fitted reporter values,
and plot into `destination`. Return the data used by `write_demo_report(...)`.
"""
function run_demo(assignment::Module, track::AbstractString, destination::AbstractString)::NamedTuple

    # Fit the feedback edge before simulating either circuit for the report -
    fit = fit_feedback(assignment, destination);
    step = run_step();

    # Start with the structured TOML descriptions -
    extension = ".toml";

    # Use the sentence descriptions when the 5800 parser is available -
    if track == "5800" && isdefined(assignment, :parsecircuit)
        extension = ".txt";
    end

    # Compile both circuit variants with the fitted parameter file -
    baseline_problem = compile_circuit(assignment, joinpath(DATA, "baseline" * extension),
                                       joinpath(destination, "baseline"); parameters=fit.path)
    feedback_problem = compile_circuit(assignment, joinpath(DATA, "feedback" * extension),
                                       joinpath(destination, "feedback"); parameters=fit.path)

    # The two compilation calls just loaded different controls! functions. Let each
    # simulation see its circuit's newly generated method while run_demo is still running.
    hold = assignment.MyZeroOrderHoldAlgorithm(step);
    baseline = Base.invokelatest(simulate_reporter, baseline_problem, hold);
    feedback = Base.invokelatest(simulate_reporter, feedback_problem, hold);

    # Compare the zero-order hold with Tsit5 at every half hour, for each comparison step -
    tsit5_baseline = Base.invokelatest(simulate_reporter, baseline_problem, MyTsit5Algorithm(step));
    tsit5_feedback = Base.invokelatest(simulate_reporter, feedback_problem, MyTsit5Algorithm(step));
    half_hours = 0.0:0.5:baseline_problem.duration;
    comparison = NamedTuple[];
    settings = TOML.parsefile(RUN_SETTINGS);

    # Compare each requested zero-order hold step with the Tsit5 trajectories -
    for requested_step ∈ settings["comparison_steps"]
        comparison_step = Float64(requested_step);
        coarse = assignment.MyZeroOrderHoldAlgorithm(comparison_step);
        baseline_coarse = Base.invokelatest(simulate_reporter, baseline_problem, coarse);
        feedback_coarse = Base.invokelatest(simulate_reporter, feedback_problem, coarse);
        row = (
            step=comparison_step, # zero-order hold integration interval (h)
            baseline=largest_difference(baseline_coarse, tsit5_baseline, half_hours), # largest baseline reporter error (nM)
            feedback=largest_difference(feedback_coarse, tsit5_feedback, half_hours) # largest feedback reporter error (nM)
        );
        push!(comparison, row);
    end

    # The fitted feedback reporter at the measurement times -
    measured = fit.problem.measurements;
    fitted = Float64[];

    # Read the fitted reporter at the time of each experimental observation -
    for t ∈ fit.problem.times
        column = 1 + round(Int, t / step); # time zero occupies column 1
        push!(fitted, feedback.reporter[column]); # sample from the simulated feedback reporter vector (nM) at measurement time t
    end

    # Pair the fitted and measured reporter concentrations at each observation time -
    residuals = (
        time=fit.problem.times, # time of each observation (h)
        measured=measured, # observed reporter concentration (nM)
        fitted=fitted # prediction at the same time with the fitted feedback parameters (nM)
    );

    difference = nothing;

    # Check whether the text and TOML descriptions predict the same reporter -
    if extension == ".txt"
        structured_problem = compile_circuit(assignment, joinpath(DATA, "feedback.toml"),
                                             joinpath(destination, "structured"); parameters=fit.path)
        structured = Base.invokelatest(simulate_reporter, structured_problem, hold);
        difference = maximum(abs.(feedback.reporter .- structured.reporter)); # take the absolute difference at each time before selecting the largest
    end

    # Use the shared sample times to place both trajectories in one table -
    table = DataFrame(
        time_h=baseline.time, # common simulation times (h)
        baseline_nM=baseline.reporter, # reporter in the baseline circuit (nM)
        feedback_nM=feedback.reporter # reporter in the feedback circuit (nM)
    );
    CSV.write(joinpath(destination, "reporter.csv"), table)

    # Write one row per observation with its fitted concentration and signed residual -
    table = DataFrame(
        time_h=residuals.time, # experimental sampling times (h)
        measured_nM=residuals.measured, # measured reporter (nM)
        fitted_nM=residuals.fitted, # predicted reporter at the sampling times (nM)
        residual_nM=residuals.measured .- residuals.fitted # positive when the model underpredicts (nM)
    );
    CSV.write(joinpath(destination, "residuals.csv"), table)
    write_plot(joinpath(destination, "reporter.svg"), baseline, feedback, residuals)

    # The baseline and feedback folders hold the fitted models. Remove the temporary model used for fitting -
    rm(joinpath(destination, "fit"); recursive=true, force=true)

    return (
        fit=fit, # fitted edge parameters and their loss
        baseline=baseline, # baseline reporter trajectory from the zero-order hold
        feedback=feedback, # fitted feedback reporter trajectory from the zero-order hold
        comparison=comparison, # largest differences from Tsit5 at each comparison step
        residuals=residuals, # measured and fitted reporter at the experimental times
        difference=difference # largest text-versus-TOML reporter difference (nM), if compared
    );
end
