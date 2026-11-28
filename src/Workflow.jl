# Use the same input files in the checks and the demo -
const DATA = joinpath(ROOT, "data")
const PARAMETERS = joinpath(DATA, "parameters.toml")
const RUN_SETTINGS = joinpath(DATA, "run.toml")
const ESTIMATION = joinpath(DATA, "estimation.toml")
const MEASUREMENTS = joinpath(DATA, "measurements.csv")

"""
    circuit_problem(assignment::Module, circuit::MyCellFreeCircuitModel, generated::Module, settings::AbstractString) -> MyCircuitProblemModel

Build the simulation problem of one circuit.

### Arguments
- `assignment` supplies the student's `statematrix!` and `inputmatrix`.
- `circuit` is the built circuit model.
- `generated` is the module that `load_generated` returned for the circuit. It
  supplies the state labels, the reporter row, and `controls!`.
- `settings` points to the run file with the initial state and the duration.

### Returns
A problem whose functions follow the state-space form `dx/dt = A x + B u`.
The generated module is new in this Julia session, so call `solve` on the
problem with `Base.invokelatest`.
"""
function circuit_problem(
    assignment::Module,
    circuit::MyCellFreeCircuitModel,
    generated::Module,
    settings::AbstractString,
)::MyCircuitProblemModel
    # The generated declarations are new in this session, so read them in the latest world -
    labels = Base.invokelatest(getproperty, generated, :STATE_LABELS)
    reporter = Base.invokelatest(getproperty, generated, :REPORTER_INDEX)
    controls! = Base.invokelatest(getproperty, generated, :controls!)
    run = build(MySimulationModel, settings, labels)
    # Put a space after a name that ends in !, so that Julia does not read != -
    data = (circuit=circuit, labels=labels, reporter=reporter, initial=run.initial,
            duration=run.duration, controls! = controls!,
            statematrix! = assignment.statematrix!, inputmatrix=assignment.inputmatrix)
    return build(MyCircuitProblemModel, data)
end

"""
    simulate_reporter(problem::MyCircuitProblemModel, algorithm::AbstractSimulationAlgorithm) -> MyReporterTrajectoryModel

Simulate a circuit problem and keep the reporter.

### Returns
The sample times (h) and the reporter concentrations (nM). Errors from `solve`
propagate.
"""
function simulate_reporter(problem::MyCircuitProblemModel, algorithm::AbstractSimulationAlgorithm)::MyReporterTrajectoryModel
    times, states = solve(problem, algorithm)
    return build(MyReporterTrajectoryModel, (time=times, reporter=states[problem.reporter, :]))
end

"""
    estimation_problem(assignment::Module, problem::MyCircuitProblemModel, estimation_file::AbstractString, measurement_file::AbstractString; step::Float64) -> MyEstimationProblemModel

Build the Part 3 fitting problem: tune one edge of a circuit to the measurements.

### Arguments
- `assignment` supplies the student's `loss`, the objective to minimize.
- `problem` is the circuit problem of the circuit that holds the edge.
- `estimation_file` names the edge in its `[fit]` table and gives the bounds
  of `dG` (kJ/mol) and `K` (nM).
- `measurement_file` holds `time_h,reporter_nM` rows.
- `step` is the zero-order hold step (h) of each simulation.

### Returns
A problem whose start is the edge's current `[dG, log10(K)]`, the values in
the parameter file, and whose bounds are the file's bounds in the same
search coordinates.

### Errors
Throw `ArgumentError` when the circuit has no such edge or a measurement time
lies past the end of the run. The factory rejects inverted bounds, a start
outside them, and measurement times that are not a whole number of steps.
"""
function estimation_problem(
    assignment::Module,
    problem::MyCircuitProblemModel,
    estimation_file::AbstractString,
    measurement_file::AbstractString;
    step::Float64,
)::MyEstimationProblemModel
    fit = TOML.parsefile(estimation_file)["fit"]
    # Find the edge by the names of its source and target and its effect -
    edge = 0
    circuit = problem.circuit
    for position in eachindex(circuit.edges)
        candidate = circuit.edges[position]
        if circuit.genes[candidate.source].name == fit["source"] &&
           circuit.genes[candidate.target].name == fit["target"] && candidate.effect == fit["effect"]
            edge = position
        end
    end
    if edge == 0
        throw(ArgumentError("The circuit has no edge in which protein $(fit["source"]) $(fit["effect"]) gene $(fit["target"])"))
    end
    # Search in dG and log10(K), starting from the values in the parameter file -
    current = circuit.edges[edge]
    start = [current.dG, log10(current.K)]
    lower = [Float64(fit["dG_lower"]), log10(Float64(fit["K_lower"]))]
    upper = [Float64(fit["dG_upper"]), log10(Float64(fit["K_upper"]))]
    table = CSV.File(measurement_file)
    times = Float64.(collect(table.time_h))
    measurements = Float64.(collect(table.reporter_nM))
    if times[end] > problem.duration
        throw(ArgumentError("measurement time $(times[end]) h lies past the end of the run"))
    end
    data = (problem=problem, edge=edge, times=times, measurements=measurements,
            start=start, lower=lower, upper=upper, step=step, objective=assignment.loss)
    return build(MyEstimationProblemModel, data)
end

"""
    annealing_settings(estimation_file::AbstractString) -> NamedTuple

Read the `[annealing]` table of the estimation file into a named tuple with
the fields of `MySimulatedAnnealingAlgorithm`.
"""
function annealing_settings(estimation_file::AbstractString)::NamedTuple
    table = TOML.parsefile(estimation_file)["annealing"]
    return (initial_temperature=Float64(table["initial_temperature"]),
            final_temperature=Float64(table["final_temperature"]),
            cooling_factor=Float64(table["cooling_factor"]),
            candidates=table["candidates"],
            step_size=Float64(table["step_size"]),
            seed=table["seed"])
end

"""
    annealing_algorithm(assignment::Module, estimation_file::AbstractString) -> AbstractEstimationAlgorithm

Build the student's simulated annealing from the `[annealing]` table, with the
student's `build` method.
"""
function annealing_algorithm(assignment::Module, estimation_file::AbstractString)::AbstractEstimationAlgorithm
    return assignment.build(assignment.MySimulatedAnnealingAlgorithm, annealing_settings(estimation_file))
end

"""
    compile_circuit(assignment::Module, input::AbstractString, out::AbstractString; parameters::AbstractString=PARAMETERS, settings::AbstractString=RUN_SETTINGS) -> MyCircuitProblemModel

Compile one circuit description into a simulation problem.

### Arguments
- `assignment` is the module that holds the methods of the model generation
  system.
- `input` is a path to the circuit description. A `.txt` input goes through
  the text front end first when the assignment has one (`parsecircuit` and
  `normalize`), and a
  TOML input goes directly to `build`.
- `out` receives the generated Julia file and, for text input, the normalized
  TOML file. `parameters` and `settings` point to the two numerical input files.

### Returns and errors
Return the circuit problem. The generated module is new in this Julia
session, so simulate the problem with `Base.invokelatest`. Input, generation,
and loading errors propagate to the caller.
"""
function compile_circuit(
    assignment::Module,
    input::AbstractString,
    out::AbstractString;
    parameters::AbstractString=PARAMETERS,
    settings::AbstractString=RUN_SETTINGS,
)::MyCircuitProblemModel
    # Normalize text to TOML before passing the circuit to the factory -
    mkpath(out)
    circuit_file = input
    if endswith(input, ".txt")
        if !isdefined(assignment, :parsecircuit)
            throw(ArgumentError("This assignment has no text front end; pass a .toml circuit file"))
        end
        circuit_file = joinpath(out, "Circuit.toml")
        write(circuit_file, assignment.normalize(input, parameters))
    end
    # Save the generated code so the result can be inspected or loaded again -
    circuit = assignment.build(MyCellFreeCircuitModel, circuit_file, parameters)
    output = joinpath(out, "GeneratedModel.jl")
    write(output, assignment.generate(circuit))
    generated = load_generated(output)
    return circuit_problem(assignment, circuit, generated, settings)
end

"""
    run_step(settings::AbstractString=RUN_SETTINGS) -> Float64

Return the simulation step (h) of the run file.
"""
function run_step(settings::AbstractString=RUN_SETTINGS)::Float64
    return Float64(TOML.parsefile(settings)["step"])
end

"""
    fitted_parameters(path::AbstractString, estimation_file::AbstractString, x::Vector{Float64}) -> Nothing

Write a copy of `parameters.toml` with the fitted edge's `dG` and `K` replaced.

### Arguments
- `path` is the output file.
- `estimation_file` names the fitted edge in its `[fit]` table.
- `x` is the fitted point, `[dG, log10(K)]`.
"""
function fitted_parameters(path::AbstractString, estimation_file::AbstractString, x::Vector{Float64})::Nothing
    data = TOML.parsefile(PARAMETERS)
    fit = TOML.parsefile(estimation_file)["fit"]
    for row in data["edges"]
        if row["source"] == fit["source"] && row["target"] == fit["target"] && row["effect"] == fit["effect"]
            row["dG"] = x[1]
            row["K"] = 10.0^x[2]
        end
    end
    io = open(path, "w")
    TOML.print(io, data)
    close(io)
    return nothing
end

"""
    fit_feedback(assignment::Module, destination::AbstractString) -> NamedTuple

Fit the feedback edge of `data/estimation.toml` to `data/measurements.csv`.

### Arguments
- `assignment` supplies the model generation system, including the loss and
  simulated annealing.
- `destination` receives `parameters-fitted.toml` and a `fit/` folder with the
  generated feedback model.

### Returns
A named tuple with the fitted `dG` (kJ/mol) and `K` (nM), the final `loss`,
the `path` of the fitted parameter file, and the estimation `problem`.
"""
function fit_feedback(assignment::Module, destination::AbstractString)::NamedTuple
    problem = compile_circuit(assignment, joinpath(DATA, "feedback.toml"), joinpath(destination, "fit"))
    estimation = estimation_problem(assignment, problem, ESTIMATION, MEASUREMENTS; step=run_step())
    algorithm = annealing_algorithm(assignment, ESTIMATION)
    # The generated controls are new in this session, so fit in the latest world -
    result = Base.invokelatest(solve, estimation, algorithm)
    path = joinpath(destination, "parameters-fitted.toml")
    fitted_parameters(path, ESTIMATION, result.x)
    return (dG=result.x[1], K=10.0^result.x[2], loss=result.loss, path=path, problem=estimation)
end

"""
    largest_difference(a::MyReporterTrajectoryModel, b::MyReporterTrajectoryModel, times) -> Float64

Return the largest reporter difference (nM) between two trajectories at the
given times (h). Each sample is found by its step number.
"""
function largest_difference(a::MyReporterTrajectoryModel, b::MyReporterTrajectoryModel, times)::Float64
    step_a = a.time[2] - a.time[1]
    step_b = b.time[2] - b.time[1]
    largest = 0.0
    for t in times
        ya = a.reporter[round(Int, t / step_a) + 1]
        yb = b.reporter[round(Int, t / step_b) + 1]
        largest = max(largest, abs(ya - yb))
    end
    return largest
end

"""
    run_demo(assignment::Module, track::AbstractString, destination::AbstractString) -> NamedTuple

Fit the feedback edge, then simulate the baseline and feedback circuits with
the fitted parameters, compare the zero-order hold with Tsit5, and write the
tables and the plot.

### Arguments
- `assignment` supplies the model generation system for the selected `track`.
- `destination` is the directory for the generated models, CSV files, and
  plot. Use a fresh directory when staging a report.

### Returns
A named tuple with `fit` (from `fit_feedback`), the `baseline` and `feedback`
reporter trajectories (zero-order hold at the run-file step), `comparison`
(one row per comparison step: the step and the largest zero-order hold versus
Tsit5 reporter difference for each circuit at every half hour), `residuals`
(measurement times, measurements, and the fitted feedback reporter), and
`difference`. For CHEME 5800 with a text front end, the difference is the
largest reporter difference (nM) between the text and TOML descriptions of
the feedback circuit; otherwise it is `nothing`.

### Errors
Errors from the model generation system, the files, the plot, and the solver
propagate to the caller.
"""
function run_demo(assignment::Module, track::AbstractString, destination::AbstractString)::NamedTuple
    fit = fit_feedback(assignment, destination)
    step = run_step()
    # CHEME 5800 compiles the text circuits when it has a text front end -
    extension = ".toml"
    if track == "5800" && isdefined(assignment, :parsecircuit)
        extension = ".txt"
    end
    baseline_problem = compile_circuit(assignment, joinpath(DATA, "baseline" * extension),
                                       joinpath(destination, "baseline"); parameters=fit.path)
    feedback_problem = compile_circuit(assignment, joinpath(DATA, "feedback" * extension),
                                       joinpath(destination, "feedback"); parameters=fit.path)
    hold = assignment.MyZeroOrderHoldAlgorithm(step)
    baseline = Base.invokelatest(simulate_reporter, baseline_problem, hold)
    feedback = Base.invokelatest(simulate_reporter, feedback_problem, hold)

    # Compare the zero-order hold with Tsit5 at every half hour, for each comparison step -
    tsit5_baseline = Base.invokelatest(simulate_reporter, baseline_problem, MyTsit5Algorithm(step))
    tsit5_feedback = Base.invokelatest(simulate_reporter, feedback_problem, MyTsit5Algorithm(step))
    half_hours = 0.0:0.5:baseline_problem.duration
    comparison = NamedTuple[]
    for comparison_step in Float64.(TOML.parsefile(RUN_SETTINGS)["comparison_steps"])
        coarse = assignment.MyZeroOrderHoldAlgorithm(comparison_step)
        b = Base.invokelatest(simulate_reporter, baseline_problem, coarse)
        f = Base.invokelatest(simulate_reporter, feedback_problem, coarse)
        push!(comparison, (step=comparison_step,
                           baseline=largest_difference(b, tsit5_baseline, half_hours),
                           feedback=largest_difference(f, tsit5_feedback, half_hours)))
    end

    # The fitted feedback reporter at the measurement times -
    measured = fit.problem.measurements
    fitted = Float64[]
    for t in fit.problem.times
        push!(fitted, feedback.reporter[round(Int, t / step) + 1])
    end
    residuals = (time=fit.problem.times, measured=measured, fitted=fitted)

    difference = nothing
    if extension == ".txt"
        # Compare against the TOML description of the same feedback circuit -
        structured_problem = compile_circuit(assignment, joinpath(DATA, "feedback.toml"),
                                             joinpath(destination, "structured"); parameters=fit.path)
        structured = Base.invokelatest(simulate_reporter, structured_problem, hold)
        difference = maximum(abs.(feedback.reporter .- structured.reporter))
    end

    # Use the shared sample times to place both trajectories in one table -
    table = DataFrame(time_h=baseline.time, baseline_nM=baseline.reporter, feedback_nM=feedback.reporter)
    CSV.write(joinpath(destination, "reporter.csv"), table)
    table = DataFrame(time_h=residuals.time, measured_nM=residuals.measured, fitted_nM=residuals.fitted,
                      residual_nM=residuals.measured .- residuals.fitted)
    CSV.write(joinpath(destination, "residuals.csv"), table)
    write_plot(joinpath(destination, "reporter.svg"), baseline, feedback, residuals)
    # The fit folder only served the fit; the demo keeps the generated models of the two circuits -
    rm(joinpath(destination, "fit"); recursive=true, force=true)
    return (fit=fit, baseline=baseline, feedback=feedback, comparison=comparison,
            residuals=residuals, difference=difference)
end
