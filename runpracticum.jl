include("Include.jl")
include("src/Workflow.jl")

"""
    run_prototype(assignment::Module, track::AbstractString, arguments::AbstractVector{String}) -> Nothing

Compile and simulate one circuit and save the results under `results/prototype/`.

### Arguments
- `assignment` supplies the model generation system for `track`.
- `arguments` holds the circuit file, the parameter file, and the run file,
  in that order. CHEME 4800 accepts a `.toml` circuit file. CHEME 5800 also
  accepts a `.txt` circuit file.

### Effects
Write the generated Julia, the reporter CSV from the zero-order hold at the
run-file step, and, for text input, the normalized TOML. Print the highest sampled reporter concentration and the
time of that sample. Return `nothing`. Throw `ArgumentError` for the wrong number
of paths or an invalid circuit file suffix. Errors from the model generation
system, the solver, and the files propagate.
"""
function run_prototype(assignment::Module, track::AbstractString, arguments::AbstractVector{String})::Nothing
    if length(arguments) != 3
        throw(ArgumentError("Pass a circuit file, a parameter file, and a run file."))
    end
    input = arguments[1]
    parameters = arguments[2]
    settings = arguments[3]

    # Only CHEME 5800 has a text front end -
    if track == "4800" && !endswith(input, ".toml")
        throw(ArgumentError("Expected a circuit file ending in .toml"))
    end
    if track == "5800" && !endswith(input, ".toml") && !endswith(input, ".txt")
        throw(ArgumentError("Expected a circuit file ending in .toml or .txt"))
    end

    # Finish compiling and simulating before replacing the previous prototype files -
    stage = mktempdir()
    problem = compile_circuit(assignment, input, stage; parameters=parameters, settings=settings)
    # Simulate with the student's zero-order hold at the run-file step -
    hold = assignment.MyZeroOrderHoldAlgorithm(run_step(settings))
    trace = Base.invokelatest(simulate_reporter, problem, hold)
    table = DataFrame(time_h=trace.time, reporter_nM=trace.reporter)
    CSV.write(joinpath(stage, "reporter.csv"), table)
    output = joinpath(ROOT, "results", "prototype")
    mkpath(output)
    # Remove an earlier normalized TOML file when the new input is already TOML -
    rm(joinpath(output, "Circuit.toml"); force=true)
    for file in readdir(stage)
        cp(joinpath(stage, file), joinpath(output, file); force=true)
    end
    println("Generated model and reporter data in ", output)
    # Report the highest sampled reporter concentration and the time of that sample -
    peak, index = findmax(trace.reporter)
    @printf("Peak reporter concentration: %.4f nM at %.2f h\n", peak, trace.time[index])
    return nothing
end

"""
    run_fit(assignment::Module) -> Nothing

Fit the feedback edge to the measurements and save the fitted parameters under
`results/prototype/`.

### Effects
Write `parameters-fitted.toml` and print the fitted `dG` and `K` and the final
loss. Return `nothing`. Errors from the model generation system, the solver,
and the files propagate.
"""
function run_fit(assignment::Module)::Nothing
    stage = mktempdir()
    fit = fit_feedback(assignment, stage)
    output = joinpath(ROOT, "results", "prototype")
    mkpath(output)
    cp(fit.path, joinpath(output, "parameters-fitted.toml"); force=true)
    @printf("Fitted edge, protein Y represses gene X: dG = %.4f kJ/mol, K = %.2f nM, final loss %.6g\n",
            fit.dG, fit.K, fit.loss)
    println("Fitted parameters in ", joinpath(output, "parameters-fitted.toml"))
    return nothing
end

"""
    prototype(assignment::Module, track::AbstractString, arguments::AbstractVector{String}) -> Nothing

Run one prototype circuit, or fit the feedback edge when the only argument is `--fit`.
"""
function prototype(assignment::Module, track::AbstractString, arguments::AbstractVector{String})::Nothing
    if length(arguments) == 1 && arguments[1] == "--fit"
        run_fit(assignment)
    else
        run_prototype(assignment, track, arguments)
    end
    return nothing
end

# Load the student's code for the course in TRACK.txt, then run the command -
track = selected_track(String[])
assignment = load_assignment(track)
Base.invokelatest(prototype, assignment, track, ARGS)
