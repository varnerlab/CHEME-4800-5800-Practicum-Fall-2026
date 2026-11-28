"""
    _solve(problem, algorithm)

Run one algorithm on one problem. The package's public `solve` checks its
inputs and then calls `_solve`, and Julia picks the `_solve` method by the
type of `algorithm`. The package supplies the method for `MyTsit5Algorithm`.
The practicum adds the methods for the zero-order hold (Part 2) and simulated
annealing (Part 3) in the student's own files.
"""
function _solve end

"""
    problem_balances!(dx, x, problem::MyCircuitProblemModel, t) -> Nothing

Evaluate `dx/dt = A(x, t) x + B u` in the form that OrdinaryDiffEq expects.

### Arguments
- `dx` receives the derivatives (nM/h) and `x` holds the state (nM).
- `problem` supplies the circuit and the three functions of the state-space
  form. OrdinaryDiffEq passes it in the parameter slot.
- `t` is the elapsed time (h).

### Effects
Fill `dx` and return `nothing`. The state is read only.
"""
function problem_balances!(dx, x, problem::MyCircuitProblemModel, t)::Nothing
    circuit = problem.circuit;
    N = length(circuit.genes);
    # Build the state matrix at this state and time, and the input matrix -
    A = zeros(2 * N, 2 * N);
    problem.statematrix!(A, x, Float64(t), circuit);
    B = problem.inputmatrix(circuit);
    # The control variable of each gene comes from the generated code -
    u = zeros(N);
    problem.controls!(u, x, circuit);
    dx .= A * x + B * u;
    return nothing;
end

"""
    solve(problem::MyCircuitProblemModel, algorithm::AbstractSimulationAlgorithm) -> Tuple{Vector{Float64},Matrix{Float64}}

Simulate a circuit problem with the given algorithm.

### Arguments
- `problem` holds the circuit, the initial state (nM), and the duration (h).
- `algorithm` is a simulation algorithm with a `step` field (h).

### Returns
The sample times (h), from zero to the duration at every step, and the state
matrix (nM), one column per sample time in state-label order.

### Errors
Throw `ArgumentError` for a duration or step that is not finite and positive,
or a duration that is not a whole number of steps. Throw an error when the
algorithm's `_solve` returns the wrong number of samples or states.
"""
function solve(problem::MyCircuitProblemModel, algorithm::AbstractSimulationAlgorithm)::Tuple{Vector{Float64},Matrix{Float64}}
    duration = problem.duration;
    step = algorithm.step;
    if !isfinite(duration) || !isfinite(step) || duration <= 0 || step <= 0
        throw(ArgumentError("Duration and step must be finite and positive"));
    end
    count = round(Int, duration / step);
    if count <= 0 || !isapprox(count * step, duration; atol=1e-10, rtol=0)
        throw(ArgumentError("Duration must be a positive whole number of steps"));
    end

    # Hand off to the method for this algorithm, then check what it returned -
    times, states = _solve(problem, algorithm);
    if length(times) != count + 1 || size(states) != (length(problem.initial), count + 1)
        error("The simulation returned $(length(times)) sample times and states of size $(size(states)); expected $(count + 1) samples of $(length(problem.initial)) states");
    end
    return (times, states);
end

"""
    _solve(problem::MyCircuitProblemModel, algorithm::MyTsit5Algorithm) -> Tuple{Vector{Float64},Matrix{Float64}}

Simulate a circuit problem with OrdinaryDiffEq's fixed-step `Tsit5()` method.
This is the worked example of the `_solve` pattern: `solve` has already
checked the duration and the step.

### Returns
The sample times (h) and the state matrix (nM), one column per step.

### Errors
Report an unsuccessful solve as an error.
"""
function _solve(problem::MyCircuitProblemModel, algorithm::MyTsit5Algorithm)::Tuple{Vector{Float64},Matrix{Float64}}
    count = round(Int, problem.duration / algorithm.step);
    times = collect(range(0.0, problem.duration; length=count + 1));
    # OrdinaryDiffEq passes the problem to the balances in its parameter slot -
    ode = OrdinaryDiffEq.ODEProblem(problem_balances!, copy(problem.initial), (0.0, problem.duration), problem);
    solution = OrdinaryDiffEq.solve(ode, OrdinaryDiffEq.Tsit5(); adaptive=false, dt=algorithm.step, saveat=times);
    if !OrdinaryDiffEq.SciMLBase.successful_retcode(solution)
        error("The solver stopped with return code $(solution.retcode)");
    end
    return (solution.t, Array(solution));
end

"""
    solve(problem::MyEstimationProblemModel, algorithm::AbstractEstimationAlgorithm) -> NamedTuple

Fit the parameters of an estimation problem with the given algorithm.

### Returns
A named tuple with `x`, the best point found in search coordinates
`[dG, log10(K)]`, and `loss`, the objective at that point.

### Errors
Throw `ArgumentError` when the algorithm's `_solve` returns no `x` or `loss`,
a point outside the bounds (the message contains `bounds`), or a `loss` that
is not the objective at `x` (the message contains `loss`).
"""
function solve(problem::MyEstimationProblemModel, algorithm::AbstractEstimationAlgorithm)::NamedTuple
    result = _solve(problem, algorithm);
    if !hasproperty(result, :x) || !hasproperty(result, :loss)
        throw(ArgumentError("the estimation must return a named tuple with x and loss"));
    end
    # The best point must respect the bounds of the problem -
    for i in eachindex(problem.lower)
        if result.x[i] < problem.lower[i] || result.x[i] > problem.upper[i]
            throw(ArgumentError("the estimation returned $(result.x), outside the bounds"));
        end
    end
    # The loss must belong to the returned point, so evaluate the objective there once more -
    at_x = problem.objective(problem, result.x);
    if !isapprox(at_x, result.loss; rtol=1e-8)
        throw(ArgumentError("the estimation returned loss $(result.loss), but the objective at $(result.x) is $at_x"));
    end
    return result;
end

"""
    load_generated(path::AbstractString) -> Module

Read and execute generated Julia source in a fresh module.

### Arguments
- `path` points to generated Julia source that declares `STATE_LABELS`,
  `REPORTER_INDEX`, and `controls!`.

### Returns and errors
Return the module containing the declarations. The module also provides
the supplied `control` function. File access, parse, and evaluation errors
from the generated source propagate to the caller.
"""
function load_generated(path::AbstractString)::Module
    # A separate namespace keeps each circuit's declarations distinct -
    model = Module(gensym(:GeneratedCircuit));
    Core.eval(model, :(const control = $control));
    Base.include(model, path);
    return model;
end
