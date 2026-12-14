# ----------------------------------------------------------------------------
# Private methods
# ----------------------------------------------------------------------------

"""
    _solve(problem, algorithm)

The public `solve(...)` function calls the method for the supplied problem
and algorithm. This file defines the Tsit5 method. The zero-order hold and
simulated annealing methods in `Standard.jl` extend the same function.
"""
function _solve end

"""
    problem_balances!(dx::AbstractVector, x::AbstractVector,
                      problem::MyCircuitProblemModel, t::Real) -> Nothing

Fill the derivative vector that Tsit5 uses to advance the concentrations.
For N genes, the first N rows are mRNAs and the last N rows are proteins.
The current state `x` is in nM and `t` is elapsed time in hours.

    dx/dt = A(x,t) * x + B * u

The state matrix `A` (1/h) supplies translation and decay. The input matrix `B`
(nM/h) multiplies the promoter activities `u` to supply transcription. In
the A/B/G circuit, row 3 includes G transcription and mRNA decay. Row 6
includes translation of that mRNA and decay of protein G. Both products
on the right have units of nM/h. The solver reuses the storage in `dx`.
"""
function problem_balances!(
    dx::AbstractVector,
    x::AbstractVector,
    problem::MyCircuitProblemModel,
    t::Real,
)::Nothing

    # Get the gene count used to size the balance matrices -
    circuit = problem.circuit;
    N = length(circuit.genes);

    # Build the state matrix at this state and time, and the input matrix -
    A = zeros(2 * N, 2 * N);
    problem.statematrix!(A, x, Float64(t), circuit);
    B = problem.inputmatrix(circuit);

    # The control variable of each gene comes from the generated code -
    u = zeros(N);
    problem.controls!(u, x, circuit);
    dx .= A * x + B * u; # copy the derivatives into the vector supplied by Tsit5

    return nothing;
end

"""
    _solve(problem::MyCircuitProblemModel, algorithm::MyTsit5Algorithm) -> Tuple{Vector{Float64},Matrix{Float64}}

Integrate the circuit with fixed-step Tsit5. OrdinaryDiffEq calls the balance
function at intermediate stages to evaluate production and decay at the
stage concentrations. Save each requested sample in the same row and column
order as the zero-order hold, so the two reporter trajectories can be compared.
A failed integration raises an error with the solver return code.
"""
function _solve(
    problem::MyCircuitProblemModel,
    algorithm::MyTsit5Algorithm,
)::Tuple{Vector{Float64},Matrix{Float64}}

    # Build the sample grid and define the initial-value problem for Tsit5 -
    count = round(Int, problem.duration / algorithm.step);
    times = collect(range(0.0, problem.duration; length=count + 1));
    ode = OrdinaryDiffEq.ODEProblem(
        problem_balances!, # writes dx/dt for the current concentrations
        copy(problem.initial), # initial state in nM
        (0.0, problem.duration), # first and last simulation times (h)
        problem # circuit and functions passed to problem_balances! at every stage
    );

    # Integrate at a fixed step and save the states on the requested grid -
    solution = OrdinaryDiffEq.solve(
        ode, OrdinaryDiffEq.Tsit5();
        adaptive=false, # keep the step fixed for comparison with the zero-order hold
        dt=algorithm.step, # integration step (h)
        saveat=times # sample times to return to the driver (h)
    );

    # Report the solver's return code if integration failed -
    if !OrdinaryDiffEq.SciMLBase.successful_retcode(solution)
        error("The solver stopped with return code $(solution.retcode)");
    end

    return (solution.t, Array(solution));
end

# ----------------------------------------------------------------------------
# Public methods
# ----------------------------------------------------------------------------

"""
    solve(problem::MyCircuitProblemModel, algorithm::AbstractSimulationAlgorithm) -> Tuple{Vector{Float64},Matrix{Float64}}

Simulate from time zero to the run duration. The duration and step size must
both be finite and positive. The duration must contain a whole number of steps.
The algorithm selects Tsit5 here or the worked zero-order hold in `Standard.jl`.

The result is a vector of times (h) and a concentration matrix (nM).
Column `k` contains every state at `times[k]`. With the default 6 h run and
0.025 h step there are 240 steps and 241 columns, including the initial
state. The reporter row is `problem.reporter`.
"""
function solve(
    problem::MyCircuitProblemModel,
    algorithm::AbstractSimulationAlgorithm,
)::Tuple{Vector{Float64},Matrix{Float64}}

    duration = problem.duration;
    step = algorithm.step;

    # Require a finite, positive duration and step before dividing them -
    if !isfinite(duration) || !isfinite(step) || duration <= 0 || step <= 0
        throw(ArgumentError("Duration and step must be finite and positive"));
    end

    # Calculate how many steps would span the run duration -
    count = round(Int, duration / step);

    # Check that taking whole steps reaches the requested final time -
    if count <= 0 || !isapprox(count * step, duration; atol=1e-10, rtol=0) # 1e-10 h allows for roundoff in the reconstructed duration
        throw(ArgumentError("Duration must be a positive whole number of steps"));
    end

    # Run the integration method selected by the algorithm -
    times, states = _solve(problem, algorithm);

    # Require one time and one column of state concentrations per sample -
    if length(times) != count + 1 || size(states) != (length(problem.initial), count + 1)
        error("The simulation returned $(length(times)) sample times and states of size $(size(states)); expected $(count + 1) samples of $(length(problem.initial)) states");
    end

    return (times, states);
end

"""
    solve(problem::MyEstimationProblemModel, algorithm::AbstractEstimationAlgorithm) -> NamedTuple

Fit one regulatory edge to the reporter measurements. The algorithm returns
the best pair it found as `result.x = [dG, log10(K)]` and the associated
scaled sum of squared errors as `result.loss`. Verify the bounds and evaluate
the objective again at that pair before returning it. A missing result
field, an out-of-bounds pair, or an inconsistent loss raises an `ArgumentError`.
"""
function solve(problem::MyEstimationProblemModel, algorithm::AbstractEstimationAlgorithm)::NamedTuple

    # Run the selected search algorithm to get its best point and loss -
    result = _solve(problem, algorithm);

    # Require both the fitted point and the reported loss before checking either -
    if !hasproperty(result, :x) || !hasproperty(result, :loss)
        throw(ArgumentError("the estimation must return a named tuple with x and loss"));
    end

    # The best point must respect the bounds of the problem -
    for i ∈ eachindex(problem.lower)

        # Check the fitted coordinate against its own lower and upper bounds -
        if result.x[i] < problem.lower[i] || result.x[i] > problem.upper[i] # position i selects the same parameter in the fitted point and both bound vectors
            throw(ArgumentError("the estimation returned $(result.x), outside the bounds"));
        end
    end

    # The loss must belong to the returned point, so evaluate the objective there once more -
    at_x = problem.objective(problem, result.x);

    # Reject a reported loss that disagrees with the objective at the returned point -
    if !isapprox(at_x, result.loss; rtol=1e-8) # relative tolerance for the objective evaluated at the same point
        throw(ArgumentError("the estimation returned loss $(result.loss), but the objective at $(result.x) is $at_x"));
    end

    return result;
end

"""
    load_generated(path::AbstractString) -> Module

Load the Julia file written by the circuit generator. Its state labels, reporter
row, and `controls!(...)` function belong to a fresh module so two circuits can
use different regulatory edges in the same Julia session. The generated
function calls the promoter probability calculation in `Compute.jl`.
"""
function load_generated(path::AbstractString)::Module

    # A separate namespace keeps each circuit's declarations distinct -
    model = Module(gensym(:GeneratedCircuit));

    # Give the generated code the package's control function under the name it calls.
    Core.eval(model, :(const control = $control));
    Base.include(model, path);

    return model;
end
