# ----------------------------------------------------------------------------
# Types
# ----------------------------------------------------------------------------

"""
    MyCellFreeResourceModel

The `[parameters]` table in `data/parameters.toml` describes one reaction shared by all
genes. Its polymerase pool limits transcription, and its ribosome pool limits
translation. The `kinetics(...)` function combines these values with the lengths of
individual genes and proteins.
"""
mutable struct MyCellFreeResourceModel
    temperature::Float64; # reaction temperature used in the Boltzmann weight (K)
    rnap_concentration::Float64; # available RNA polymerase (nM)
    ribosome_concentration::Float64; # available ribosomes (nM)
    transcription_elongation_rate::Float64; # nucleotides transcribed per second (nt/s)
    translation_elongation_rate::Float64; # amino acids translated per second (aa/s)
    transcription_initiation_time_constant::Float64; # time to initiate transcription (s)
    translation_initiation_time_constant::Float64; # time to initiate translation (s)
    transcription_saturation_constant::Float64; # shared DNA saturation constant K_X (nM)
    translation_saturation_constant::Float64; # shared mRNA saturation constant K_L (nM)
    average_polysome_number::Float64; # mean number of ribosomes per translating transcript
    characteristic_length_of_gene_in_nt::Float64; # reference length for transcription (nt)
    characteristic_length_of_protein_in_aa::Float64; # reference length for translation (aa)

    MyCellFreeResourceModel() = new();
end

"""
    MyGeneModel

Each gene contributes one mRNA state and one protein state to the concentration
vector. The circuit builder reads the gene-specific parameters, computes the leak
weight and kinetic limits, and stores them here for the rate calculations in
`Standard.jl`.
"""
mutable struct MyGeneModel
    name::String; # gene name as declared in the circuit file
    gene_concentration::Float64; # DNA template concentration, fixed throughout the simulation (nM)
    length_of_gene_in_nt::Float64; # number of transcribed nucleotides
    length_of_protein_in_aa::Float64; # number of translated amino acids
    leak_dG::Float64; # Gibbs energy of the active, unbound leak state relative to the empty promoter (kJ/mol)
    leak_weight::Float64; # Boltzmann weight of the leak state
    mrna_decay::Float64; # first-order mRNA degradation constant (1/h)
    protein_decay::Float64; # first-order protein degradation constant (1/h)
    Vmax_X::Float64; # length-corrected transcription limit before DNA saturation (nM/h)
    tau_X::Float64; # transcription initiation time divided by reference elongation time
    Vmax_L::Float64; # length-corrected translation limit before mRNA saturation (nM/h)
    tau_L::Float64; # translation initiation time divided by reference elongation time

    MyGeneModel() = new();
end

"""
    MyRegulatoryEdgeModel

One edge describes how a regulator protein acts on a target promoter. In the worked
circuit, the edge from B to A has source index 2, target index 1, and effect
`"represses"`. During fitting, the circuit keeps these endpoints while the optimizer
varies the Gibbs energy `dG` and the half-binding concentration `K`.
"""
mutable struct MyRegulatoryEdgeModel
    source::Int; # gene index of the protein that binds the promoter
    target::Int; # gene index of the promoter being regulated
    effect::String; # "activates" or "represses" transcription of the target
    K::Float64; # regulator concentration at half binding (nM)
    n::Float64; # Hill exponent for binding (dimensionless)
    dG::Float64; # Gibbs energy of the bound promoter state relative to the empty state (kJ/mol)
    weight::Float64; # Boltzmann weight computed from dG and the reaction temperature

    MyRegulatoryEdgeModel() = new();
end

"""
    MyCellFreeCircuitModel

The circuit builder resolves the gene names in the TOML files into indices. The code
generator uses those indices to write the promoter controls. The solver reads
kinetic and binding parameters from this same model.
"""
mutable struct MyCellFreeCircuitModel
    genes::Vector{MyGeneModel}; # one model per gene in declaration order, e.g., genes[2] holds B's parameters in the A/B/G circuit
    edges::Vector{MyRegulatoryEdgeModel}; # one model per regulatory interaction. Each edge's source and target are positions in genes.
    reporter::Int; # index in genes, e.g., 3 for G in the worked circuit
    translation_half_life::Float64; # time for the available translation activity to fall by half (h)
    resources::MyCellFreeResourceModel; # polymerase, ribosome, and other shared reaction parameters

    MyCellFreeCircuitModel() = new();
end

"""
    MySimulationModel

The run file specifies how long to simulate and any nonzero starting concentrations
by state label. The builder in `Factory.jl` places those concentrations in the state
order of `GeneratedModel.jl`.
"""
mutable struct MySimulationModel
    initial::Vector{Float64}; # starting mRNA and protein concentrations, in state-label order (nM)
    duration::Float64; # time from the initial to the final sample (h)
    step::Float64; # interval between integration steps (h)

    MySimulationModel() = new();
end

"""
    MyReporterTrajectoryModel

One entry pairs a solver sample time with the concentration of the reporter protein
at that time. For example, the comparison table in `runexample.jl` uses these pairs to
compare the two solvers at shared times.
"""
mutable struct MyReporterTrajectoryModel
    time::Vector{Float64}; # elapsed simulation time for each sample (h)
    reporter::Vector{Float64}; # predicted reporter protein at the corresponding time (nM)

    MyReporterTrajectoryModel() = new();
end

"""
    AbstractSimulationAlgorithm

The algorithm type selects the integration method when the driver calls
`solve(problem, algorithm)`.
The fixed-step Tsit5 method is in `Solve.jl` and the zero-order hold method is in `Standard.jl`.
"""
abstract type AbstractSimulationAlgorithm end

"""
    AbstractEstimationAlgorithm

The estimation solver accepts algorithms in this family. The worked method in
`Standard.jl` uses simulated annealing to search over feedback parameters.
"""
abstract type AbstractEstimationAlgorithm end

"""
    MyTsit5Algorithm <: AbstractSimulationAlgorithm

The Tsit5 solver evaluates the concentration balances several times within each
fixed step. The worked example compares its reporter trajectory with the zero-order
hold trajectory.
"""
struct MyTsit5Algorithm <: AbstractSimulationAlgorithm
    step::Float64; # integration step and sampling interval (h)
end

"""
    MyCircuitProblemModel

The solver evaluates the balance `dx/dt = A(x,t) * x + B * u` with this circuit and
its initial state. The generated control function supplies `u`, the vector of promoter
activities. In the worked example, G is gene 3 but its protein occupies state row 6,
after the three mRNA rows.
"""
mutable struct MyCircuitProblemModel
    circuit::MyCellFreeCircuitModel; # genes, regulatory edges, and numerical parameters for this simulation
    labels::Vector{String}; # all mRNA names followed by all protein names, in gene order
    reporter::Int; # row of the reporter protein in the solution matrix
    initial::Vector{Float64}; # concentrations at time zero, in label order (nM)
    duration::Float64; # elapsed time at the last sample (h)
    controls!::Function; # fills u with promoter activities from the current protein concentrations
    statematrix!::Function; # fills A with translation and decay coefficients at the current state and time (1/h)
    inputmatrix::Function; # returns B, the matrix of transcription limits (nM/h)

    MyCircuitProblemModel() = new();
end

"""
    MyEstimationProblemModel

One fit varies two parameters of one regulatory edge. The loss function compares the
simulated reporter with measurements at the same times. Simulated annealing searches
for the pair with the smallest loss.
"""
mutable struct MyEstimationProblemModel
    problem::MyCircuitProblemModel; # compiled simulation to copy for each trial
    edge::Int; # position of the selected edge in problem.circuit.edges
    times::Vector{Float64}; # measurement times from the CSV file (h)
    measurements::Vector{Float64}; # measured reporter concentration at each corresponding time (nM)
    start::Vector{Float64}; # initial pair [dG, log10(K)] from the parameter file
    lower::Vector{Float64}; # lower bound for each search coordinate
    upper::Vector{Float64}; # upper bound for each search coordinate
    step::Float64; # integration step used for each trial (h)
    objective::Function; # the loss function called with the estimation problem and a trial pair

    MyEstimationProblemModel() = new();
end

"""
    MyToken

A token stores one word or period from the circuit text. For example, the sentence `Gene A.`
produces three tokens. The parser checks their kinds and uses the original
spelling of `A` as the gene name.
"""
struct MyToken
    kind::String; # grammar label, such as GENE, NAME, or PERIOD
    text::String; # characters as written in the input, including capitalization
end

# ----------------------------------------------------------------------------
# Public constructors
# ----------------------------------------------------------------------------

@doc """
    MyCellFreeResourceModel() -> MyCellFreeResourceModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the shared reaction conditions from the parameter table.
""" MyCellFreeResourceModel()

@doc """
    MyGeneModel() -> MyGeneModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the lengths, decay constants and kinetic limits for one gene.
""" MyGeneModel()

@doc """
    MyRegulatoryEdgeModel() -> MyRegulatoryEdgeModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the gene indices and binding parameters for one regulatory edge.
""" MyRegulatoryEdgeModel()

@doc """
    MyCellFreeCircuitModel() -> MyCellFreeCircuitModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the gene and edge vectors, reporter index and shared reaction conditions.
""" MyCellFreeCircuitModel()

@doc """
    MySimulationModel() -> MySimulationModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the initial concentrations, run duration and step.
""" MySimulationModel()

@doc """
    MyReporterTrajectoryModel() -> MyReporterTrajectoryModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the vectors of sample times and reporter concentrations.
""" MyReporterTrajectoryModel()

@doc """
    MyCircuitProblemModel() -> MyCircuitProblemModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the initial state, state labels and functions used to evaluate the balances.
""" MyCircuitProblemModel()

@doc """
    MyEstimationProblemModel() -> MyEstimationProblemModel

Allocate an uninitialized model. Use the `build(...)` method in `Factory.jl`
to populate the selected edge, measurement data, parameter bounds and objective function.
""" MyEstimationProblemModel()
