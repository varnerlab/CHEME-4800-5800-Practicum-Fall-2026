"""
    MyCellFreeResourceModel

Store the values of the cell-free reaction that every gene shares. The
temperature is in K, the two concentrations and the two saturation constants
are in nM, the elongation rates are in nt/s and aa/s, and the two initiation
time constants are in s. The polysome number is dimensionless. The two
characteristic lengths are in nt and aa.
"""
mutable struct MyCellFreeResourceModel
    temperature::Float64;
    rnap_concentration::Float64;
    ribosome_concentration::Float64;
    transcription_elongation_rate::Float64;
    translation_elongation_rate::Float64;
    transcription_initiation_time_constant::Float64;
    translation_initiation_time_constant::Float64;
    transcription_saturation_constant::Float64;
    translation_saturation_constant::Float64;
    average_polysome_number::Float64;
    characteristic_length_of_gene_in_nt::Float64;
    characteristic_length_of_protein_in_aa::Float64;

    # The factory fills the shared reaction values -
    MyCellFreeResourceModel() = new();
end

@doc """
    MyCellFreeResourceModel() -> MyCellFreeResourceModel

Allocate an empty model with no fields initialized. This constructor takes
no arguments. Set the twelve reaction values with `build` before reading any
fields.
""" MyCellFreeResourceModel()

"""
    MyGeneModel

Store the parameters for one gene. The gene concentration is in nM, the gene
length in nt, and the protein length in aa. The leak Gibbs energy is in
kJ/mol and its weight is dimensionless. Both degradation coefficients are in
1/h. The last four fields are derived: the two maximum rates are in nM/h and
the two time constants are dimensionless.
"""
mutable struct MyGeneModel
    name::String;
    gene_concentration::Float64;
    length_of_gene_in_nt::Float64;
    length_of_protein_in_aa::Float64;
    leak_dG::Float64;
    leak_weight::Float64;
    mrna_decay::Float64;
    protein_decay::Float64;
    Vmax_X::Float64;
    tau_X::Float64;
    Vmax_L::Float64;
    tau_L::Float64;

    # The factory fills the gene name, its parameters, and its derived kinetics -
    MyGeneModel() = new();
end

@doc """
    MyGeneModel() -> MyGeneModel

Allocate an empty model with no fields initialized. This constructor takes
no arguments. Set the gene name, its six parameters, its leak weight, and its
four derived kinetic values with `build` before reading any fields.
""" MyGeneModel()

"""
    MyRegulatoryEdgeModel

Store one edge, which becomes one promoter state of the target gene. The
source and target are gene indices in declaration order. The half-binding
level is in nM, the binding order is dimensionless, the Gibbs energy is in
kJ/mol, and its weight is dimensionless. The effect is either `"activates"`
or `"represses"`.
"""
mutable struct MyRegulatoryEdgeModel
    source::Int;
    target::Int;
    effect::String;
    K::Float64;
    n::Float64;
    dG::Float64;
    weight::Float64;

    # The factory fills the regulatory endpoints and binding parameters -
    MyRegulatoryEdgeModel() = new();
end

@doc """
    MyRegulatoryEdgeModel() -> MyRegulatoryEdgeModel

Allocate an empty model with no fields initialized. This constructor takes
no arguments. Set the resolved indices, effect, and four binding
parameters with `build` before reading any fields.
""" MyRegulatoryEdgeModel()

"""
    MyCellFreeCircuitModel

Store the validated intermediate representation for code generation. Genes
are in declaration order. The reporter is a gene index. The translation
half-life is in hours. The resource model holds the values of the reaction
that every gene shares.
"""
mutable struct MyCellFreeCircuitModel
    genes::Vector{MyGeneModel};
    edges::Vector{MyRegulatoryEdgeModel};
    reporter::Int;
    translation_half_life::Float64;
    resources::MyCellFreeResourceModel;

    # The factory fills the gene and edge arrays, reporter index, half-life, and resources -
    MyCellFreeCircuitModel() = new();
end

@doc """
    MyCellFreeCircuitModel() -> MyCellFreeCircuitModel

Allocate an empty model with no fields initialized. This constructor takes
no arguments. Set the ordered genes, validated edges, reporter index,
half-life, and resource model with `build` before reading any fields.
""" MyCellFreeCircuitModel()

"""
    MySimulationModel

Store the initial concentrations in state order (nM), the run duration (h),
and the integration time step (h).
"""
mutable struct MySimulationModel
    initial::Vector{Float64};
    duration::Float64;
    step::Float64;

    # The factory fills the initial concentrations and solver times -
    MySimulationModel() = new();
end

@doc """
    MySimulationModel() -> MySimulationModel

Allocate an empty model with no fields initialized. This constructor takes
no arguments. Set the initial state vector, duration, and step with `build`
before reading any fields.
""" MySimulationModel()

"""
    MyReporterTrajectoryModel

Store corresponding sample times (h) and reporter concentrations (nM).
"""
mutable struct MyReporterTrajectoryModel
    time::Vector{Float64};
    reporter::Vector{Float64};

    # The factory fills the sample times and reporter concentrations -
    MyReporterTrajectoryModel() = new();
end

@doc """
    MyReporterTrajectoryModel() -> MyReporterTrajectoryModel

Allocate an empty model with no fields initialized. This constructor takes
no arguments. Set both output vectors with `build` before reading any fields.
""" MyReporterTrajectoryModel()

"""
    AbstractSimulationAlgorithm

The family of methods that simulate a circuit problem. Each member is a type,
and `solve(problem, algorithm)` dispatches on it to the matching `_solve`
method. The supplied `MyTsit5Algorithm` is one member; the Part 2 zero-order
hold is another.
"""
abstract type AbstractSimulationAlgorithm end

"""
    AbstractEstimationAlgorithm

The family of methods that fit parameters of an estimation problem. Each member
is a type, and `solve(problem, algorithm)` dispatches on it to the matching
`_solve` method. The Part 3 simulated annealing is a member.
"""
abstract type AbstractEstimationAlgorithm end

"""
    MyTsit5Algorithm <: AbstractSimulationAlgorithm

The fixed-step Tsit5 method of OrdinaryDiffEq, a maintained solver. `step` is
the integration step (h).
"""
struct MyTsit5Algorithm <: AbstractSimulationAlgorithm
    step::Float64;
end

"""
    MyCircuitProblemModel

Store everything needed to simulate one circuit: the circuit model, the state
labels and the reporter row, the initial state (nM) and the duration (h), and
three functions of the exact state-space form `dx/dt = A(x, t) x + B u`:

- `controls!(u, x, P)` writes the control variable of each gene into `u`;
- `statematrix!(A, x, t, circuit)` fills the state matrix;
- `inputmatrix(circuit)` returns the input matrix.
"""
mutable struct MyCircuitProblemModel
    circuit::MyCellFreeCircuitModel;
    labels::Vector{String};
    reporter::Int;
    initial::Vector{Float64};
    duration::Float64;
    controls!::Function;
    statematrix!::Function;
    inputmatrix::Function;

    # The factory fills every field -
    MyCircuitProblemModel() = new();
end

@doc """
    MyCircuitProblemModel() -> MyCircuitProblemModel

Allocate an empty problem with no fields initialized. Set the fields with
`build` before reading any of them.
""" MyCircuitProblemModel()

"""
    MyEstimationProblemModel

Store a parameter-fitting problem: the circuit problem, the position of the
edge being fit in `problem.circuit.edges`, the measurement times (h) and
reporter measurements (nM), the starting point and the bounds in search
coordinates `[dG, log10(K)]`, the zero-order hold step (h) of each simulation,
and the objective function `objective(problem, x)` to minimize.
"""
mutable struct MyEstimationProblemModel
    problem::MyCircuitProblemModel;
    edge::Int;
    times::Vector{Float64};
    measurements::Vector{Float64};
    start::Vector{Float64};
    lower::Vector{Float64};
    upper::Vector{Float64};
    step::Float64;
    objective::Function;

    # The factory fills every field -
    MyEstimationProblemModel() = new();
end

@doc """
    MyEstimationProblemModel() -> MyEstimationProblemModel

Allocate an empty problem with no fields initialized. Set the fields with
`build` before reading any of them.
""" MyEstimationProblemModel()

"""
    MyToken

One token of a CHEME 5800 circuit sentence: its `kind`, such as `"GENE"`,
`"NAME"`, or `"PERIOD"`, and its `text` as written in the file.
"""
struct MyToken
    kind::String;
    text::String;
end
