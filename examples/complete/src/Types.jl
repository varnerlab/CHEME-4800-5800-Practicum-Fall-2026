# ----------------------------------------------------------------------------
# Types
# ----------------------------------------------------------------------------

"""
    MyCellFreeResourceModel()

The constructor allocates an uninitialized model for the shared reaction. The
`build(...)` method in `Factory.jl` fills it from the `[parameters]` table in
`data/parameters.toml`. The polymerase pool limits transcription and the ribosome
pool limits translation for all genes in that reaction.

### Fields

- The `temperature::Float64` field gives the reaction temperature (K) used to convert promoter
  Gibbs energies into state weights.
- The `rnap_concentration::Float64` field gives the concentration of RNA polymerase available
  to transcribe the genes (nM).
- The `ribosome_concentration::Float64` field gives the concentration of ribosomes available
  to translate their mRNAs (nM).
- The `transcription_elongation_rate::Float64` field gives the number of nucleotides one
  polymerase transcribes per second (nt/s).
- The `translation_elongation_rate::Float64` field gives the number of amino acids one
  ribosome adds per second (aa/s).
- The `transcription_initiation_time_constant::Float64` field gives the time required to
  initiate transcription (s).
- The `translation_initiation_time_constant::Float64` field gives the time required to
  initiate translation (s).
- The `transcription_saturation_constant::Float64` field gives the DNA saturation constant in
  the transcription rate denominator (nM).
- The `translation_saturation_constant::Float64` field gives the mRNA saturation constant in
  the translation rate denominator (nM).
- The `average_polysome_number::Float64` field gives the mean number of ribosomes translating
  one mRNA at the same time.
- The `characteristic_length_of_gene_in_nt::Float64` field gives the reference gene length
  (nt) used to calculate the reference transcription time.
- The `characteristic_length_of_protein_in_aa::Float64` field gives the reference protein
  length (aa) used to calculate the reference translation time.
"""
mutable struct MyCellFreeResourceModel

    # data fields -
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

    MyCellFreeResourceModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
end

"""
    MyGeneModel()

Each gene contributes one mRNA state and one protein state to the concentration
vector. The constructor allocates an uninitialized gene. The `build(...)` method in
`Factory.jl` stores the lengths, decay constants, promoter leak weight, and kinetic
limits supplied by the circuit builder.

### Fields

- The `name::String` field holds the gene identifier used in the circuit and parameter files,
  such as `"G"`.
- The `gene_concentration::Float64` field gives the concentration of this gene's DNA template
  (nM), held constant during the simulation.
- The `length_of_gene_in_nt::Float64` field gives the number of nucleotides transcribed from
  this gene.
- The `length_of_protein_in_aa::Float64` field gives the number of amino acids in the protein
  encoded by this gene.
- The `leak_dG::Float64` field gives the Gibbs energy of the active, unbound promoter relative
  to the empty, inactive promoter (kJ/mol).
- The `leak_weight::Float64` field holds the dimensionless Boltzmann weight calculated from
  `leak_dG` and the reaction temperature.
- The `mrna_decay::Float64` field gives the first-order degradation constant for this gene's
  mRNA (1/h).
- The `protein_decay::Float64` field gives the first-order degradation constant for its
  protein (1/h).
- The `Vmax_X::Float64` field gives the transcription rate limit for this gene's length
  (nM/h), before accounting for DNA saturation or promoter activity.
- The `tau_X::Float64` field is the ratio of transcription initiation time to the time needed
  to transcribe a reference-length gene (dimensionless).
- The `Vmax_L::Float64` field gives the translation rate limit for this protein's length
  (nM/h), before accounting for mRNA saturation or the loss of translation activity over time.
- The `tau_L::Float64` field is the ratio of translation initiation time to the time needed to
  translate a reference-length protein (dimensionless).
"""
mutable struct MyGeneModel

    # data fields -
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

    MyGeneModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
end

"""
    MyRegulatoryEdgeModel()

The constructor allocates an uninitialized edge. The `build(...)` method in
`Factory.jl` fills in the source and target gene indices, effect, and binding
parameters. In the supplied circuit, protein B represses gene A, so the source is 2
and the target is 1. The fit varies the Gibbs energy `dG` and half-binding
concentration `K` for that edge.

### Fields

- The `source::Int` field is the position in `circuit.genes` of the gene that produces the
  regulator protein.
- The `target::Int` field is the position in `circuit.genes` of the gene whose promoter that
  protein binds.
- The `effect::String` field holds `"activates"` or `"represses"`. It determines whether the
  protein-bound promoter state can transcribe.
- The `K::Float64` field gives the regulator protein concentration (nM) at which the Hill
  binding fraction equals one half.
- The `n::Float64` field is the dimensionless Hill exponent that controls how sharply binding
  changes with regulator concentration.
- The `dG::Float64` field gives the Gibbs energy of the protein-bound promoter state relative
  to the empty promoter (kJ/mol).
- The `weight::Float64` field holds the dimensionless Boltzmann weight calculated from `dG`
  and the reaction temperature.
"""
mutable struct MyRegulatoryEdgeModel

    # data fields -
    source::Int; # gene index of the protein that binds the promoter
    target::Int; # gene index of the promoter being regulated
    effect::String; # "activates" or "represses" transcription of the target
    K::Float64; # regulator concentration at half binding (nM)
    n::Float64; # Hill exponent for binding (dimensionless)
    dG::Float64; # Gibbs energy of the bound promoter state relative to the empty state (kJ/mol)
    weight::Float64; # Boltzmann weight computed from dG and the reaction temperature

    MyRegulatoryEdgeModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
end

"""
    MyCellFreeCircuitModel()

The constructor allocates an uninitialized circuit. The `build(...)` method in
`Factory.jl` stores the genes, regulatory edges, reporter index, and shared reaction
conditions. The code generator uses the gene indices to write the promoter controls.
The solver reads kinetic and binding parameters from the same circuit.

### Fields

- The `genes::Vector{MyGeneModel}` field holds one model per gene in declaration order. For
  the supplied circuit, `genes[2]` holds B's parameters.
- The `edges::Vector{MyRegulatoryEdgeModel}` field holds one interaction per element. Each
  edge uses indices into `genes` to identify its source and target.
- The `reporter::Int` field is the position of the reporter gene in `genes`. For G this is 3
  in the supplied circuit.
- The `translation_half_life::Float64` field gives the time (h) for the available translation
  activity to fall to half its initial value.
- The `resources::MyCellFreeResourceModel` field holds the polymerase and ribosome
  concentrations, reaction temperature, and other parameters shared by all genes.
"""
mutable struct MyCellFreeCircuitModel

    # data fields -
    genes::Vector{MyGeneModel}; # one model per gene in declaration order, e.g., genes[2] holds B's parameters in the A/B/G circuit
    edges::Vector{MyRegulatoryEdgeModel}; # one model per regulatory interaction. Each edge's source and target are positions in genes.
    reporter::Int; # index in genes, e.g., 3 for G in the worked circuit
    translation_half_life::Float64; # time for the available translation activity to fall by half (h)
    resources::MyCellFreeResourceModel; # polymerase, ribosome, and other shared reaction parameters

    MyCellFreeCircuitModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
end

"""
    MySimulationModel()

The constructor allocates an uninitialized simulation model. The `build(...)` method
in `Factory.jl` reads the duration and step (h) from the run file and places the
initial concentrations (nM) in the state order given by `GeneratedModel.jl`.

### Fields

- The `initial::Vector{Float64}` field holds the concentrations at time zero (nM), with all
  mRNAs first and then all proteins in gene declaration order.
- The `duration::Float64` field gives the elapsed time from the initial state to the final
  sample (h).
- The `step::Float64` field gives the time between successive integration steps (h).
"""
mutable struct MySimulationModel

    # data fields -
    initial::Vector{Float64}; # starting mRNA and protein concentrations, in state-label order (nM)
    duration::Float64; # time from the initial to the final sample (h)
    step::Float64; # interval between integration steps (h)

    MySimulationModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
end

"""
    MyReporterTrajectoryModel()

The constructor allocates an uninitialized trajectory. The `build(...)` method in
`Factory.jl` stores each sample time (h) and the reporter protein concentration (nM)
at that time. The worked example uses these pairs to compare the two solvers at
shared times.

### Fields

- Each entry of `time::Vector{Float64}` gives the elapsed time (h) at one saved simulation
  sample.
- Each entry of `reporter::Vector{Float64}` gives the predicted reporter protein concentration
  (nM) at the corresponding entry of `time`.
"""
mutable struct MyReporterTrajectoryModel

    # data fields -
    time::Vector{Float64}; # elapsed simulation time for each sample (h)
    reporter::Vector{Float64}; # predicted reporter protein at the corresponding time (nM)

    MyReporterTrajectoryModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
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

### Fields

- The `step::Float64` field gives the fixed time increment (h) used both to advance Tsit5 and
  to save concentration samples.
"""
struct MyTsit5Algorithm <: AbstractSimulationAlgorithm

    # data fields -
    step::Float64; # integration step and sampling interval (h)
end

"""
    MyCircuitProblemModel()

The constructor allocates an uninitialized simulation problem. The `build(...)`
method in `Factory.jl` combines the circuit, initial concentrations, state labels,
and functions for the balance `dx/dt = A(x,t) * x + B * u`. The generated control
function supplies the promoter activities in `u`. In the supplied circuit, G is gene
3 and its protein occupies state row 6.

### Fields

- The `circuit::MyCellFreeCircuitModel` field supplies the genes, regulatory edges, and
  kinetic parameters for this simulation.
- The `labels::Vector{String}` field names the solution rows. For the supplied circuit, the
  order is `m_A, m_B, m_G, p_A, p_B, p_G`.
- The `reporter::Int` field selects the reporter **protein row** in the solution matrix. For G
  it is row 6, since the three mRNA rows come first.
- Each entry of `initial::Vector{Float64}` gives the starting concentration (nM) of the state
  at the same position in `labels`.
- The `duration::Float64` field gives the final simulation time (h), measured from time zero.
- The `controls!::Function` field stores the generated function. Calling
  `controls!(u, x, circuit)` fills `u` with one dimensionless promoter activity per gene using
  the protein concentrations in `x`.
- The `statematrix!::Function` field stores the function that fills `A`. Calling
  `statematrix!(A, x, t, circuit)` evaluates the translation and decay coefficients (1/h) at
  concentrations `x` and time `t` (h).
- The `inputmatrix::Function` field stores the function that returns `B`. Calling
  `inputmatrix(circuit)` gives the fully active transcription rate (nM/h) for each gene in its
  mRNA row.
"""
mutable struct MyCircuitProblemModel

    # data fields -
    circuit::MyCellFreeCircuitModel; # genes, regulatory edges, and numerical parameters for this simulation
    labels::Vector{String}; # all mRNA names followed by all protein names, in gene order
    reporter::Int; # row of the reporter protein in the solution matrix
    initial::Vector{Float64}; # concentrations at time zero, in label order (nM)
    duration::Float64; # elapsed time at the last sample (h)
    controls!::Function; # fills u with promoter activities from the current protein concentrations
    statematrix!::Function; # fills A with translation and decay coefficients at the current state and time (1/h)
    inputmatrix::Function; # returns B, the matrix of transcription limits (nM/h)

    MyCircuitProblemModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
end

"""
    MyEstimationProblemModel()

The constructor allocates an uninitialized fitting problem. The `build(...)` method
in `Factory.jl` stores the selected edge, parameter bounds, measurement times and
concentrations, and objective function. Simulated annealing varies two parameters of
that edge, looking for the pair with the smallest loss.

### Fields

- The `problem::MyCircuitProblemModel` field holds the compiled simulation problem that the
  loss function copies for each trial.
- The `edge::Int` field selects the interaction to fit by its position in
  `problem.circuit.edges`.
- Each entry of `times::Vector{Float64}` gives the elapsed time (h) of one reporter
  measurement.
- Each entry of `measurements::Vector{Float64}` gives the measured reporter protein
  concentration (nM) at the corresponding entry of `times`.
- The `start::Vector{Float64}` field holds the initial search coordinates `[dG, log10(K)]`.
  Here `dG` is in kJ/mol and the logarithm uses the numerical value of `K` in nM.
- The `lower::Vector{Float64}` field holds the smallest allowed values of `dG` and `log10(K)`,
  in that order.
- The `upper::Vector{Float64}` field holds the largest allowed values of `dG` and `log10(K)`,
  in that order.
- The `step::Float64` field gives the integration step (h) for every trial simulation. Each
  measurement time must fall on a simulation step.
- The `objective::Function` field stores the loss function. Calling
  `estimation.objective(estimation, trial_parameters)` returns the sum of squared reporter
  errors after each error has been divided by the largest measurement.
"""
mutable struct MyEstimationProblemModel

    # data fields -
    problem::MyCircuitProblemModel; # compiled simulation to copy for each trial
    edge::Int; # position of the selected edge in problem.circuit.edges
    times::Vector{Float64}; # measurement times from the CSV file (h)
    measurements::Vector{Float64}; # measured reporter concentration at each corresponding time (nM)
    start::Vector{Float64}; # initial pair [dG, log10(K)] from the parameter file
    lower::Vector{Float64}; # lower bound for each search coordinate
    upper::Vector{Float64}; # upper bound for each search coordinate
    step::Float64; # integration step used for each trial (h)
    objective::Function; # the loss function called with the estimation problem and a trial pair

    MyEstimationProblemModel() = new(); # build an *empty* model. We add stuff in the build method in Factory.jl
end

"""
    MyToken

A token stores one word or period from the circuit text. For example, the sentence `Gene A.`
produces three tokens. The parser checks their kinds and uses the original
spelling of `A` as the gene name.

### Fields

- The `kind::String` field holds the grammar label. In `Gene A.`, the word `Gene` has kind
  `"GENE"` and the identifier `A` has kind `"NAME"`.
- The `text::String` field holds the characters as written in the input. For the first token
  of `Gene A.` it is `"Gene"`, preserving the original capitalization.
"""
struct MyToken

    # data fields -
    kind::String; # grammar label, such as GENE, NAME, or PERIOD
    text::String; # characters as written in the input, including capitalization
end
