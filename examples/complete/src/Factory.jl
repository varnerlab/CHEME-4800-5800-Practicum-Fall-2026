# ----------------------------------------------------------------------------
# Public model builders
# ----------------------------------------------------------------------------

"""
    build(MyCellFreeResourceModel, data::NamedTuple) -> MyCellFreeResourceModel

Store the shared reaction conditions passed by the parameter-table builder.
The fields of `data` are already in the units listed on `MyCellFreeResourceModel`
in `Types.jl`. Every gene reads from this one polymerase and ribosome pool.
"""
function build(modeltype::Type{MyCellFreeResourceModel}, data::NamedTuple)::MyCellFreeResourceModel

    # Set the reaction temperature used to convert Gibbs energies to promoter weights -
    model = modeltype();
    model.temperature = data.temperature; # reaction temperature used in the Boltzmann weight (K)

    # Transcription draws on the polymerase pool, translation on the ribosome pool -
    model.rnap_concentration = data.rnap_concentration; # available RNA polymerase (nM)
    model.ribosome_concentration = data.ribosome_concentration; # available ribosomes (nM)
    model.transcription_elongation_rate = data.transcription_elongation_rate; # nucleotides transcribed per second (nt/s)
    model.translation_elongation_rate = data.translation_elongation_rate; # amino acids translated per second (aa/s)
    model.transcription_initiation_time_constant = data.transcription_initiation_time_constant; # time to initiate transcription (s)
    model.translation_initiation_time_constant = data.translation_initiation_time_constant; # time to initiate translation (s)
    model.transcription_saturation_constant = data.transcription_saturation_constant; # shared DNA saturation constant K_X (nM)
    model.translation_saturation_constant = data.translation_saturation_constant; # shared mRNA saturation constant K_L (nM)

    # Account for multiple ribosomes translating each mRNA -
    model.average_polysome_number = data.average_polysome_number; # mean number of ribosomes per translating transcript

    # The maximum rates and time constants are computed at the characteristic lengths -
    model.characteristic_length_of_gene_in_nt = data.characteristic_length_of_gene_in_nt; # reference length for transcription (nt)
    model.characteristic_length_of_protein_in_aa = data.characteristic_length_of_protein_in_aa; # reference length for translation (aa)

    return model;
end

"""
    build(MyCellFreeResourceModel, table::AbstractDict) -> MyCellFreeResourceModel

Read the twelve positive numbers in the `[parameters]` table of
`data/parameters.toml`. For example, RNA polymerase concentration (nM) and
transcription elongation speed (nt/s) enter the calculation of the maximum
mRNA production rate. A missing, nonfinite, or nonpositive value raises an
`ArgumentError` identifying the field.
"""
function build(modeltype::Type{MyCellFreeResourceModel}, table::AbstractDict)::MyCellFreeResourceModel

    where_from = "cell-free parameters";

    # All twelve reaction conditions must be finite and positive. Each error names its TOML key -
    temperature = read_number(table, "temperature", where_from; positive=true);
    polymerase = read_number(table, "rnap_concentration", where_from; positive=true);
    ribosomes = read_number(table, "ribosome_concentration", where_from; positive=true);
    tx_speed = read_number(table, "transcription_elongation_rate", where_from; positive=true);
    tl_speed = read_number(table, "translation_elongation_rate", where_from; positive=true);
    tx_start_time = read_number(table, "transcription_initiation_time_constant", where_from; positive=true);
    tl_start_time = read_number(table, "translation_initiation_time_constant", where_from; positive=true);
    dna_saturation = read_number(table, "transcription_saturation_constant", where_from; positive=true);
    mrna_saturation = read_number(table, "translation_saturation_constant", where_from; positive=true);
    polysome_number = read_number(table, "average_polysome_number", where_from; positive=true);
    gene_length = read_number(table, "characteristic_length_of_gene_in_nt", where_from; positive=true);
    protein_length = read_number(table, "characteristic_length_of_protein_in_aa", where_from; positive=true);

    # Pass the validated values to the reaction model in their original units -
    data = (
        temperature=temperature, # reaction temperature used in the Boltzmann weight (K)
        rnap_concentration=polymerase, # available RNA polymerase (nM)
        ribosome_concentration=ribosomes, # available ribosomes (nM)
        transcription_elongation_rate=tx_speed, # nucleotides transcribed per second (nt/s)
        translation_elongation_rate=tl_speed, # amino acids translated per second (aa/s)
        transcription_initiation_time_constant=tx_start_time, # time to initiate transcription (s)
        translation_initiation_time_constant=tl_start_time, # time to initiate translation (s)
        transcription_saturation_constant=dna_saturation, # shared DNA saturation constant K_X (nM)
        translation_saturation_constant=mrna_saturation, # shared mRNA saturation constant K_L (nM)
        average_polysome_number=polysome_number, # mean number of ribosomes per translating transcript
        characteristic_length_of_gene_in_nt=gene_length, # reference length for transcription (nt)
        characteristic_length_of_protein_in_aa=protein_length # reference length for translation (aa)
    );

    return build(modeltype, data);
end

"""
    build(MyGeneModel, data::NamedTuple) -> MyGeneModel

Collect the quantities needed to simulate one gene. The circuit builder in
`Standard.jl` supplies DNA concentration, lengths and decay constants from
the gene's parameter table. It uses `weight(...)` and `kinetics(...)` to
supply the leak weight and four kinetic values before calling this method.
"""
function build(modeltype::Type{MyGeneModel}, data::NamedTuple)::MyGeneModel

    # Store the DNA concentration and the lengths used for this gene's production rates -
    model = modeltype();
    model.name = data.name; # gene name as declared in the circuit file
    model.gene_concentration = data.gene_concentration; # DNA template concentration, fixed throughout the simulation (nM)
    model.length_of_gene_in_nt = data.length_of_gene_in_nt; # number of transcribed nucleotides
    model.length_of_protein_in_aa = data.length_of_protein_in_aa; # number of translated amino acids

    # The leak state transcribes the gene with no regulator bound -
    model.leak_dG = data.leak_dG; # Gibbs energy of the active, unbound leak state relative to the empty promoter (kJ/mol)
    model.leak_weight = data.leak_weight; # Boltzmann weight of the leak state

    # Keep first-order degradation separate from the production terms -
    model.mrna_decay = data.mrna_decay; # first-order mRNA degradation constant (1/h)
    model.protein_decay = data.protein_decay; # first-order protein degradation constant (1/h)

    # The derived kinetics come from the shared reaction values and the two lengths -
    model.Vmax_X = data.Vmax_X; # length-corrected transcription limit before DNA saturation (nM/h)
    model.tau_X = data.tau_X; # transcription initiation time divided by reference elongation time
    model.Vmax_L = data.Vmax_L; # length-corrected translation limit before mRNA saturation (nM/h)
    model.tau_L = data.tau_L; # translation initiation time divided by reference elongation time

    return model;
end

"""
    build(MyRegulatoryEdgeModel, data::NamedTuple) -> MyRegulatoryEdgeModel

Store one regulator-bound state of the target promoter. The calling method
has resolved the source and target names to gene indices. For example, the
B-represses-A edge carries indices 2 and 1. Updating its binding parameters
during a fit changes the activity of A's promoter.
"""
function build(modeltype::Type{MyRegulatoryEdgeModel}, data::NamedTuple)::MyRegulatoryEdgeModel

    # Store the direction, effect, and binding parameters of this interaction -
    model = modeltype();
    model.source = data.source; # gene index of the protein that binds the promoter
    model.target = data.target; # gene index of the promoter being regulated
    model.effect = data.effect; # "activates" or "represses" transcription of the target
    model.K = data.K; # regulator concentration at half binding (nM)
    model.n = data.n; # Hill exponent for binding (dimensionless)
    model.dG = data.dG; # Gibbs energy of the bound promoter state relative to the empty state (kJ/mol)
    model.weight = data.weight; # Boltzmann weight computed from dG and the reaction temperature

    return model;
end

"""
    build(MyCellFreeCircuitModel, data::NamedTuple) -> MyCellFreeCircuitModel

Assemble the circuit from the gene and edge vectors prepared in `Standard.jl`.
Both vectors are shared with the caller. The reporter is still a gene index
at this point. Code generation uses the number of genes to obtain the row
of its protein in the solution matrix.
"""
function build(modeltype::Type{MyCellFreeCircuitModel}, data::NamedTuple)::MyCellFreeCircuitModel

    # Assemble the genes, edges, and reaction conditions used to simulate the circuit -
    model = modeltype();
    model.genes = data.genes; # gene models in declaration order
    model.edges = data.edges; # source and target indices refer to entries in genes
    model.reporter = data.reporter; # index in genes, e.g., 3 for G in the worked circuit
    model.translation_half_life = data.translation_half_life; # time for the available translation activity to fall by half (h)
    model.resources = data.resources; # polymerase, ribosome, and other shared reaction parameters

    return model;
end

"""
    build(MyReporterTrajectoryModel, data::NamedTuple) -> MyReporterTrajectoryModel

Keep the sample times (h) and predicted reporter concentrations (nM) together.
The returned model shares the supplied vectors. The caller must supply one
concentration per time, in the same order.
"""
function build(modeltype::Type{MyReporterTrajectoryModel}, data::NamedTuple)::MyReporterTrajectoryModel

    # Pair each predicted reporter concentration with its sample time -
    model = modeltype();
    model.time = data.time; # elapsed simulation time for each sample (h)
    model.reporter = data.reporter; # predicted reporter protein at the corresponding time (nM)

    return model;
end

"""
    build(MySimulationModel, path::AbstractString, labels::AbstractVector{String}) -> MySimulationModel

Read the run duration and step (h), then place the optional `[initial]` values
in the order of the generated state labels. For example, an initial `p_G`
value goes in row 6 of the worked model. Any omitted state starts at zero nM.
An unknown label, invalid concentration, or missing or invalid time setting
raises an `ArgumentError`. Invalid TOML syntax propagates from the file parser.
"""
function build(
    modeltype::Type{MySimulationModel},
    path::AbstractString,
    labels::AbstractVector{String},
)::MySimulationModel

    # Read the run file and check its labels against the generated state labels -
    settings = TOML.parsefile(path);
    levels = get(settings, "initial", Dict{String,Float64}()); # an omitted [initial] table supplies no overrides to the zero initial state

    # Require a table so each initial concentration has a state label -
    if !(levels isa AbstractDict)
        throw(ArgumentError("[initial] must be a table"));
    end

    # Check the labels supplied in the run file against the generated state labels -
    for name ∈ keys(levels)

        # Identify a supplied concentration that has no corresponding model state -
        if !(name ∈ labels)
            throw(ArgumentError("Unknown initial state $name"));
        end
    end

    # Build the initial vector in the row order used by the solver -
    initial = Float64[];

    # Assign a concentration to each generated state label -
    for name ∈ labels

        # Use the concentration specified for this state when present -
        if haskey(levels, name)
            push!(initial, read_number(levels, name, "initial state"));

        # Start an omitted state at zero nM -
        else
            push!(initial, 0.0);
        end
    end

    # Combine the ordered initial state with the time settings from the run file -
    model = modeltype();
    model.initial = initial; # starting mRNA and protein concentrations, in state-label order (nM)
    model.duration = read_number(settings, "duration", "run file"; positive=true); # time from the initial to the final sample (h)
    model.step = read_number(settings, "step", "run file"; positive=true); # interval between integration steps (h)

    return model;
end

"""
    build(MySimulationModel, data::NamedTuple) -> MySimulationModel

Use the initial concentrations and time settings already held in memory.
The caller supplies the state vector in solver row order. The public solver
checks that the duration contains a whole number of steps before integrating.
"""
function build(modeltype::Type{MySimulationModel}, data::NamedTuple)::MySimulationModel

    # Store the initial state and time settings supplied by the caller -
    model = modeltype();
    model.initial = data.initial; # starting mRNA and protein concentrations, in state-label order (nM)
    model.duration = data.duration; # time from the initial to the final sample (h)
    model.step = data.step; # interval between integration steps (h)

    return model;
end

"""
    build(MyTsit5Algorithm, data::NamedTuple) -> MyTsit5Algorithm

Use the positive time step in `data.step` (h) for the Tsit5 reference run.
A zero, negative, or nonfinite value raises an `ArgumentError`.
"""
function build(modeltype::Type{MyTsit5Algorithm}, data::NamedTuple)::MyTsit5Algorithm

    # A zero, negative, or infinite step cannot advance the simulation -
    if !isfinite(data.step) || data.step <= 0.0
        throw(ArgumentError("step must be finite and positive, got $(data.step)"));
    end
    return modeltype(data.step);
end

"""
    build(MyCircuitProblemModel, data::NamedTuple) -> MyCircuitProblemModel

Combine the circuit and run settings with the functions that evaluate
`dx/dt = A * x + B * u`. The generated module supplies the reporter row,
state labels, and promoter controls. The two matrix functions come from
`Standard.jl`. The model needs one initial concentration per state label.
A length mismatch raises an `ArgumentError`.
"""
function build(modeltype::Type{MyCircuitProblemModel}, data::NamedTuple)::MyCircuitProblemModel

    # Require one initial concentration for each state label -
    if length(data.initial) != length(data.labels)
        throw(ArgumentError("the initial state needs one entry per state label"));
    end

    # Associate the circuit and initial state with the functions that compute its balances -
    model = modeltype();
    model.circuit = data.circuit; # genes, regulatory edges, and numerical parameters for this simulation
    model.labels = data.labels; # all mRNA names followed by all protein names, in gene order
    model.reporter = data.reporter; # row of the reporter protein in the solution matrix
    model.initial = data.initial; # concentrations at time zero, in label order (nM)
    model.duration = data.duration; # elapsed time at the last sample (h)
    model.controls! = data.controls!; # fills u with promoter activities from the current protein concentrations
    model.statematrix! = data.statematrix!; # fills A with translation and decay coefficients at the current state and time (1/h)
    model.inputmatrix = data.inputmatrix; # returns B, the matrix of transcription limits (nM/h)

    return model;
end

"""
    build(MyEstimationProblemModel, data::NamedTuple) -> MyEstimationProblemModel

Prepare one edge for fitting against the measured reporter. Starting values
and bounds use `[dG, log10(K)]`. Each lower bound must be below its upper
bound, and the initial pair must lie inside those bounds.

Each measurement needs a concentration and a time on the solver grid. For
example, a measurement at 0.25 h with a 0.025 h step uses the state after ten
steps. The loss in `Standard.jl` reads this state from column 11 because the
initial state occupies column 1. Inconsistent bounds, an out-of-range start,
unequal sample counts or an off-grid measurement raise an `ArgumentError`.
"""
function build(modeltype::Type{MyEstimationProblemModel}, data::NamedTuple)::MyEstimationProblemModel

    # The bounds must enclose a region, and the start must lie inside it -
    for i ∈ eachindex(data.lower)

        # Require a nonempty search interval for this parameter -
        if !(data.lower[i] < data.upper[i]) # both bound vectors use the order [dG, log10(K)] in the edge fit
            throw(ArgumentError("lower bound $(data.lower[i]) is not below upper bound $(data.upper[i])"));
        end

        # Check that the starting value lies in this parameter's interval -
        if data.start[i] < data.lower[i] || data.start[i] > data.upper[i]
            throw(ArgumentError("start $(data.start) lies outside the bounds"));
        end
    end

    # Require one measured reporter concentration per measurement time -
    if length(data.times) != length(data.measurements)
        throw(ArgumentError("the measurements need one value per measurement time"));
    end

    # Each measurement must fall on a simulation sample -
    for t ∈ data.times
        steps = t / data.step;

        # Reject a measurement that falls between two simulation samples -
        if !isapprox(steps, round(steps); atol=1e-9) # allow roundoff when the step count is very close to an integer
            throw(ArgumentError("measurement time $t h is not a whole number of $(data.step) h steps"));
        end
    end

    # Pair the measured reporter data with the trial parameters and loss function -
    model = modeltype();
    model.problem = data.problem; # compiled simulation to copy for each trial
    model.edge = data.edge; # position of the selected edge in problem.circuit.edges
    model.times = data.times; # measurement times from the CSV file (h)
    model.measurements = data.measurements; # measured reporter concentration at each corresponding time (nM)
    model.start = data.start; # initial pair [dG, log10(K)] from the parameter file
    model.lower = data.lower; # lower bound for each search coordinate
    model.upper = data.upper; # upper bound for each search coordinate
    model.step = data.step; # integration step used for each trial (h)
    model.objective = data.objective; # the loss function called with the estimation problem and a trial pair

    return model;
end
