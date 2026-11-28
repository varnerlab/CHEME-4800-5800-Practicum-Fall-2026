"""
    build(MyCellFreeResourceModel, data::NamedTuple) -> MyCellFreeResourceModel

Build the shared values of the cell-free reaction.

### Arguments
- `data` contains `temperature` (K), `rnap_concentration` and
  `ribosome_concentration` (nM), `transcription_elongation_rate` (nt/s),
  `translation_elongation_rate` (aa/s), the two initiation time constants (s),
  `transcription_saturation_constant` and `translation_saturation_constant`
  (nM), `average_polysome_number`, and the characteristic lengths
  `characteristic_length_of_gene_in_nt` (nt) and
  `characteristic_length_of_protein_in_aa` (aa).

### Returns
A new resource model with every field set. The caller checks the ranges
before calling this builder. Missing or incompatible fields raise a Julia error.
"""
function build(modeltype::Type{MyCellFreeResourceModel}, data::NamedTuple)::MyCellFreeResourceModel
    model = modeltype();
    # The temperature sets the weight of every promoter state -
    model.temperature = data.temperature;
    # Transcription draws on the polymerase pool, translation on the ribosome pool -
    model.rnap_concentration = data.rnap_concentration;
    model.ribosome_concentration = data.ribosome_concentration;
    model.transcription_elongation_rate = data.transcription_elongation_rate;
    model.translation_elongation_rate = data.translation_elongation_rate;
    model.transcription_initiation_time_constant = data.transcription_initiation_time_constant;
    model.translation_initiation_time_constant = data.translation_initiation_time_constant;
    model.transcription_saturation_constant = data.transcription_saturation_constant;
    model.translation_saturation_constant = data.translation_saturation_constant;
    # Each transcript carries several ribosomes, which amplifies translation -
    model.average_polysome_number = data.average_polysome_number;
    # The maximum rates and time constants are computed at the characteristic lengths -
    model.characteristic_length_of_gene_in_nt = data.characteristic_length_of_gene_in_nt;
    model.characteristic_length_of_protein_in_aa = data.characteristic_length_of_protein_in_aa;
    return model;
end

"""
    build(MyCellFreeResourceModel, table::AbstractDict) -> MyCellFreeResourceModel

Read and check the shared values of the cell-free reaction.

### Arguments
- `table` is the parsed `[parameters]` table of a parameter file. Every one
  of the twelve fields is required, and each must be a finite number above zero.

### Returns
A new resource model. The temperature divides the Gibbs energy of every
promoter state, so it is required to be above zero like the rest.

### Errors
Throw `ArgumentError` naming any field that is missing or invalid.
"""
function build(modeltype::Type{MyCellFreeResourceModel}, table::AbstractDict)::MyCellFreeResourceModel
    where_from = "cell-free parameters";
    # Read every field through the same check, so a bad value names itself -
    data = (temperature=read_number(table, "temperature", where_from; positive=true),
            rnap_concentration=read_number(table, "rnap_concentration", where_from; positive=true),
            ribosome_concentration=read_number(table, "ribosome_concentration", where_from; positive=true),
            transcription_elongation_rate=read_number(table, "transcription_elongation_rate", where_from; positive=true),
            translation_elongation_rate=read_number(table, "translation_elongation_rate", where_from; positive=true),
            transcription_initiation_time_constant=read_number(table, "transcription_initiation_time_constant", where_from; positive=true),
            translation_initiation_time_constant=read_number(table, "translation_initiation_time_constant", where_from; positive=true),
            transcription_saturation_constant=read_number(table, "transcription_saturation_constant", where_from; positive=true),
            translation_saturation_constant=read_number(table, "translation_saturation_constant", where_from; positive=true),
            average_polysome_number=read_number(table, "average_polysome_number", where_from; positive=true),
            characteristic_length_of_gene_in_nt=read_number(table, "characteristic_length_of_gene_in_nt", where_from; positive=true),
            characteristic_length_of_protein_in_aa=read_number(table, "characteristic_length_of_protein_in_aa", where_from; positive=true));
    return build(modeltype, data);
end

"""
    build(MyGeneModel, data::NamedTuple) -> MyGeneModel

Build one gene model from validated parameter values and derived kinetics.

### Arguments
- `data` contains `name`, `gene_concentration` (nM),
  `length_of_gene_in_nt` (nt), `length_of_protein_in_aa` (aa), `leak_dG`
  (kJ/mol), `leak_weight` (dimensionless), `mrna_decay` (1/h),
  `protein_decay` (1/h), and the four derived values `Vmax_X` (nM/h),
  `tau_X`, `Vmax_L` (nM/h), and `tau_L`.

### Returns
A new gene model with every field set. The caller checks parameter ranges
and computes the derived values with `kinetics` and `weight` before calling
this builder. Missing or incompatible fields raise a Julia error.
"""
function build(modeltype::Type{MyGeneModel}, data::NamedTuple)::MyGeneModel
    model = modeltype();
    # Store the gene label and the values read from the parameter file -
    model.name = data.name;
    model.gene_concentration = data.gene_concentration;
    model.length_of_gene_in_nt = data.length_of_gene_in_nt;
    model.length_of_protein_in_aa = data.length_of_protein_in_aa;
    # The leak state transcribes the gene with no regulator bound -
    model.leak_dG = data.leak_dG;
    model.leak_weight = data.leak_weight;
    # Keep first-order degradation separate from the production terms -
    model.mrna_decay = data.mrna_decay;
    model.protein_decay = data.protein_decay;
    # The derived kinetics come from the shared reaction values and the two lengths -
    model.Vmax_X = data.Vmax_X;
    model.tau_X = data.tau_X;
    model.Vmax_L = data.Vmax_L;
    model.tau_L = data.tau_L;
    return model;
end

"""
    build(MyRegulatoryEdgeModel, data::NamedTuple) -> MyRegulatoryEdgeModel

Build one edge between two genes.

### Arguments
- `data` contains `source` and `target` as one-based gene indices, `effect`
  as `"activates"` or `"represses"`, `K` in nM, the dimensionless binding
  order `n`, `dG` in kJ/mol, and the dimensionless `weight` derived from it.

### Returns
A new edge model. The caller resolves the names to indices, validates
the effect and numerical parameters, and computes `weight` with `weight`.
Missing or incompatible fields raise a Julia error.
"""
function build(modeltype::Type{MyRegulatoryEdgeModel}, data::NamedTuple)::MyRegulatoryEdgeModel
    model = modeltype();
    # Attach the resolved endpoints rather than looking up names during a simulation -
    model.source = data.source;
    model.target = data.target;
    model.effect = data.effect;
    # Store the parameters of the promoter state this edge becomes -
    model.K = data.K;
    model.n = data.n;
    model.dG = data.dG;
    model.weight = data.weight;
    return model;
end

"""
    build(MyCellFreeCircuitModel, data::NamedTuple) -> MyCellFreeCircuitModel

Assemble the intermediate representation used by the code generator.

### Arguments
- `data.genes` lists gene models in declaration order.
- `data.edges` lists validated edges whose indices refer to `data.genes`.
- `data.reporter` is the one-based index of the reporter gene.
- `data.translation_half_life` is the half-life of translation activity (h).
- `data.resources` holds the shared values of the cell-free reaction.

### Returns
A new circuit model. The model shares the supplied gene and edge arrays.
The caller supplies a consistent index, wiring, and half-life.
"""
function build(modeltype::Type{MyCellFreeCircuitModel}, data::NamedTuple)::MyCellFreeCircuitModel
    model = modeltype();
    # Attach the state order and the edges that use it -
    model.genes = data.genes;
    model.edges = data.edges;
    model.reporter = data.reporter;
    model.translation_half_life = data.translation_half_life;
    model.resources = data.resources;
    return model;
end

"""
    build(MyReporterTrajectoryModel, data::NamedTuple) -> MyReporterTrajectoryModel

Package one simulated reporter trajectory.

### Arguments
- `data.time` contains sample times (h).
- `data.reporter` contains reporter concentrations (nM) in the same order.

### Returns
A new trajectory model that shares the two supplied vectors. The caller
supplies vectors of the same length.
"""
function build(modeltype::Type{MyReporterTrajectoryModel}, data::NamedTuple)::MyReporterTrajectoryModel
    model = modeltype();
    # Take the times and concentrations from the same sampled solution -
    model.time = data.time;
    model.reporter = data.reporter;
    return model;
end

"""
    build(MySimulationModel, path::AbstractString, labels::AbstractVector{String}) -> MySimulationModel

Read the solver settings and put the initial concentrations in state order.

### Arguments
- `path` identifies a TOML file with `duration` and `step` in hours and an
  optional `[initial]` table keyed by state label.
- `labels` gives the order expected by the generated balance equations.

### Returns
A new simulation model. Concentrations are in nM, and unlisted states start
at zero. The input file and labels are read only.

### Errors
Throw `ArgumentError` for unknown state names, an invalid initial table,
negative or nonfinite concentrations, or missing or invalid time settings.
Invalid TOML syntax raises a TOML parser error.
"""
function build(
    modeltype::Type{MySimulationModel},
    path::AbstractString,
    labels::AbstractVector{String},
)::MySimulationModel
    # Read the run file and check its labels against the generated state labels -
    settings = TOML.parsefile(path);
    levels = get(settings, "initial", Dict{String,Float64}());
    if !(levels isa AbstractDict)
        throw(ArgumentError("[initial] must be a table"));
    end
    for name in keys(levels)
        if !(name in labels)
            throw(ArgumentError("Unknown initial state $name"));
        end
    end

    # Follow the state labels, since the order of keys in the TOML table is irrelevant -
    initial = Float64[];
    for name in labels
        if haskey(levels, name)
            push!(initial, read_number(levels, name, "initial state"));
        else
            push!(initial, 0.0);
        end
    end

    model = modeltype();
    model.initial = initial;
    model.duration = read_number(settings, "duration", "run file"; positive=true);
    model.step = read_number(settings, "step", "run file"; positive=true);
    return model;
end

"""
    build(MySimulationModel, data::NamedTuple) -> MySimulationModel

Build solver settings from values already in memory.

### Arguments
- `data.initial` is the vector of initial concentrations (nM) in state order.
- `data.duration` and `data.step` specify the simulation duration and step (h).

### Returns
A new simulation model that shares the initial vector. The solver checks
that the duration is a positive whole number of steps.
"""
function build(modeltype::Type{MySimulationModel}, data::NamedTuple)::MySimulationModel
    model = modeltype();
    # Attach the in-memory settings in the same units as the file-based builder -
    model.initial = data.initial;
    model.duration = data.duration;
    model.step = data.step;
    return model;
end

"""
    build(MyTsit5Algorithm, data::NamedTuple) -> MyTsit5Algorithm

Build the fixed-step Tsit5 method from `data.step` (h).

### Errors
Throw `ArgumentError` naming `step` unless the step is finite and positive.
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

Build a circuit problem from the circuit model, the state labels, the reporter
row, the initial state (nM), the duration (h), and the three functions of the
state-space form.

### Errors
Throw `ArgumentError` when the initial state does not have one entry per label.
"""
function build(modeltype::Type{MyCircuitProblemModel}, data::NamedTuple)::MyCircuitProblemModel
    if length(data.initial) != length(data.labels)
        throw(ArgumentError("the initial state needs one entry per state label"));
    end
    model = modeltype();
    model.circuit = data.circuit;
    model.labels = data.labels;
    model.reporter = data.reporter;
    model.initial = data.initial;
    model.duration = data.duration;
    model.controls! = data.controls!;
    model.statematrix! = data.statematrix!;
    model.inputmatrix = data.inputmatrix;
    return model;
end

"""
    build(MyEstimationProblemModel, data::NamedTuple) -> MyEstimationProblemModel

Build a parameter-fitting problem. `start`, `lower`, and `upper` are in search
coordinates `[dG, log10(K)]`.

### Errors
Throw `ArgumentError` when a lower bound is not below its upper bound (the
message contains `bound`), when the start lies outside the bounds (`start`),
when the times and measurements differ in length, or when a measurement time
is not a whole number of steps (the message contains the time).
"""
function build(modeltype::Type{MyEstimationProblemModel}, data::NamedTuple)::MyEstimationProblemModel
    # The bounds must enclose a region, and the start must lie inside it -
    for i in eachindex(data.lower)
        if !(data.lower[i] < data.upper[i])
            throw(ArgumentError("lower bound $(data.lower[i]) is not below upper bound $(data.upper[i])"));
        end
        if data.start[i] < data.lower[i] || data.start[i] > data.upper[i]
            throw(ArgumentError("start $(data.start) lies outside the bounds"));
        end
    end
    if length(data.times) != length(data.measurements)
        throw(ArgumentError("the measurements need one value per measurement time"));
    end
    # Each measurement must fall on a simulation sample -
    for t in data.times
        steps = t / data.step;
        if !isapprox(steps, round(steps); atol=1e-9)
            throw(ArgumentError("measurement time $t h is not a whole number of $(data.step) h steps"));
        end
    end
    model = modeltype();
    model.problem = data.problem;
    model.edge = data.edge;
    model.times = data.times;
    model.measurements = data.measurements;
    model.start = data.start;
    model.lower = data.lower;
    model.upper = data.upper;
    model.step = data.step;
    model.objective = data.objective;
    return model;
end
