# The ideal gas constant in kJ/mol/K, for the Boltzmann weight of a promoter state -
const GAS_CONSTANT = 8.314462618e-3;

"""
    required(table::AbstractDict, key::AbstractString, location::AbstractString)

Read one required field from a parsed TOML table.

### Arguments
- `table` is the parsed record. `key` is the exact field name.
- `location` describes the record for an error message.

### Returns
The stored value, with its original type. Callers check or convert the value.

### Errors
Throw `ArgumentError` if the field is absent.
"""
function required(table::AbstractDict, key::AbstractString, location::AbstractString)
    # Name the record and the field so the user can find the missing entry -
    if !haskey(table, key)
        throw(ArgumentError("$location needs field $key"));
    end
    return table[key];
end

"""
    read_name(value, location::AbstractString) -> String

Validate a gene name from a raw TOML value. Names begin with an ASCII letter
and can continue with letters, digits, and underscores.

### Arguments
- `value` is the raw value, which can have any type before validation.
- `location` identifies the field or statement for an error message.

### Returns and errors
Return the name as a `String` with its original capitalization. Throw
`ArgumentError` for a nonstring value or a name that violates the format.
"""
function read_name(value::Any, location::AbstractString)::String
    # A name must be text before we can check its characters -
    if !(value isa AbstractString)
        throw(ArgumentError("$location needs a name beginning with a letter"));
    end
    # Check every character, so that no punctuation reaches the generated code -
    valid = !isempty(value);
    if valid
        valid = isascii(first(value)) && isletter(first(value));
    end
    for c in value
        if !(isascii(c) && (isletter(c) || isdigit(c) || c == '_'))
            valid = false;
        end
    end
    if !valid
        throw(ArgumentError("$location needs a name beginning with a letter"));
    end
    return String(value);
end

"""
    read_number(table, key, location; lower=0.0, upper=Inf, positive=false) -> Float64

Read and validate a numerical parameter.

### Arguments
- `table` is a parsed TOML record and `key` is its numerical field.
- `location` identifies the record for an error message.
- `lower` and `upper` are inclusive bounds. Set `positive=true` to also require
  a value strictly greater than zero.

### Returns and errors
Return the finite parameter as a `Float64` in its input units. Throw
`ArgumentError` for missing fields, booleans, nonnumeric or nonfinite
values, or values outside the allowed range.
"""
function read_number(
    table::AbstractDict,
    key::AbstractString,
    location::AbstractString;
    lower::Real=0.0,
    upper::Real=Inf,
    positive::Bool=false,
)::Float64
    value = required(table, key, location);

    # Julia treats true and false as numbers, so reject them before the numerical checks -
    valid = true;
    if !(value isa Real) || value isa Bool
        valid = false;
    elseif !isfinite(value)
        valid = false;
    elseif value < lower || value > upper
        valid = false;
    elseif positive && value <= 0
        valid = false;
    end

    if !valid
        throw(ArgumentError("$location has an invalid $key"));
    end
    return Float64(value);
end

"""
    edge_key(row::AbstractDict, location::AbstractString) -> NTuple{3,String}

Read the three fields that identify an edge.

### Arguments
- `row` is a TOML edge record from a circuit file or a parameter file.
- `location` describes the record for an error message.

### Returns and errors
Return the source gene name, target gene name, and effect in that order.
Throw `ArgumentError` if a field is missing, a name is invalid, or the effect
is not `"activates"` or `"represses"`. The caller resolves gene indices.
"""
function edge_key(row::AbstractDict, location::AbstractString)::NTuple{3,String}
    # Build the same key for circuit edges and parameter records -
    source = read_name(required(row, "source", location), "$location source");
    target = read_name(required(row, "target", location), "$location target");
    effect = required(row, "effect", location);
    if effect != "activates" && effect != "represses"
        throw(ArgumentError("$location effect must be activates or represses"));
    end
    return (source, target, String(effect));
end

"""
    weight(dG::Float64, temperature::Float64) -> Float64

Compute the Boltzmann weight of one promoter state.

### Arguments
- `dG` is the Gibbs energy of the state relative to the empty promoter
  (kJ/mol). A negative value makes the state more likely than the empty
  promoter.
- `temperature` is the absolute temperature of the reaction (K).

### Returns
The dimensionless weight `exp(-dG / RT)`, where `R` is `GAS_CONSTANT`. The
empty promoter is the reference state and has weight one, which is the value
this method returns for a Gibbs energy of zero.
"""
function weight(dG::Float64, temperature::Float64)::Float64
    return exp(-dG / (GAS_CONSTANT * temperature));
end

"""
    control(proteins::AbstractVector{Float64}, states::Tuple) -> Float64

Compute the control variable of a gene, the probability that its promoter is
in a state that transcribes.

### Arguments
- `proteins` contains the protein concentrations (nM) in gene order.
- `states` is a tuple with one tuple per listed promoter state, in the form
  `(W, active, bound)`. `W` is the Boltzmann weight of the state, `active` is
  `true` when RNA polymerase transcribes the gene in that state, and `bound`
  is a tuple with one `(source, K, n)` tuple per regulator bound in that
  state. `source` is the gene index of the regulator, `K` is its half-binding
  level (nM), and `n` is its binding order. Pass `()` for a state with no
  regulator bound, and `()` for a gene with no listed states.

### Returns
A dimensionless probability from zero to one for validated inputs. The empty
promoter is the reference state: it is never active and contributes a weight
of one to the denominator. The weight of a listed state is `W` times the
bound fraction of each regulator bound in it. This method reads the inputs
and leaves the state vector unchanged.
"""
function control(proteins::AbstractVector{Float64}, states::Tuple)::Float64
    active_weight = 0.0; # the sum over the states that transcribe
    total_weight = 1.0;  # the empty promoter is the reference state
    for state in states
        # Start from the weight of the state with no regulator bound -
        state_weight = state[1];
        for regulator in state[3]
            # Keep the concentration nonnegative so a small negative value from a
            # solver stage cannot raise a negative number to a fractional power -
            level = max(0.0, proteins[regulator[1]]);
            bound = level^regulator[3];
            # The bound fraction of this regulator scales the weight of the state -
            state_weight = state_weight * bound / (regulator[2]^regulator[3] + bound);
        end
        # Every listed state competes for the promoter, so all of them count here -
        total_weight = total_weight + state_weight;
        # Only the states that transcribe count toward the control variable -
        if state[2]
            active_weight = active_weight + state_weight;
        end
    end
    return active_weight / total_weight;
end

"""
    kinetics(resources::MyCellFreeResourceModel, length_of_gene_in_nt::Float64, length_of_protein_in_aa::Float64) -> NamedTuple

Compute the kinetic limits and time constants of one gene.

### Arguments
- `resources` holds the shared values of the cell-free reaction.
- `length_of_gene_in_nt` is the length of the gene (nt).
- `length_of_protein_in_aa` is the length of its protein (aa).

### Returns
A named tuple with `Vmax_X` and `Vmax_L` in nM/h and the dimensionless time
constants `tau_X` and `tau_L`. A maximum rate is the pool concentration times
the elongation rate divided by the characteristic length, with the elongation
rate converted from per second to per hour. Translation also carries the
polysome number, because each transcript holds several ribosomes. The length
factor, the characteristic length divided by the actual length, then corrects
the maximum rate, so a longer gene has a smaller maximum transcription rate and
a longer protein has a smaller maximum translation rate. A time constant is the
elongation rate divided by the characteristic length, times the initiation
time constant, so every gene has the same two time constants.
"""
function kinetics(
    resources::MyCellFreeResourceModel,
    length_of_gene_in_nt::Float64,
    length_of_protein_in_aa::Float64,
)::NamedTuple
    # Convert both elongation rates from per second to per hour -
    elongation_X = 3600.0 * resources.transcription_elongation_rate;
    elongation_L = 3600.0 * resources.translation_elongation_rate;
    # The characteristic lengths of a gene and a protein -
    gene_length_star = resources.characteristic_length_of_gene_in_nt;
    protein_length_star = resources.characteristic_length_of_protein_in_aa;
    # The whole polymerase pool reading a gene of the characteristic length sets the transcription limit -
    V_X = resources.rnap_concentration * elongation_X / gene_length_star;
    # The ribosome pool and the polysome number set the translation limit at the characteristic length -
    V_L = resources.average_polysome_number * resources.ribosome_concentration *
          elongation_L / protein_length_star;
    # The length factors correct each maximum rate for the actual lengths -
    Vmax_X = V_X * (gene_length_star / length_of_gene_in_nt);
    Vmax_L = V_L * (protein_length_star / length_of_protein_in_aa);
    # Each time constant compares the time to start with the time to read the characteristic length -
    tau_X = (resources.transcription_elongation_rate / gene_length_star) *
            resources.transcription_initiation_time_constant;
    tau_L = (resources.translation_elongation_rate / protein_length_star) *
            resources.translation_initiation_time_constant;
    return (Vmax_X=Vmax_X, tau_X=tau_X, Vmax_L=Vmax_L, tau_L=tau_L);
end

"""
    txlimit(circuit::MyCellFreeCircuitModel, gene::Int) -> Float64

Compute the transcription limit of one gene, its transcription rate with its
promoter always active.

### Arguments
- `circuit` holds the gene models and the shared reaction values.
- `gene` is the one-based index of the gene.

### Returns
The transcription limit in nM/h. The denominator carries the gene's own
saturation and a competition term with one contribution per other gene, which
describes how the other genes draw on the same polymerase pool. The value does
not depend on the state, because the gene concentrations do not change. A
one-gene circuit has no competition and leaves that term at zero.
"""
function txlimit(circuit::MyCellFreeCircuitModel, gene::Int)::Float64
    saturation = circuit.resources.transcription_saturation_constant;
    target = circuit.genes[gene];
    # Add one contribution per other gene competing for the polymerase pool -
    competition = 0.0;
    for index in eachindex(circuit.genes)
        if index != gene
            other = circuit.genes[index];
            competition = competition +
                          (saturation * target.tau_X) / (saturation * other.tau_X) *
                          (1.0 + other.tau_X) * other.gene_concentration;
        end
    end
    return target.Vmax_X * target.gene_concentration /
           (target.tau_X * saturation + (1.0 + target.tau_X) * target.gene_concentration +
            competition);
end

"""
    tlconstants(circuit::MyCellFreeCircuitModel, gene::Int) -> NamedTuple

Compute the constants of one gene's translation rate.

### Arguments
- `circuit` holds the gene models and the shared reaction values.
- `gene` is the one-based index of the gene.

### Returns
A named tuple with `numerator` in nM/h, `offset` in nM, and `coefficients`,
one dimensionless entry per gene. The translation rate is `numerator` times
the gene's own mRNA concentration, divided by `offset` plus each entry of
`coefficients` times the matching mRNA concentration. The entry for this gene
carries its own saturation, and every other entry describes how that gene's
mRNA draws on the same ribosome pool. The three parts do not depend on the
state, so the state enters the translation rate only through the mRNA
concentrations.
"""
function tlconstants(circuit::MyCellFreeCircuitModel, gene::Int)::NamedTuple
    saturation = circuit.resources.translation_saturation_constant;
    target = circuit.genes[gene];
    # One coefficient per gene, in the mRNA order of the state vector -
    coefficients = zeros(Float64, length(circuit.genes));
    for index in eachindex(circuit.genes)
        other = circuit.genes[index];
        if index == gene
            # The gene's own mRNA saturates its translation -
            coefficients[index] = 1.0 + target.tau_L;
        else
            # Every other mRNA competes for the ribosome pool -
            coefficients[index] = (saturation * target.tau_L) / (saturation * other.tau_L) *
                                  (1.0 + other.tau_L);
        end
    end
    return (numerator=target.Vmax_L, offset=target.tau_L * saturation,
            coefficients=coefficients);
end

"""
    setedge!(circuit::MyCellFreeCircuitModel, edge::Int, x::AbstractVector{Float64}) -> Nothing

Set the Gibbs energy and half-binding level of one edge from a point in search
coordinates.

### Arguments
- `circuit` is changed in place.
- `edge` is the position of the edge in `circuit.edges`.
- `x` is `[dG, log10(K)]`, with `dG` in kJ/mol and `K` in nM.

### Effects
Set the edge's `dG` to `x[1]`, its `K` to `10^x[2]`, and its weight to the
Boltzmann weight of the new Gibbs energy. Return `nothing`.
"""
function setedge!(circuit::MyCellFreeCircuitModel, edge::Int, x::AbstractVector{Float64})::Nothing
    target = circuit.edges[edge];
    target.dG = x[1];
    target.K = 10.0^x[2];
    # The weight follows the Gibbs energy, so update both together -
    target.weight = weight(target.dG, circuit.resources.temperature);
    return nothing;
end

# The parse table of the CHEME 5800 text front end, next to the other input files -
const GRAMMAR = joinpath(@__DIR__, "..", "data", "grammar.toml");

"""
    read_grammar(path::AbstractString=GRAMMAR) -> Tuple{String,Dict{Tuple{String,String},Vector{String}}}

Read the parse table of the text front end.

### Arguments
- `path` points to a TOML file with a `start` symbol and one `[[productions]]`
  table per production. The default is `data/grammar.toml`.

### Returns
The start symbol, and a dictionary from each `(symbol, lookahead kind)` pair
to the symbols that replace `symbol` when the next token has that kind.

### Errors
Throw `ArgumentError` when two productions share a symbol and a lookahead
kind, because then one token of lookahead could not decide the step.
"""
function read_grammar(path::AbstractString=GRAMMAR)::Tuple{String,Dict{Tuple{String,String},Vector{String}}}
    data = TOML.parsefile(path);
    table = Dict{Tuple{String,String},Vector{String}}();
    for row in data["productions"]
        key = (String(row["symbol"]), String(row["lookahead"]));
        if haskey(table, key)
            throw(ArgumentError("two productions for $(key[1]) on $(key[2])"));
        end
        table[key] = String.(row["expand"]);
    end
    return (String(data["start"]), table);
end
