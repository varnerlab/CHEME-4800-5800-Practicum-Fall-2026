# ----------------------------------------------------------------------------
# Constants
# ----------------------------------------------------------------------------

# R converts temperature in kelvin to thermal energy per mole in the promoter weight.
const GAS_CONSTANT = 8.314462618e-3;
const GRAMMAR = joinpath(@__DIR__, "..", "data", "grammar.toml"); # grammar shipped beside the circuit inputs

# ----------------------------------------------------------------------------
# Public methods
# ----------------------------------------------------------------------------

"""
    required(table::AbstractDict, key::AbstractString, location::AbstractString) -> Any

Look up a required field in a TOML record. For example, the builder requests
`"K"` from an edge parameter table before checking its numerical value.
Return the stored value in its original type. A missing key raises an
`ArgumentError` that names both the field and the record.
"""
function required(table::AbstractDict, key::AbstractString, location::AbstractString)::Any

    # Name the TOML record and field if a required key is missing -
    if !haskey(table, key)
        throw(ArgumentError("$location needs field $key"));
    end

    return table[key];
end

"""
    read_name(value::Any, location::AbstractString) -> String

Read a gene or protein name from a TOML field. The first character must be
an ASCII letter. Each subsequent character can be an ASCII letter, digit,
or underscore. For example, `G_2` is valid. Return the original spelling as
a string, or raise an `ArgumentError` identifying the field in `location`.
"""
function read_name(value::Any, location::AbstractString)::String

    # A name must be text before we can check its characters -
    if !(value isa AbstractString)
        throw(ArgumentError("$location needs a name beginning with a letter"));
    end

    # An empty name fails before there is a first character to inspect -
    valid = !isempty(value);

    # Require the first character to be an ASCII letter -
    if valid
        valid = isascii(first(value)) && isletter(first(value)); # digits and underscores are allowed only after the first letter
    end

    # Scan the whole name for characters the circuit grammar allows -
    for c ∈ value

        # Reject a character unless it is an ASCII letter, digit, or underscore -
        if !(isascii(c) && (isletter(c) || isdigit(c) || c == '_')) # isletter alone would also accept letters such as β
            valid = false;
        end
    end

    # Report which input field supplied the invalid name -
    if !valid
        throw(ArgumentError("$location needs a name beginning with a letter"));
    end

    # Keep the original capitalization when the builder looks up this name -
    return String(value);
end

"""
    read_number(table::AbstractDict, key::AbstractString, location::AbstractString;
                lower::Real=0.0, upper::Real=Inf, positive::Bool=false) -> Float64

Read a finite number from the field `key` and return it in its original units
as a `Float64`. The endpoints `lower` and `upper` are inclusive. The
`positive=true` option also requires a value greater than zero. For example, binding concentration K
must be positive, while a Gibbs energy can be negative (`lower=-Inf`).
A missing field, a boolean, or a value outside the allowed range raises an
`ArgumentError` naming the record and field.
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

    # A value must pass every numerical check before the builder can use it -
    valid = true;

    # Require a real number from the TOML record -
    if !(value isa Real) || value isa Bool # Julia's Bool is a subtype of Real
        valid = false;

    # Reject infinity and NaN before checking the bounds -
    elseif !isfinite(value)
        valid = false;

    # Reject values below the lower bound or above the upper bound -
    elseif value < lower || value > upper
        valid = false;

    # For a strictly positive parameter, also exclude zero and negative values -
    elseif positive && value <= 0
        valid = false;
    end

    # Identify the rejected parameter and its TOML record -
    if !valid
        throw(ArgumentError("$location has an invalid $key"));
    end

    return Float64(value);
end

"""
    edge_key(row::AbstractDict, location::AbstractString) -> NTuple{3,String}

Read the source gene, target gene, and effect from a circuit or parameter
record. The return type `NTuple{3,String}` means an ordered tuple of exactly
three strings. In Julia's `NTuple{N,T}` notation, `N` is the number of entries
and `T` is the type of each entry. See the [Julia documentation for NTuple](https://docs.julialang.org/en/v1/base/base/#Core.NTuple).

For the edge where protein B represses gene A, the function returns
`("B", "A", "represses")` in `(source, target, effect)` order. The builder
uses that tuple as a dictionary key to find the edge's Gibbs energy,
half-binding concentration, and Hill exponent.

A missing field, invalid gene name, or unrecognized effect raises an
`ArgumentError` with the record's location.
"""
function edge_key(row::AbstractDict, location::AbstractString)::NTuple{3,String}

    # Read the three TOML fields that identify an edge. The inner required call reports a missing field.
    # The outer read_name call checks the spelling and identifies the field if the gene name is invalid.
    source = read_name(required(row, "source", location), "$location source"); # gene that produces the regulator protein (B in "B represses A")
    target = read_name(required(row, "target", location), "$location target"); # gene whose promoter that protein regulates (A)
    effect = required(row, "effect", location); # regulatory verb ("represses" here), checked below

    # Use the same two regulatory verbs as the circuit grammar -
    if effect != "activates" && effect != "represses"
        throw(ArgumentError("$location effect must be activates or represses"));
    end

    return (source, target, String(effect));
end

"""
    weight(dG::Float64, temperature::Float64) -> Float64

Return the dimensionless Boltzmann weight of a promoter state relative to
the empty promoter. The expression is `exp(-dG / (R * temperature))`, where
`dG` is the relative Gibbs energy (kJ/mol), `temperature` is in kelvin, and
`R` is the gas constant (kJ/mol/K). At zero relative energy the weight is one.
A negative relative energy gives a weight greater than one.
"""
function weight(dG::Float64, temperature::Float64)::Float64
    return exp(-dG / (GAS_CONSTANT * temperature));
end

"""
    control(proteins::AbstractVector{Float64}, states::Tuple) -> Float64

Calculate the probability that the target promoter is in a state that
transcribes. The generated `controls!(...)` function calls this once per gene.
Each entry in `proteins` is a protein concentration (nM) in gene order.

    promoter activity = sum of active state weights / sum of all state weights
    bound fraction    = p^n / (K^n + p^n)

The **numerator** includes the weights of states flagged as active. The
**denominator** includes every listed state plus the empty, inactive promoter
with weight one. Each listed state supplies `(W, active, regulators)`. Its
weight is the Boltzmann weight `W` times the bound fraction for each bound
regulator. An empty regulator tuple leaves the weight equal to `W`.

Each regulator supplies `(source, K, n)`. The protein concentration `p` comes
from `proteins[source]`, the half-binding level `K` is in nM, and the Hill
exponent `n` is dimensionless. At `p = K` the bound fraction is one half.
For gene A in the worked example, the leak state counts in both sums. The
state with repressor B bound adds weight only to the denominator. Increasing B
therefore lowers A's promoter activity. With no listed states the activity is zero.
"""
function control(proteins::AbstractVector{Float64}, states::Tuple)::Float64

    # Start the promoter sums with an inactive, empty state of weight one -
    active_weight = 0.0; # the sum over the states that transcribe
    total_weight = 1.0;  # the empty promoter is the reference state

    # Accumulate the active and total weights one promoter state at a time -
    for state ∈ states
        state_weight, active, regulators = state; # intrinsic weight, transcription flag, required bindings

        # Scale this state's weight by the bound fraction of each regulator it requires -
        for regulator ∈ regulators
            source, K, n = regulator; # index into the protein block, half-binding level (nM), Hill exponent

            # Keep the concentration nonnegative so a small negative value from a
            # solver stage cannot raise a negative number to a fractional power -
            level = max(0.0, proteins[source]); # regulator concentration (nM) in the protein vector, indexed by source gene
            bound = level^n;

            # The bound fraction of this regulator scales the weight of the state -
            state_weight = state_weight * bound / (K^n + bound);
        end

        # Every listed state competes for the promoter, so all of them count here -
        total_weight = total_weight + state_weight;

        # Only the states that transcribe count toward the control variable -
        if active
            active_weight = active_weight + state_weight;
        end
    end

    return active_weight / total_weight;
end

"""
    kinetics(resources::MyCellFreeResourceModel, length_of_gene_in_nt::Float64,
             length_of_protein_in_aa::Float64) -> NamedTuple

Compute the production-rate limits and the initiation-to-elongation time
ratios that the builder stores on one gene. For transcription (X) and
translation (L), the length-corrected limits are

    Vmax_X = polymerase concentration * (3600 * e_X) / gene length
    Vmax_L = ribosome concentration * polysome number * (3600 * e_L) / protein length

The elongation speeds `e_X` and `e_L` are in nucleotides/s and amino acids/s,
respectively. Dividing each speed by the corresponding length gives completed
molecules per machine per second. Multiplying by 3600 gives the hourly rate.
Scaling by the machine concentrations (nM) gives both limits in nM/h. The
polysome number is the mean number of ribosomes per translating mRNA.

For each process, `tau` equals initiation time (s) divided by the time to
elongate the characteristic length (s). The characteristic lengths and
initiation times come from the shared reaction, so the two ratios are
dimensionless and do not vary with the individual gene or protein length.
"""
function kinetics(
    resources::MyCellFreeResourceModel,
    length_of_gene_in_nt::Float64,
    length_of_protein_in_aa::Float64,
)::NamedTuple

    # Convert both elongation rates from per second to per hour -
    elongation_X = 3600.0 * resources.transcription_elongation_rate;
    elongation_L = 3600.0 * resources.translation_elongation_rate;

    # Use the reference lengths from the shared reaction to calculate the two initiation-time ratios -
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

    return (
        Vmax_X=Vmax_X, # maximum transcription rate for this gene length (nM/h)
        tau_X=tau_X, # transcription initiation time / reference elongation time
        Vmax_L=Vmax_L, # maximum translation rate for this protein length (nM/h)
        tau_L=tau_L # translation initiation time / reference elongation time
    );
end

"""
    txlimit(circuit::MyCellFreeCircuitModel, gene::Int) -> Float64

Return the fully active transcription rate (nM/h) of gene `j = gene`. The
input matrix in `Standard.jl` stores this rate in `B[j, j]`. Multiplying it
by promoter activity gives the actual rate of mRNA production.

    numerator   = Vmax_X[j] * G[j]
    denominator = tau[j] * K_X + (1 + tau[j]) * G[j] + competition
    rate        = numerator / denominator

The **numerator** uses the gene's kinetic limit `Vmax_X[j]` (nM/h) and DNA
concentration `G[j]` (nM). In the **denominator**, `K_X` is the shared DNA
saturation constant (nM), and `tau[j]` is the dimensionless time ratio from
`kinetics(...)`. The first term is fixed. The second accounts for this DNA
template. Each other template `i` competes for polymerase and contributes
`(tau[j] / tau[i]) * (1 + tau[i]) * G[i]` to `competition` (nM).
With one gene the sum is zero. For the default A/B/G circuit the result for G
is about 1103.18 nM/h before multiplication by G's promoter activity.

The kinetic limits follow [Adhikari et al. (2020)](https://doi.org/10.3389/fbioe.2020.539081).
"""
function txlimit(circuit::MyCellFreeCircuitModel, gene::Int)::Float64

    # The genes vector holds one MyGeneModel per declared gene, in file order (A, B, G in the example).
    # Select the target template and the DNA saturation constant shared by every template -
    saturation = circuit.resources.transcription_saturation_constant;
    target::MyGeneModel = circuit.genes[gene]; # gene is the position of the template whose transcription rate we want

    # A single-template circuit begins with zero competition -
    competition = 0.0;

    # Visit each DNA template that could compete for RNA polymerase -
    for index ∈ eachindex(circuit.genes)

        # Add only other templates here because the target has its own denominator term -
        if index != gene
            competing_gene::MyGeneModel = circuit.genes[index]; # gene model at position index whose DNA competes for the shared polymerase
            competition = competition +
                          (saturation * target.tau_X) / (saturation * competing_gene.tau_X) *
                          (1.0 + competing_gene.tau_X) * competing_gene.gene_concentration;
        end
    end

    # Combine target DNA and polymerase competition into the fully active transcription rate -
    numerator = target.Vmax_X * target.gene_concentration; # maximum rate times available DNA (nM²/h)
    fixed_term = target.tau_X * saturation; # denominator at zero DNA (nM)
    own_dna = (1.0 + target.tau_X) * target.gene_concentration; # target template (nM)
    denominator = fixed_term + own_dna + competition;

    return numerator / denominator;
end

"""
    tlconstants(circuit::MyCellFreeCircuitModel, gene::Int) -> NamedTuple

Return the three pieces of the translation rate that are fixed for protein
`j = gene`. The solver in `Standard.jl` supplies the current mRNA levels and
the fraction of translation activity remaining at time `t`.

    full numerator   = w * constants.numerator * m[j]
    mRNA terms       = sum(constants.coefficients[i] * m[i] for i ∈ eachindex(m))
    full denominator = constants.offset + mRNA terms
    translation rate = full numerator / full denominator

Here `m` holds the mRNA concentrations in gene order (nM). The fraction of
translation activity remaining is `w = 0.5^(t / half_life)`, where `t` is
elapsed time and `half_life` is the translation activity half-life, both in hours. The field called `numerator` holds
**only the kinetic limit** `Vmax_L[j]` (nM/h). The full numerator includes
both `w` and the target gene's mRNA concentration.

The **fixed denominator term** is called `offset`. It equals `tau[j] * K_L`
(nM), where `K_L` is the shared mRNA saturation constant and `tau[j]` is the
dimensionless translation time ratio from `kinetics(...)`. This is what the
denominator equals when every mRNA concentration is zero.

The **mRNA terms** use one dimensionless coefficient per gene. At `i == j`,
the coefficient is `1 + tau[j]` for the target's own mRNA. At `i != j`, it
is `(tau[j] / tau[i]) * (1 + tau[i])` for another mRNA competing for the
same ribosomes. The denominator has units of nM and the rate has units of nM/h.
See the worked protein G calculation in the `statematrix!(...)` docstring in
`Standard.jl`. The kinetic model follows [Adhikari et al. (2020)](https://doi.org/10.3389/fbioe.2020.539081).
"""
function tlconstants(circuit::MyCellFreeCircuitModel, gene::Int)::NamedTuple

    # The genes vector holds one MyGeneModel per gene, in the same order as the mRNA concentrations.
    # Select the target gene and the mRNA saturation constant shared by all transcripts -
    saturation = circuit.resources.translation_saturation_constant;
    target::MyGeneModel = circuit.genes[gene]; # gene is the position of the gene whose mRNA is being translated

    # One coefficient per gene, in the mRNA order of the state vector -
    coefficients = zeros(Float64, length(circuit.genes));

    # Assign one denominator coefficient to each mRNA in state-vector order -
    for index ∈ eachindex(circuit.genes)

        # Use the target's own saturation coefficient for its mRNA -
        if index == gene
            coefficients[index] = 1.0 + target.tau_L;

        # Use the target-to-competitor time-ratio factor for every other mRNA -
        else
            competing_gene::MyGeneModel = circuit.genes[index]; # gene model at position index whose mRNA competes for the shared ribosomes
            coefficients[index] = (saturation * target.tau_L) / (saturation * competing_gene.tau_L) *
                                  (1.0 + competing_gene.tau_L);
        end
    end

    return (
        numerator=target.Vmax_L, # kinetic limit to multiply by activity and target mRNA (nM/h)
        offset=target.tau_L * saturation, # fixed term in the translation denominator (nM)
        coefficients=coefficients # one multiplier per mRNA in gene declaration order
    );
end

"""
    setedge!(circuit::MyCellFreeCircuitModel, edge::Int, x::AbstractVector{Float64}) -> Nothing

Apply a trial parameter pair to the edge at position `edge` in `circuit.edges`.
The first coordinate is the Gibbs energy (kJ/mol). The second is `log10(K)`,
so exponentiating recovers the half-binding concentration in nM. Recompute
the Boltzmann weight before the generated promoter function reads this edge.
The loss function in `Standard.jl` passes a copy of the circuit for each trial.
"""
function setedge!(circuit::MyCellFreeCircuitModel, edge::Int, x::AbstractVector{Float64})::Nothing

    # Apply the trial Gibbs energy and binding concentration to the selected edge -
    fitted_edge::MyRegulatoryEdgeModel = circuit.edges[edge]; # regulatory interaction at the position chosen for fitting in the circuit's edge vector
    fitted_edge.dG = x[1]; # first entry of the trial parameter pair, the bound state's Gibbs energy (kJ/mol)
    fitted_edge.K = 10.0^x[2]; # the second entry is log10(K), while the edge stores K in nM

    # The weight follows the Gibbs energy, so update both together -
    fitted_edge.weight = weight(fitted_edge.dG, circuit.resources.temperature);
    return nothing;
end

"""
    read_grammar(path::AbstractString=GRAMMAR) -> Tuple{String,Dict{Tuple{String,String},Vector{String}}}

Read the starting symbol and the parse table from `data/grammar.toml` or the
file at `path`. A key pairs the symbol on top of the parser's stack with the
kind of the next input token. The value lists the symbols expected in reading
order. For example, `("Statement", "GENE")` gives `GENE`, `NAME`, `GeneTail`.
Duplicate keys raise an `ArgumentError` because the parser needs one rule per key.
"""
function read_grammar(
    path::AbstractString=GRAMMAR,
)::Tuple{String,Dict{Tuple{String,String},Vector{String}}}

    # Read the grammar and prepare a lookup table for its productions -
    data = TOML.parsefile(path);
    table = Dict{Tuple{String,String},Vector{String}}();

    # Index each grammar rule by its expected symbol and the next token kind -
    for row ∈ data["productions"] # one TOML record per grammar rule
        key = (String(row["symbol"]), String(row["lookahead"]));

        # Reject a second rule for the same symbol and token kind -
        if haskey(table, key)
            throw(ArgumentError("two productions for $(key[1]) on $(key[2])"));
        end
        table[key] = String.(row["expand"]); # the rule's list of replacement symbols, in the order they appear in the sentence
    end

    return (String(data["start"]), table);
end
