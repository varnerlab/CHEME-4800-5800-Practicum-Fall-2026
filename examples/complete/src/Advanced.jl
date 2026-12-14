# ----------------------------------------------------------------------------
# Private methods
# ----------------------------------------------------------------------------

"""
    record_sort_key(record::Dict{String,String}) -> NTuple{3,String}

Give `normalize` a sort key for one edge. Edges with the same target are
grouped together in the TOML output, then ordered by source and effect.
"""
function record_sort_key(record::Dict{String,String})::NTuple{3,String}

    return (record["target"], record["source"], record["effect"])
end

"""
    token_kind(word::AbstractString) -> String

Classify a word for the parse table. For example, both `Gene` and `gene`
have kind `"GENE"`, and the identifier `r_2` has kind `"NAME"`.
"""
function token_kind(word::AbstractString)::String

    # Recognize reserved words regardless of how they were capitalized in the file -
    lower = lowercase(word);
    keywords = (
        "gene", "protein", "reporter", "activates", "represses",
        "is", "activated", "repressed", "by"
    );

    if lower ∈ keywords
        return uppercase(lower) # grammar.toml labels keyword tokens in uppercase
    end

    return "NAME"
end

"""
    is_name_character(c::Char) -> Bool

Return `true` if `c` is an ASCII letter, digit, or underscore. After the
first letter, `tokenize` uses this test to keep a name such as `r_2` together.
"""
function is_name_character(c::Char)::Bool

    return isascii(c) && (isletter(c) || isdigit(c) || c == '_')
end

"""
    statement_record(matched::Vector{MyToken}) -> Dict{String,String}

The `parsestatement(...)` function checks that the words and punctuation on
one line form a statement the circuit grammar allows. For example, a reporter
declaration requires the word `Reporter`, then a name, then a period.
Once the parser has accepted the period and checked that no tokens remain,
it passes the tokens to this helper in the vector `matched`, in reading order.

### Returns
A declaration records a gene or reporter name. An edge records which protein
regulates which gene and whether it activates or represses that gene. For
example, both `Protein B represses gene A.` and `Gene A is repressed by protein B.`
give source `B`, target `A`, and effect `"represses"`.
"""
function statement_record(matched::Vector{MyToken})::Dict{String,String}

    first_kind = matched[1].kind; # REPORTER, GENE, or PROTEIN

    # "Reporter G." selects the protein whose concentration we measure -
    if first_kind == "REPORTER"
        return Dict(
            "statement" => "reporter", # tells parsecircuit to select the reporter
            "name" => matched[2].text # gene whose protein is measured (G in "Reporter G.")
        )
    end

    # "Gene A." declares A. A period after the name distinguishes it from "Gene A is ..." -
    if first_kind == "GENE" && matched[3].kind == "PERIOD"
        return Dict(
            "statement" => "gene", # tells parsecircuit to add a gene to the declaration list
            "name" => matched[2].text # name of the declared gene (A in "Gene A.")
        )
    end

    # Both remaining forms describe an edge. Read the names in sentence order -
    if first_kind == "PROTEIN"
        # "Protein B represses gene A." puts the regulating protein first.
        source = matched[2].text; # B, the protein doing the regulating
        effect = lowercase(matched[3].kind); # ACTIVATES or REPRESSES becomes the TOML verb
        target = matched[5].text; # A, the gene being regulated

    else
        # "Gene A is repressed by protein B." puts the regulated gene first.
        target = matched[2].text; # A follows "Gene"
        source = matched[7].text; # B follows "protein"

        # Convert "is activated" or "is repressed" to the verb stored on the edge -
        if matched[4].kind == "ACTIVATED"
            effect = "activates";
        else
            effect = "represses"; # the only other verb allowed here is "repressed"
        end
    end

    return Dict(
        "statement" => "edge", # tells parsecircuit to add a regulatory edge
        "source" => source, # name of the gene that produces the regulator protein
        "target" => target, # name of the gene whose promoter the protein regulates
        "effect" => effect # whether the protein "activates" or "represses" transcription of the target
    )
end

# ----------------------------------------------------------------------------
# Public methods
# ----------------------------------------------------------------------------

"""
    tokenize(line::AbstractString, location::AbstractString) -> MyQueue{MyToken}

Split one statement into a queue of tokens, scanning it character by character.

### Arguments
- The input string `line` contains one statement with its comment already removed.
- The string `location` gives the file path and line number (`path:line`) for error messages.

### Returns
A queue of tokens in reading order. A word starts with an ASCII letter and
can continue with ASCII letters, digits, or underscores. Whitespace is skipped.
A period gets its own token even when it touches the preceding word.

### Example
Line 7 of the worked circuit describes how protein B regulates gene A. The
example driver loads the CHEME 5800 functions in `assignment`. To see what
the parser receives, remove one token at a time from the front of the queue
and print its original text followed by its kind.

```julia
line = "Gene A is repressed by protein B.";
tokens = assignment.tokenize(line, "data/circuit.txt:7");
while !isempty(tokens)
    token = popfirst!(tokens);
    println(token.text, " -> ", token.kind);
end
```

The loop prints eight tokens in the order they appeared on the line.

    Gene -> GENE
    A -> NAME
    is -> IS
    repressed -> REPRESSED
    by -> BY
    protein -> PROTEIN
    B -> NAME
    . -> PERIOD

Both A and B have kind `NAME`. Their original text tells them apart. The
period after B becomes a separate token even though there is no space before it.

### Errors
Throw `ArgumentError` starting with `location` for any other character.
"""
function tokenize(line::AbstractString, location::AbstractString)::MyQueue{MyToken}

    # initialize -
    tokens = MyQueue{MyToken}(); # tokens in the order the parser will read them
    characters = collect(line); # one character per position in the line
    character_count = length(characters); # how many characters do we have?
    position = 1; # next unread character

    # Walk the text line from left to right one character at a time, producing tokens for the parser. T
    while position <= character_count
        c = characters[position];

        if isspace(c)
            position = position + 1; # spaces and tabs produce no token

        elseif c == '.'
            token = MyToken(
                "PERIOD", # token kind the grammar expects at the end of a statement
                "." # character read from the input line
            );
            push!(tokens, token);
            position = position + 1;

        elseif isascii(c) && isletter(c)
            # Keep the first letter and advance to the first character outside this word -
            word_start = position;
            position = position + 1;
            while position <= character_count && is_name_character(characters[position])
                position = position + 1;
            end

            word_end = position - 1; # last character that belongs to the word
            word = String(characters[word_start:word_end]);
            kind = token_kind(word);
            token = MyToken(
                kind, # grammar label, e.g., NAME
                word # original spelling, so A and a remain distinct names
            );
            push!(tokens, token);

        else
            throw(ArgumentError("$location unexpected character '$c'"))
        end
    end

    return tokens
end

"""
    parsestatement(tokens::MyQueue{MyToken}, start::String, table::Dict{Tuple{String,String},Vector{String}}, location::AbstractString) -> Dict{String,String}

Parse one statement with a stack of expected symbols.

### Arguments
- The parser consumes the queue `tokens` returned by `tokenize(...)`. A successful parse empties the queue.
- The grammar provides `start`, the symbol for a complete statement, and `table`,
  the parse table. The parser uses the expected symbol and the next token kind
  to select a rule from `table`. The `read_grammar(...)` function in `src/Compute.jl`
  reads both arguments from `data/grammar.toml`.
- The string `location` gives the file path and line number (`path:line`) for error messages.

### Returns
A declaration stores its kind (`"gene"` or `"reporter"`) in the `"statement"`
field and the declared name in the `"name"` field.
Both `Gene A is repressed by protein B.` and
`Protein B represses gene A.` give the same record.

    Dict(
        "statement" => "edge",   # this sentence describes regulation
        "source" => "B",         # gene B produces the regulator protein
        "target" => "A",         # protein B acts on the promoter of gene A
        "effect" => "represses"  # protein B reduces transcription of gene A
    )

When the model computes transcription of gene A, this record tells it to
use the concentration of protein B as the repressor. The separate statement
`Reporter G.` identifies protein G as the concentration we follow over time.

### How the stack uses the queue
For the sentence beginning with `Gene A`, the parser starts with `Statement`
on the stack and `GENE` at the front of the queue. The rule at
`table[("Statement", "GENE")]` gives three symbols in reading order.

    Rule in reading order     GENE      NAME   GeneTail
    Push onto stack in order  GeneTail  NAME   GENE

Pushing in reverse puts `GENE` on top. Expanding a rule leaves the front
token in place. The parser expects a token of kind `GENE` followed by one of
kind `NAME`. The tokens for `Gene` and `A` have those kinds, so the parser
moves them from the queue into `matched`. With `GeneTail` now on top, a period
ends a declaration (`Gene A.`), while `IS` selects the passive edge rule.

### Errors
Throw `ArgumentError` starting with `location` when the next token does not
fit the grammar, when the statement ends early, or when tokens remain after
the statement.
"""
function parsestatement(
    tokens::MyQueue{MyToken},
    start::String,
    table::Dict{Tuple{String,String},Vector{String}},
    location::AbstractString,
)::Dict{String,String}

    # initialize -
    stack = MyStack{String}(); # grammar symbols still expected, with the next one on top
    matched = MyToken[]; # accepted tokens in the order they left the queue
    push!(stack, start); # begin with the start symbol from the grammar

    # Check or expand each symbol until the stack is empty -
    while !isempty(stack)
        expected = pop!(stack); # next symbol that the grammar requires
        if isempty(tokens)
            throw(ArgumentError("$location the statement ends before $expected"))
        end

        front = peek(tokens); # inspect the next token without removing it
        if expected == uppercase(expected)
            # An uppercase symbol is a required token kind. For example, A has kind NAME -
            if front.kind != expected
                throw(ArgumentError("$location expected $expected, found \"$(front.text)\""))
            end

            accepted = popfirst!(tokens);
            push!(matched, accepted); # keep its text for the statement record

        else
            # A symbol such as GeneTail needs a rule. PERIOD and IS select different rules -
            key = (expected, front.kind);
            if !haskey(table, key)
                throw(ArgumentError("$location unexpected \"$(front.text)\""))
            end

            # Push the rule backwards so the parser checks its first symbol next -
            expansion = table[key]; # symbols in reading order
            for rule_symbol ∈ reverse(expansion)
                push!(stack, rule_symbol);
            end
        end
    end

    # The grammar describes one whole statement, so every token must have been used -
    if !isempty(tokens)
        extra = peek(tokens);
        throw(ArgumentError("$location unexpected \"$(extra.text)\" after the end of the statement"))
    end

    # Convert the accepted tokens to a gene, reporter, or edge record -
    return statement_record(matched)
end

"""
    parsecircuit(path::AbstractString) -> Tuple{Vector{String},String,Vector{Dict{String,String}}}

Read a circuit description with one statement per line. The practicum supplies
this function to collect the records returned by `parsestatement` and check
the names used across statements. An edge can refer to a gene declared later
in the file.

### Arguments
- The file at `path` contains the circuit statements. The parser skips blank lines
  and ignores text from `#` to the end of a line. Gene names keep their capitalization.

### Returns
A tuple containing the gene names in declaration order, the reporter name,
and the edges in file order. Each edge has three fields, `"source"`,
`"target"`, and `"effect"`.

### Errors
An invalid statement, a repeated gene or reporter declaration, or an
undeclared name raises an `ArgumentError` beginning with `path:line`. A second
edge from the same source to the same target also raises an error, even if
the verb changes. A missing reporter is reported at line 1.
"""
function parsecircuit(
    path::AbstractString,
)::Tuple{Vector{String},String,Vector{Dict{String,String}}}

    # initialize -
    start, table = read_grammar(); # the same grammar applies to every line
    names = String[]; # declaration order sets the gene indices in the model
    declarations = Set{String}(); # look up a name when checking duplicates and references
    reporter = ""; # gene whose protein is measured
    reporter_line = 0; # zero until the first reporter declaration
    edges = Dict{String,String}[]; # one record per regulation statement, in file order
    edge_lines = Int[]; # edge_lines[k] is the file line that supplied edges[k]

    # Read declarations and edges, keeping the original line numbers for error messages -
    for (number, raw) ∈ enumerate(eachline(path))
        parts = split(raw, '#'; limit=2); # the first part is everything before the comment
        line = strip(first(parts));
        if isempty(line)
            continue
        end

        location = "$path:$number";
        tokens = tokenize(line, location);
        record = parsestatement(tokens, start, table, location);

        if record["statement"] == "gene"
            # Append each gene once so its position gives its index when the model is built -
            name = record["name"];
            if name ∈ declarations
                throw(ArgumentError("$location duplicate gene $name"))
            end

            push!(declarations, name);
            push!(names, name);

        elseif record["statement"] == "reporter"
            # Save the line so an undeclared reporter can be traced back to this statement -
            if reporter_line != 0
                throw(ArgumentError("$location duplicate reporter"))
            end

            reporter = record["name"];
            reporter_line = number;

        else
            # Keep the three fields the circuit builder uses to look up the edge parameters -
            edge = Dict(
                "source" => record["source"], # gene that produces the regulating protein
                "target" => record["target"], # gene whose promoter responds to that protein
                "effect" => record["effect"] # activates or represses
            );
            push!(edges, edge);
            push!(edge_lines, number);
        end
    end

    # All declarations are now known. The reporter must name one of the declared genes -
    if reporter_line == 0
        throw(ArgumentError("$path:1 missing reporter declaration"))
    end

    if !(reporter ∈ declarations)
        throw(ArgumentError("$path:$reporter_line unknown reporter $reporter"))
    end

    # Validate both ends of each edge at the line where that edge was written -
    seen = Set{Tuple{String,String}}(); # (source, target) pairs already accepted
    for k ∈ eachindex(edges)
        source = edges[k]["source"];
        target = edges[k]["target"];
        number = edge_lines[k];
        for name ∈ (source, target)
            if !(name ∈ declarations)
                throw(ArgumentError("$path:$number unknown gene $name"))
            end
        end

        # B regulating A and A regulating B are distinct edges. A second B to A is a duplicate -
        pair = (source, target);
        if pair ∈ seen
            throw(ArgumentError("$path:$number duplicate edge $source to $target"))
        end
        push!(seen, pair);
    end

    return (
        names, # gene names in declaration order, which sets their model indices
        reporter, # name of the gene whose protein is measured
        edges # regulatory edges in file order, each with source, target, and effect
    )
end

"""
    normalize(text_file::AbstractString, parameter_file::AbstractString) -> String

Translate the team's circuit description from sentences into the TOML format
that the model builder reads. In the worked example, A activates B, B activates
reporter G, and B represses A. The text and TOML descriptions must therefore
predict the same reporter G curve when run with the same parameters and settings.

### Arguments
- The file at `text_file` describes the circuit in sentences.
- The file at `parameter_file` holds the shared reaction values and the gene and edge parameters.

### Returns and errors
Return a TOML string with the genes in declaration order, since that order
sets their indices, and the reporter named in the text file. Sort the edge
tables by target name, source name, and effect. For example, the sentence
`Gene A is repressed by protein B.` produces this table.

    [[edges]]
    source = "B"
    target = "A"
    effect = "represses"

The supplied `parsecircuit(...)` function checks the declarations and gene
names. Before returning the TOML string, `normalize(...)` passes a temporary
copy to `build(...)` with the parameter file. For this edge the builder looks
up the parameter row for source B, target A, and effect `"represses"`.
Errors from either check propagate. Both input files are read only.

### How the circuit is used in the fit
The feedback sentence specifies *which* protein represses *which* gene.
Part 3 uses synthetic measurements of G over time to estimate *how strongly*
B represses A. For each proposed pair of feedback parameters, the model
simulates G and compares its concentration with the measurement at each sample
time. **In this fit the loss function is the objective function** that simulated
annealing minimizes. A smaller loss means the predicted G concentrations are
closer to the measurements overall. For the loss calculation and the rate
equations used in the simulation, see [Standard.jl](Standard.jl). The
transcription and translation model follows [Adhikari et al. (2020)](https://doi.org/10.3389/fbioe.2020.539081).
"""
function normalize(text_file::AbstractString, parameter_file::AbstractString)::String

    # initialize -
    quoted = String[]; # gene names in quotes for the TOML array
    lines = String[]; # one entry per line of circuit TOML

    # Keep genes in declaration order so their indices agree with the text circuit -
    names, reporter, edges = parsecircuit(text_file);

    # TOML expects an array of quoted gene names and one quoted reporter name -
    for name ∈ names
        push!(quoted, "\"" * name * "\"");
    end
    push!(lines, "genes = [" * join(quoted, ", ") * "]");
    push!(lines, "reporter = \"$reporter\"");

    # With no [[edges]] tables, write the empty array explicitly -
    if isempty(edges)
        push!(lines, "edges = []");
    end

    # Write one [[edges]] table per interaction, ordered by target, source, and effect -
    sort!(edges; by=record_sort_key);
    for edge ∈ edges
        source_name = edge["source"]; # gene that produces the regulator protein
        target_name = edge["target"]; # gene whose promoter the protein regulates
        effect = edge["effect"]; # activates or represses

        push!(lines, "");
        push!(lines, "[[edges]]");
        push!(lines, "source = \"$source_name\"");
        push!(lines, "target = \"$target_name\"");
        push!(lines, "effect = \"$effect\"");
    end

    push!(lines, ""); # join inserts a newline before this final empty entry
    circuit_toml = join(lines, "\n");

    # The model builder reads files. Give it this TOML to check against the parameter file -
    path = joinpath(mktempdir(), "ExampleCircuit.toml");
    write(path, circuit_toml);
    build(
        MyCellFreeCircuitModel, # model type whose builder checks the circuit
        path, # temporary file holding the TOML we just generated
        parameter_file # reaction conditions and the parameters for each gene and edge
    );

    return circuit_toml
end
