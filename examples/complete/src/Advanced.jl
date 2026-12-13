"""
    record_sort_key(record::Dict{String,String}) -> NTuple{3,String}

Return the key that orders edge records by target, source, and effect.

### Arguments
- `record` is an edge record from `parsecircuit`.

### Returns
The target name, source name, and effect, in that order.
"""
function record_sort_key(record::Dict{String,String})::NTuple{3,String}
    # Compare the two gene names and the effect in the order used by the TOML file -
    return (record["target"], record["source"], record["effect"])
end

"""
    token_kind(word::AbstractString) -> String

Return the kind of one word: the keyword kind in upper case, without regard to
the case of the word, or `"NAME"` for any other word.
"""
function token_kind(word::AbstractString)::String
    # Grammar keywords use the same token kind in upper, lower, or mixed case -
    lower = lowercase(word)
    keywords = ("gene", "protein", "reporter", "activates", "represses",
                "is", "activated", "repressed", "by")
    if lower in keywords
        return uppercase(lower)
    end
    # A word outside the keyword list names a gene or protein -
    return "NAME"
end

"""
    is_name_character(c::Char) -> Bool

Return `true` for a character that can continue a name: an ASCII letter, an
ASCII digit, or an underscore.
"""
function is_name_character(c::Char)::Bool
    # After the first letter, a name can also contain digits and underscores -
    return isascii(c) && (isletter(c) || isdigit(c) || c == '_')
end

"""
    tokenize(line::AbstractString, location::AbstractString) -> MyQueue{MyToken}

Split one statement into a queue of tokens, scanning it character by character.

### Arguments
- `line` is one statement with its comment already removed.
- `location` is `path:line`, used to start every error message.

### Returns
A queue of tokens in the order they appear. A word that starts with an ASCII
letter and continues with ASCII letters, digits, or underscores is a keyword
or a `NAME`, and a period is a `PERIOD`. Spaces separate tokens.

### Errors
Throw `ArgumentError` starting with `location` for any other character.
"""
function tokenize(line::AbstractString, location::AbstractString)::MyQueue{MyToken}
    # Walk the characters from left to right and keep the tokens in that order -
    tokens = MyQueue{MyToken}()
    characters = collect(line)
    i = 1
    while i <= length(characters)
        c = characters[i]
        if isspace(c)
            # Spaces only separate tokens -
            i = i + 1
        elseif c == '.'
            # The grammar expects a period token at the end of each statement -
            push!(tokens, MyToken("PERIOD", "."))
            i = i + 1
        elseif isascii(c) && isletter(c)
            # Read the whole word, then decide whether it is a keyword or a name -
            j = i
            while j <= length(characters) && is_name_character(characters[j])
                j = j + 1
            end
            # Keep the original spelling of the word so gene names remain case sensitive -
            word = String(characters[i:(j - 1)])
            push!(tokens, MyToken(token_kind(word), word))
            i = j
        else
            # Identify the source line and the character that cannot start a token -
            throw(ArgumentError("$location unexpected character '$c'"))
        end
    end
    return tokens
end

# The practicum supplies the statement_record(...) function. Students use it as written.
"""
    statement_record(matched::Vector{MyToken}) -> Dict{String,String}

Turn the matched tokens of one statement into its record. This function is
supplied. Call it at the end of your `parsestatement(...)` function, and do
not edit it.

### Arguments
- `matched` holds the tokens of one statement in the order they left the
  queue, such as the eight tokens of `Gene R is activated by protein X.`

### Returns
The record of the statement, in one of the three forms that the docstring of
the `parsestatement(...)` function gives. The grammar fixes the position of
each name in a statement, so this function reads the names by position.
"""
function statement_record(matched::Vector{MyToken})::Dict{String,String}
    if matched[1].kind == "REPORTER"
        return Dict("statement" => "reporter", "name" => matched[2].text)
    end
    if matched[1].kind == "PROTEIN"
        # Protein SOURCE activates gene TARGET.
        return Dict("statement" => "edge", "source" => matched[2].text, "target" => matched[5].text,
                    "effect" => lowercase(matched[3].kind))
    end
    if length(matched) == 3
        # Gene NAME.
        return Dict("statement" => "gene", "name" => matched[2].text)
    end
    # Gene TARGET is activated by protein SOURCE.
    effect = "represses"
    if matched[4].kind == "ACTIVATED"
        effect = "activates"
    end
    return Dict("statement" => "edge", "source" => matched[7].text, "target" => matched[2].text,
                "effect" => effect)
end

"""
    parsestatement(tokens::MyQueue{MyToken}, start::String, table::Dict{Tuple{String,String},Vector{String}}, location::AbstractString) -> Dict{String,String}

Parse one statement with a stack of expected symbols.

### Arguments
- `tokens` is the queue of tokens from `tokenize`. It is emptied.
- `start` and `table` come from `read_grammar`.
- `location` is `path:line`, used to start every error message.

### Returns
The record of the statement, a `Dict{String,String}` in one of three forms:
`Dict("statement" => "gene", "name" => "X")` for `Gene X.`,
`Dict("statement" => "reporter", "name" => "R")` for `Reporter R.`, and
`Dict("statement" => "edge", "source" => "X", "target" => "R", "effect" => "activates")`
for an edge in either sentence form. The effect is `"activates"` or `"represses"`.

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
    # Start with one expected symbol and no matched tokens -
    stack = MyStack{String}()
    push!(stack, start)
    matched = MyToken[]
    while !isempty(stack)
        # Read the next expectation and check that a token is available -
        symbol = pop!(stack)
        if isempty(tokens)
            throw(ArgumentError("$location the statement ends before $symbol"))
        end
        # Inspect the front token without removing it from the queue -
        front = peek(tokens)
        if symbol == uppercase(symbol)
            # A token kind must match the next token, which leaves the queue -
            if front.kind != symbol
                throw(ArgumentError("$location expected $symbol, found \"$(front.text)\""))
            end
            # Move the matching token to the record of accepted tokens -
            push!(matched, popfirst!(tokens))
        else
            # A grammar symbol is replaced by its production for the next token's kind -
            key = (symbol, front.kind)
            if !haskey(table, key)
                throw(ArgumentError("$location unexpected \"$(front.text)\""))
            end
            expansion = table[key]
            # Push the symbols in reverse, so the first symbol is on top of the stack -
            for symbol in reverse(expansion)
                push!(stack, symbol)
            end
        end
    end
    # The grammar describes one whole statement, so every token must have been used -
    if !isempty(tokens)
        throw(ArgumentError("$location unexpected \"$(peek(tokens).text)\" after the end of the statement"))
    end
    # Convert the accepted tokens to a gene, reporter, or edge record -
    return statement_record(matched)
end

# The practicum supplies the parsecircuit(...) function. Students use it as written.
"""
    parsecircuit(path::AbstractString) -> Tuple{Vector{String},String,Vector{Dict{String,String}}}

Read a text circuit description with one statement per line. This function
is supplied, and you should not edit it. It passes each statement to your
`tokenize(...)` and `parsestatement(...)` functions.

### Arguments
- `path` points to the text circuit file. Blank lines and text from `#` to
  the end of a line are ignored. Gene names keep their capitalization.

### Returns
A tuple with the gene names in declaration order, the reporter name, and
one edge record per edge. Each edge record is a `Dict` with the keys
`"source"`, `"target"`, and `"effect"`. The active and passive sentence for
the same edge give the same record.

### Errors
Throw `ArgumentError` for an unrecognized statement, a duplicate gene, a
duplicate reporter, a duplicate edge, a missing reporter, or an undeclared
gene name. Start the message with `path:line`, using `path` exactly as
given, for example `data/feedback.txt:8`.
"""
function parsecircuit(
    path::AbstractString,
)::Tuple{Vector{String},String,Vector{Dict{String,String}}}
    start, table = read_grammar()
    # Keep the declaration order for the state indices and a set for checking names -
    names = String[]
    declarations = Set{String}()
    reporter = ""
    reporter_line = 0
    edges = Dict{String,String}[]
    edge_lines = Int[]
    number = 0
    for raw in eachline(path)
        number = number + 1
        # Strip the comment but keep the line number for the error messages -
        line = raw
        comment_start = findfirst('#', raw)
        if comment_start !== nothing
            line = raw[1:prevind(raw, comment_start)]
        end
        if isempty(strip(line))
            continue
        end
        location = "$path:$number"
        record = parsestatement(tokenize(line, location), start, table, location)
        if record["statement"] == "gene"
            name = record["name"]
            if name in declarations
                throw(ArgumentError("$location duplicate gene $name"))
            end
            push!(declarations, name)
            push!(names, name)
        elseif record["statement"] == "reporter"
            if reporter_line != 0
                throw(ArgumentError("$location duplicate reporter"))
            end
            reporter = record["name"]
            reporter_line = number
        else
            push!(edges, Dict("source" => record["source"], "target" => record["target"],
                              "effect" => record["effect"]))
            push!(edge_lines, number)
        end
    end
    # Check the names only after reading every declaration, so an edge can name a later gene -
    if reporter_line == 0
        throw(ArgumentError("$path:1 missing reporter declaration"))
    end
    if !(reporter in declarations)
        throw(ArgumentError("$path:$reporter_line unknown reporter $reporter"))
    end
    seen = Set{Tuple{String,String}}()
    for k in eachindex(edges)
        source = edges[k]["source"]
        target = edges[k]["target"]
        line = edge_lines[k]
        for name in (source, target)
            if !(name in declarations)
                throw(ArgumentError("$path:$line unknown gene $name"))
            end
        end
        if (source, target) in seen
            throw(ArgumentError("$path:$line duplicate edge $source to $target"))
        end
        push!(seen, (source, target))
    end
    return (names, reporter, edges)
end

"""
    normalize(text_file::AbstractString, parameter_file::AbstractString) -> String

Translate a text circuit description into the TOML circuit format.

### Arguments
- `text_file` is the text circuit description.
- `parameter_file` supplies the parameters that every edge needs.

### Returns and errors
Return a TOML string with `genes`, `reporter`, and one `[[edges]]` table per
edge. Keep the genes in declaration order and sort the edges by target,
source, and effect. Before returning, check the TOML string with `build`.
Errors from `parsecircuit` and `build` propagate. The two input files are
read only.
"""
function normalize(text_file::AbstractString, parameter_file::AbstractString)::String
    # Collect the gene declarations, reporter, and edges from the text file -
    names, reporter, edges = parsecircuit(text_file)
    # Sort the edges so the output does not depend on the order of the statements -
    sort!(edges; by=record_sort_key)
    # Write each gene as a quoted TOML string, keeping declaration order -
    quoted = String[]
    for name in names
        push!(quoted, "\"" * name * "\"")
    end
    lines = String[]
    push!(lines, "genes = [" * join(quoted, ", ") * "]")
    push!(lines, "reporter = \"$reporter\"")
    # A circuit without regulation has an empty list of edges -
    if isempty(edges)
        push!(lines, "edges = []")
    end
    # Add one table per edge so the circuit factory can look up its parameters -
    for edge in edges
        push!(lines, "")
        push!(lines, "[[edges]]")
        push!(lines, "source = \"$(edge["source"])\"")
        push!(lines, "target = \"$(edge["target"])\"")
        push!(lines, "effect = \"$(edge["effect"])\"")
    end
    push!(lines, "")
    source = join(lines, "\n")
    # Give each call its own temporary folder so two runs can validate different circuits -
    path = joinpath(mktempdir(), "ExampleCircuit.toml")
    write(path, source)
    # Use the same factory checks as for a circuit originally written in TOML -
    build(MyCellFreeCircuitModel, path, parameter_file)
    return source
end
