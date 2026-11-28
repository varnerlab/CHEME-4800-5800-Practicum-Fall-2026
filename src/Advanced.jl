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
    # TODO: Make an empty queue with MyQueue{MyToken}(), and turn the line into characters with collect.
    # TODO: Walk the characters with an index. Skip a space (isspace), and push MyToken("PERIOD", ".") for a period.
    # TODO: At an ASCII letter (isascii and isletter), read ahead while the characters are ASCII letters, digits, or underscores.
    # TODO: Turn the word into a token: compare lowercase(word) with gene, protein, reporter, activates, represses, is, activated, repressed, and by; any other word is a NAME.
    # TODO: Throw an ArgumentError that starts with location for any other character. Use no regular expressions.
    error("Complete the tokenize function in src/Advanced.jl");
end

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
    # TODO: Make a MyStack{String}() of expected symbols and push the start symbol, as in the stack lecture of week 3 (L3b).
    # TODO: Make an empty vector, MyToken[], to hold the matched tokens.
    # TODO: While the stack is not empty, pop the top symbol and peek at the front token of the queue.
    # TODO: A token kind is all upper case: it must equal the front token's kind, and then the token leaves the queue with popfirst! and goes into the vector of matched tokens.
    # TODO: A grammar symbol is replaced by table[(symbol, front.kind)]; push its symbols in reverse so the first one is on top.
    # TODO: Throw an ArgumentError that starts with location when a kind does not match, a pair is not in the table, or the queue runs out early or has tokens left over.
    # TODO: Return statement_record(matched), where matched is the vector of matched tokens. The supplied statement_record function builds the record.
    error("Complete the parsestatement function in src/Advanced.jl");
end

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
    # TODO: Read the text file with the supplied parsecircuit(text_file), and sort the edge records by target, source, and effect.
    # TODO: Write the genes, reporter, and edges to a TOML string with TOML.print.
    # TODO: Write the string to a temporary file from mktemp, and pass that path and parameter_file to build.
    error("Complete the normalize function in src/Advanced.jl");
end
