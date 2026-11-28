include("Include.jl")
include("src/Workflow.jl")
include("src/Reporting.jl")
include("tests/checks.jl")

"""
    response_issues(path::AbstractString, questions::Int) -> Vector{String}

Check that every written answer is present.

### Arguments
- `path` points to the Markdown response file.
- `questions` is the number of numbered questions in the file.

### Returns
One message per missing, duplicate, or unfinished answer, or an empty vector.
A missing file produces one message. Comments and placeholder text do not
count as answers. The file is read only, and the teaching team grades the
content.
"""
function response_issues(path::AbstractString, questions::Int)::Vector{String}
    if !isfile(path)
        return ["Response file is missing."]
    end
    # Normalize line endings before matching the numbered Markdown headings -
    text = replace(read(path, String), "\r\n" => "\n", '﻿' => "")
    issues = String[]
    for n in 1:questions
        # Capture the body after this heading and stop at the next numbered heading -
        pattern = Regex("(?ms)^$n\\. \\*\\*[^\\n]+\\n\\s*\\n(.*?)(?=^\\d+\\. \\*\\*|\\z)")
        matches = collect(eachmatch(pattern, text))
        if length(matches) != 1
            push!(issues, "Question $n needs one heading and an answer.")
        else
            # Strip Markdown comments before looking for a completed answer -
            answer = strip(replace(matches[1].captures[1], r"(?s)<!--.*?-->" => ""))
            if occursin(r"\b(TODO|TBD)\b"i, answer)
                push!(issues, "Question $n still contains TODO or TBD. Replace the TODO line with your answer.")
            elseif !occursin(r"[\p{L}\p{N}]", answer)
                push!(issues, "Question $n needs an answer.")
            end
        end
    end
    return issues
end

"""
    passed_count(checks::AbstractVector) -> Int

Count the check records whose `passed` field is `true`.
"""
function passed_count(checks::AbstractVector)::Int
    total = 0
    for row in checks
        if row.passed
            total += 1
        end
    end
    return total
end

# The report groups the checks under the part titles of the handout.
const PART_TITLES = Dict(1 => "Part 1 — Build the circuit model",
                         2 => "Part 2 — Generate the controls and simulate with the zero-order hold",
                         3 => "Part 3 — Tune the feedback edge with simulated annealing",
                         4 => "Part 4 — Compile a circuit from text")

"""
    check_parts(checks::AbstractVector) -> Vector{Int}

Return the part numbers that have at least one check, in increasing order.
"""
function check_parts(checks::AbstractVector)::Vector{Int}
    parts = Int[]
    for row in checks
        if !(row.part in parts)
            push!(parts, row.part)
        end
    end
    return sort(parts)
end

"""
    part_counts(checks::AbstractVector, part::Int) -> Tuple{Int,Int}

Return the number of passed checks and the number of checks in one part.
"""
function part_counts(checks::AbstractVector, part::Int)::Tuple{Int,Int}
    passed = 0
    total = 0
    for row in checks
        if row.part == part
            total += 1
            if row.passed
                passed += 1
            end
        end
    end
    return (passed, total)
end

"""
    code_complete(checks::AbstractVector) -> Float64

Return the percentage of the code that is complete, with each part weighted equally.

### Arguments
- `checks` contains the check records. Each record has a `part` number and a
  `passed` flag.

### Returns
The average over the parts of the fraction of passed checks in each part,
as a percentage from `0` to `100`. Return `0` when there are no checks.
"""
function code_complete(checks::AbstractVector)::Float64
    parts = check_parts(checks)
    if isempty(parts)
        return 0.0
    end
    # Add exact fractions so that a part boundary such as 50% prints exactly -
    share = 0 // 1
    for part in parts
        passed, total = part_counts(checks, part)
        share += passed // total
    end
    return 100 * share / length(parts)
end

"""
    record_manifest(path, track, response, checks, complete; reference=false) -> Nothing

Write the check results and the fingerprints of the submitted files.

### Arguments
- `path` is the output path for the manifest and `track` is the course number.
- `response` is the submitted Markdown file.
- `checks` contains the check records, and `complete` is `true` when the code
  checks pass, the demo runs, and every answer is present.
- Set `reference=true` to fingerprint the instructor files instead of the
  student files.

### Effects
Replace the manifest with the summary and the SHA-256 hashes of the
selected files that exist. Return `nothing`. File errors propagate.
"""
function record_manifest(
    path::AbstractString,
    track::AbstractString,
    response::AbstractString,
    checks::AbstractVector,
    complete::Bool;
    reference::Bool=false,
)::Nothing
    # Fingerprint the environment, the course number, the answers, and the graded code -
    files = String[]
    for name in ("TRACK.txt", "Include.jl", "Project.toml", "Manifest.toml")
        push!(files, joinpath(ROOT, name))
    end
    push!(files, response)
    folder = joinpath(ROOT, "src")
    if reference
        folder = joinpath(ROOT, "instructor")
    end
    push!(files, joinpath(folder, "Standard.jl"))
    if track == "5800"
        push!(files, joinpath(folder, "Advanced.jl"))
    end

    # Add the student's helper files without listing the supplied package files -
    if !reference
        supplied = ("CellFreeCircuitCompiler.jl", "Types.jl", "StacksQueues.jl", "Factory.jl", "Compute.jl",
                    "Solve.jl", "Workflow.jl", "Reporting.jl", "Standard.jl", "Advanced.jl")
        for (directory, _, names) in walkdir(folder)
            for name in names
                if endswith(name, ".jl") && !(directory == folder && name in supplied)
                    push!(files, joinpath(directory, name))
                end
            end
        end
    end

    # Hash in path order so the file list is easy to compare between submissions -
    io = open(path, "w")
    println(io, "CHEME $track practicum submission")
    println(io, "Checks passed: ", passed_count(checks), "/", length(checks))
    @printf(io, "Code complete: %.1f%%\n", code_complete(checks))
    println(io, "Ready: ", complete)
    println(io, "\nSHA-256  File")
    for file in sort(files)
        if isfile(file)
            digest = open(sha256, file)
            println(io, bytes2hex(digest), "  ", relpath(file, ROOT))
        end
    end
    close(io)
    return nothing
end

"""
    check_submission(track::AbstractString; reference::Bool=false) -> Bool

Run the checks for one course, generate the demo, and record the results.

### Arguments
- `track` is `"4800"` or `"5800"`.
- Set `reference=true` to check the instructor files and write under
  `build/reference/<course>/` instead of the student folder.

### Returns
Return `true` when the code checks pass, the demo is written, and every
answer is present. Return `false` for incomplete work.

### Effects
Replace the report, the manifest, and the demo outputs. The report records
errors from loading the student files and from the demo. Interrupts and
report-writing errors propagate to the caller.
"""
function check_submission(track::AbstractString; reference::Bool=false)::Bool
    output = ROOT
    if reference
        output = joinpath(ROOT, "build", "reference", track)
    end
    result_dir = joinpath(output, "results")
    mkpath(result_dir)
    # Remove the outputs of earlier runs so a failed check cannot show stale results -
    for artifact in ("reporter.csv", "reporter.svg", "residuals.csv", "parameters-fitted.toml",
                     "onegene", "cooperative", "selfedge", "baseline", "feedback", "structured")
        rm(joinpath(result_dir, artifact); recursive=true, force=true)
    end

    assignment = nothing
    load_problem = ""
    checks = NamedTuple[]
    # Record loading errors in the report instead of ending the check early -
    try
        assignment = load_assignment(track; reference)
        checks = Base.invokelatest(run_checks, assignment, track, result_dir)
    catch err
        if err isa InterruptException
            rethrow()
        end
        load_problem = sprint(showerror, err)
    end
    code_ready = !isempty(checks) && passed_count(checks) == length(checks)

    # Both courses have four written answers, in a response file named for the track -
    questions = 4
    response_name = "Standard.md"
    if track == "5800"
        response_name = "Advanced.md"
    end
    response_dir = "responses"
    if reference
        response_dir = "instructor"
    end
    response_file = joinpath(ROOT, response_dir, response_name)
    issues = response_issues(response_file, questions)

    # Write the demo to a temporary folder, then move the complete set into results/ -
    demo = nothing
    demo_problem = ""
    if code_ready
        try
            stage = mktempdir()
            data = Base.invokelatest(run_demo, assignment, track, stage)
            for file in readdir(stage)
                mv(joinpath(stage, file), joinpath(result_dir, file))
            end
            demo = data
        catch err
            if err isa InterruptException
                rethrow()
            end
            demo_problem = sprint(showerror, err)
        end
    end

    # Write the report even when the code or the answers need work -
    io = open(joinpath(result_dir, "Report.md"), "w")
    println(io, "# CHEME $track practicum report\n")
    @printf(io, "Code complete: %.1f%%. Each part counts equally.\n", code_complete(checks))
    # List the checks under the part of the handout that they test -
    for part in check_parts(checks)
        passed, total = part_counts(checks, part)
        println(io, "\n## ", PART_TITLES[part], " (", passed, "/", total, " checks)\n")
        for row in checks
            if row.part == part
                status = "NEEDS WORK"
                if row.passed
                    status = "PASS"
                end
                detail = replace(row.detail, '\n' => ' ')
                if isempty(detail)
                    println(io, "- **", status, "** · ", row.name)
                else
                    println(io, "- **", status, "** · ", row.name, " · ", detail)
                end
            end
        end
    end
    if !isempty(load_problem)
        println(io, "\nThe checker could not load your code.\n\n    ",
                replace(load_problem, '\n' => "\n    "))
    end
    if demo !== nothing
        write_demo_report(io, demo)
    elseif isempty(demo_problem)
        println(io, "\nComplete the code checks to generate the demo.")
    else
        println(io, "\nThe demo needs attention. ", demo_problem)
    end
    println(io, "\n## Responses\n")
    if isempty(issues)
        println(io, "Every answer is present. The teaching team will grade the explanations.")
    else
        for issue in issues
            println(io, "- ", issue)
        end
    end
    close(io)

    complete = code_ready && demo !== nothing && isempty(issues)
    record_manifest(joinpath(output, "MANIFEST.txt"), track, response_file, checks, complete; reference)
    println("CHEME $track checks passed: ", passed_count(checks), "/", length(checks))
    @printf("Code complete: %.1f%%\n", code_complete(checks))
    println("See ", joinpath(result_dir, "Report.md"))
    return complete
end

# Use the result as the exit status for terminal and automated runs -
complete = check_submission(selected_track(); reference=("--solution" in ARGS))
if complete
    exit(0)
else
    exit(1)
end
