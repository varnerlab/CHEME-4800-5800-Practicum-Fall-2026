using CellFreeCircuitCompiler # model types, builders, and simulation methods
using CSV                     # parse fixture data and write the report tables
using DataFrames              # named columns for the report and prototype tables
using Printf                  # format report values
using SHA                     # fingerprint submitted files
using TOML                    # compare the structured and normalized descriptions

const ROOT = @__DIR__; # find source and fixture files relative to the assignment

"""
    selected_track(args::AbstractVector{String}=ARGS) -> String

Read the course number in `TRACK.txt`.

### Arguments
- `args` is the checker's argument list. Its only supported option is
  `--solution`. The prototype runner supplies an empty list here because
  it handles its own arguments.

### Returns and errors
Return `"4800"` or `"5800"` after stripping whitespace and a possible byte
order mark. Throw `ArgumentError` for an unsupported option or course
number. File access errors propagate to the caller.
"""
function selected_track(args::AbstractVector{String}=ARGS)::String
    for flag in args
        if flag != "--solution"
            throw(ArgumentError("Unknown option $flag"));
        end
    end
    # Accept the byte order mark that some text editors add -
    text = replace(read(joinpath(ROOT, "TRACK.txt"), String), '﻿' => "");
    track = String(strip(text));
    if track != "4800" && track != "5800"
        throw(ArgumentError("TRACK.txt must contain 4800 or 5800"));
    end
    return track;
end

"""
    load_assignment(track::AbstractString; reference::Bool=false) -> Module

Load the methods of the model generation system for one course into a fresh module.

### Arguments
- `track` is `"4800"` or `"5800"`. Both courses load `Standard.jl`, which
  defines `build`, `generate`, the state-space matrices, the zero-order hold,
  the loss, and simulated annealing. CHEME 5800 also loads `Advanced.jl`,
  which defines the text front end, when that file exists.
- Set `reference=true` to load the instructor files instead of the student
  files. The instructor files exist only in the authoring copy.

### Returns and errors
Return the module containing the selected methods. The checker and the
prototype runner call these methods in Julia's latest method world.
Missing files and invalid Julia syntax propagate to the caller.
"""
function load_assignment(track::AbstractString; reference::Bool=false)::Module
    folder = joinpath(ROOT, "src");
    if reference
        folder = joinpath(ROOT, "instructor");
    end

    assignment = Module(gensym(:Practicum));
    # Let the student's build method extend the package's build function -
    Core.eval(assignment, :(import CellFreeCircuitCompiler: build, _solve));
    Core.eval(assignment, :(using CellFreeCircuitCompiler));
    Core.eval(assignment, :(using TOML));
    # The zero-order hold needs the identity I (matrix exp and the solve with A come with Julia);
    # importing only I keeps LinearAlgebra's normalize out of the way of the text front end -
    Core.eval(assignment, :(using LinearAlgebra: I));
    Core.eval(assignment, :(using Random));
    # Record where the code came from, so the CHEME 5800 source scan reads the right files -
    Core.eval(assignment, :(const _PRACTICUM_SOURCE_FOLDER = $folder));
    # Give the module an include function so student files can load helper files -
    Core.eval(assignment, :(include(path::AbstractString) = Base.include($assignment, path)));

    Base.include(assignment, joinpath(folder, "Standard.jl"));
    if track == "5800" && isfile(joinpath(folder, "Advanced.jl"))
        Base.include(assignment, joinpath(folder, "Advanced.jl"));
    end
    return assignment;
end
