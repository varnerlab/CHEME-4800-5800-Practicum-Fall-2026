using CellFreeCircuitCompiler # circuit types, model builders, and solver interface
using CSV                     # read reporter measurements and write simulation samples
using DataFrames              # name the time and concentration columns of the output tables
using Printf                  # print numbers with a specified precision
using SHA                     # compute submitted-file fingerprints for the practicum checker
using TOML                    # read the circuit, parameter, and run settings tables

const ROOT = @__DIR__; # folder containing this file, TRACK.txt, src/, and data/

# ----------------------------------------------------------------------------
# Public methods
# ----------------------------------------------------------------------------

"""
    selected_track(args::AbstractVector{String}=ARGS) -> String

Read the course number from `TRACK.txt`. A value of `4800` selects Parts 1–3.
A value of `5800` also selects the text parser in Part 4. The worked driver
passes an empty argument list. The full practicum checker also accepts the
command-line flag `--solution`. An unknown flag or course number raises an
`ArgumentError`.
"""
function selected_track(args::AbstractVector{String}=ARGS)::String

    # Validate the options supplied to the course checker -
    for flag ∈ args

        # Reject any flag other than the instructor's solution switch -
        if flag != "--solution"
            throw(ArgumentError("Unknown option $flag"));
        end
    end

    # Some editors put a byte-order mark before the first digit. Remove it and any surrounding whitespace -
    text = replace(read(joinpath(ROOT, "TRACK.txt"), String), '\ufeff' => "");
    track = String(strip(text));

    # Require one of the two course numbers before selecting source files -
    if track != "4800" && track != "5800"
        throw(ArgumentError("TRACK.txt must contain 4800 or 5800"));
    end

    return track;
end

"""
    load_assignment(track::AbstractString; reference::Bool=false) -> Module

Load the methods for the selected track into a module. For example, after
`assignment = load_assignment("4800")`, the driver calls
`assignment.generate(circuit)` to write the promoter controls. Both tracks
load `src/Standard.jl`. For track `5800`, the loader also includes
`src/Advanced.jl` when present.

The optional `reference` flag is used in the instructor's authoring copy,
where the checker can load methods from the instructor folder.
"""
function load_assignment(track::AbstractString; reference::Bool=false)::Module

    # Locate the worked methods for the selected course -
    folder = joinpath(ROOT, "src");

    # Use the instructor's source folder when checking a reference solution -
    if reference
        folder = joinpath(ROOT, "instructor");
    end

    # A fresh module gives each loaded track its own names, including its algorithm types.
    # gensym supplies a unique name when the checker loads more than one assignment.
    assignment = Module(gensym(:Practicum));

    # Core.eval runs each quoted import inside the new module. Importing build and _solve
    # lets Standard.jl add methods that the package calls for the worked algorithm types.
    Core.eval(assignment, :(import CellFreeCircuitCompiler: build, _solve));
    Core.eval(assignment, :(using CellFreeCircuitCompiler));
    Core.eval(assignment, :(using TOML)); # read and write structured circuit descriptions
    Core.eval(assignment, :(using LinearAlgebra: I)); # identity matrix in the zero-order hold
    Core.eval(assignment, :(using Random)); # seeded random proposals for simulated annealing

    # The checker uses this path to find the selected source files. A Julia module created
    # here also needs an include method if an assignment file loads a helper of its own.
    Core.eval(assignment, :(const _PRACTICUM_SOURCE_FOLDER = $folder));
    Core.eval(assignment, :(include(path::AbstractString) = Base.include($assignment, path)));

    # Load the circuit builder and numerical methods shared by both tracks -
    Base.include(assignment, joinpath(folder, "Standard.jl"));
    advanced = joinpath(folder, "Advanced.jl");

    # Load the text parser for a 5800 assignment that supplies it -
    if track == "5800" && isfile(advanced)
        Base.include(assignment, advanced);
    end

    return assignment;
end
