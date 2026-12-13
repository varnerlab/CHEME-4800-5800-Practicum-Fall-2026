# CHEME 4800/5800 Fall 2026 Practicum

**Compile and tune a cell-free gene circuit**

Download **Source code (zip)** under **Assets** and extract the archive. In
VS Code, open the extracted folder, which contains `Project.toml`,
`README.md`, and `check_submission.jl`. Begin with `README.md`, which links
the handout for each course: `4800/README.md` for CHEME 4800 and
`5800/README.md` for CHEME 5800. In CHEME 5800, change `TRACK.txt` from
`4800` to `5800`.

In CHEME 4800, complete the functions in `src/Standard.jl` for Parts 1 to 3,
and answer the four questions in `responses/Standard.md`. In CHEME 5800, also
complete the three functions in `src/Advanced.jl` for Part 4, and answer the
four questions in `responses/Advanced.md`. Install the packages with
`julia --startup-file=no --project=. -e 'using Pkg; Pkg.instantiate()'`, then
run `julia --startup-file=no --project=. check_submission.jl` to check your
work. The starter functions are unfinished, so every check fails at first.

The release includes the starter code, the circuit, parameter, and run files, the
plate-reader measurements, the supplied package code, the worked examples, the
checks, the submission checker, and the grading rubric. The reference solution
is not included. Use Julia **1.12.7**.

**Release:** Saturday, November 28, 2026.

**Due:** Saturday, December 19, 2026, at **11:59 PM ET** on Canvas.

## December 13, 2026 — Worked example

The separate worked-example ZIP contains the completed code for both courses,
a three-gene reporter circuit, synthetic measurements, and a runner that
prints the results of Parts 1–4. Students may use and adapt the example code
in their submissions.
