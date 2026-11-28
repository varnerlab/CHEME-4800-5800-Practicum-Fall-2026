# CHEME 4800 and 5800 Fall 2026 Practicum

Students build a model generation system for a startup that prototypes
cell-free gene-expression circuits. Both tracks generate the controls of a
baseline circuit and a variant with one feedback edge, simulate both with
a zero-order hold, compare the zero-order hold with Tsit5, and tune the
feedback edge to plate-reader measurements with simulated annealing. CHEME
5800 completes every CHEME 4800 task and adds a front end, built on a
queue and a stack, that compiles circuits written as plain sentences.

## Student handouts

| Course | Track | Handout | Source to complete |
| --- | --- | --- | --- |
| CHEME 4800 | Standard | [Compile and tune a cell-free gene circuit](4800/README.md) | [Standard.jl](src/Standard.jl) |
| CHEME 5800 | Advanced | [Compile and tune a cell-free gene circuit](5800/README.md) | [Standard.jl](src/Standard.jl) and [Advanced.jl](src/Advanced.jl) |

Both tracks use the supplied [Julia package](src/CellFreeCircuitCompiler.jl),
[worked examples](examples/), [cell-free model and fixtures](data/README.md),
and [rubric](RUBRIC.md). The Part 4 example is for CHEME 5800 only.

Begin with the handout for your course. In CHEME 5800, change
[TRACK.txt](TRACK.txt) from `4800` to `5800`, so that the checker grades the
Advanced track.
