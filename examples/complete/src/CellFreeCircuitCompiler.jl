"""
    CellFreeCircuitCompiler

Load the types and methods shared by the circuit compiler and the solvers.
For example, the builder in `Standard.jl` fills a `MyGeneModel` for each gene,
and the transcription calculation in `Compute.jl` uses each gene's DNA concentration.

The driver loads `Standard.jl` and, for CHEME 5800, `Advanced.jl` into the course
module through `Include.jl`. The standard file implements the zero-order hold and
the parameter search. The advanced file implements the parser.
"""
module CellFreeCircuitCompiler

using TOML             # read circuit, parameter, and run files
import OrdinaryDiffEq  # OrdinaryDiffEq.solve integrates the Tsit5 reference trajectory

# ----------------------------------------------------------------------------
# Package source files
# ----------------------------------------------------------------------------

# Define the model types first so the factories and solvers can dispatch on them.
include("Types.jl");         # fields of genes, edges, simulation problems and estimation problems
include("StacksQueues.jl");  # grammar symbols on a stack and input tokens in a queue
include("Factory.jl");       # turn parameter records and run settings into populated model objects
include("Compute.jl");       # promoter probabilities and kinetic limits for transcription and translation
include("Solve.jl");         # compute concentration changes and integrate them with Tsit5

# ----------------------------------------------------------------------------
# Public interface
# ----------------------------------------------------------------------------
export MyGeneModel, MyRegulatoryEdgeModel, MyCellFreeCircuitModel;
export MyCellFreeResourceModel;
export MySimulationModel, MyReporterTrajectoryModel, build;
export AbstractSimulationAlgorithm, AbstractEstimationAlgorithm, MyTsit5Algorithm;
export MyCircuitProblemModel, MyEstimationProblemModel, MyStack, MyQueue, MyToken;
export required, read_name, read_number, edge_key;
export GAS_CONSTANT, weight, control, kinetics, txlimit, tlconstants, setedge!, read_grammar;
export solve, load_generated;

end
