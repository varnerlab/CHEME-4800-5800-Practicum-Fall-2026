"""
    CellFreeCircuitCompiler

Supply the shared circuit models, factories, control variable, and
simulation methods for both practicum tracks. The selected track provides
the compiler exercise and uses these shared types and numerical routines.
"""
module CellFreeCircuitCompiler

using TOML             # read circuit, parameter, and run files
import OrdinaryDiffEq  # the maintained Tsit5 solver, called by qualified name so the package can define its own solve

# Types must be available before the methods that dispatch on them -
include("Types.jl");    # teaching models for genes, edges, circuits, simulations, and algorithms
include("StacksQueues.jl"); # the course's stack and queue
include("Factory.jl");  # build methods for those models
include("Compute.jl");  # input validation, Boltzmann weights, and the control variable
include("Solve.jl");    # solve and _solve, the Tsit5 method, and loading generated models

# Expose the definitions used by the compiler exercises and the report scripts -
export MyGeneModel, MyRegulatoryEdgeModel, MyCellFreeCircuitModel;
export MyCellFreeResourceModel;
export MySimulationModel, MyReporterTrajectoryModel, build;
export AbstractSimulationAlgorithm, AbstractEstimationAlgorithm, MyTsit5Algorithm;
export MyCircuitProblemModel, MyEstimationProblemModel, MyStack, MyQueue, MyToken;
export required, read_name, read_number, edge_key;
export GAS_CONSTANT, weight, control, kinetics, txlimit, tlconstants, setedge!, read_grammar;
export solve, load_generated;

end
