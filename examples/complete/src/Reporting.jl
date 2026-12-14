# The full practicum compares the baseline and feedback circuits on one figure.
# The A/B/G worked example prints its solver comparison directly from runexample.jl.
get!(ENV, "GKSwstype", "100"); # let the plotting backend save a file without opening a window
using Plots # draw concentration curves and measured reporter points

# ----------------------------------------------------------------------------
# Public reporting methods
# ----------------------------------------------------------------------------

"""
    write_plot(path::AbstractString, baseline::MyReporterTrajectoryModel,
               feedback::MyReporterTrajectoryModel, residuals::NamedTuple) -> Nothing

Plot reporter concentration (nM) against elapsed time (h) for the full
practicum comparison. The solid curve shows the baseline circuit. The dashed
curve shows the feedback circuit with the fitted edge. The points show the
feedback measurements at their experimental sampling times. The extension
of `path` selects the saved figure format.
"""
function write_plot(
    path::AbstractString,
    baseline::MyReporterTrajectoryModel,
    feedback::MyReporterTrajectoryModel,
    residuals::NamedTuple,
)::Nothing

    # Draw the baseline concentration against time and label the shared axes -
    figure = plot(
        baseline.time, baseline.reporter;
        label="Baseline", linewidth=2,
        xlabel="Time (h)", ylabel="Reporter (nM)",
        title="Cell-free reporter trajectories", legend=:topright, size=(700, 420)
    );

    # Put both feedback series on the baseline axes so the distance from each point to
    # the dashed curve shows the reporter error at that measurement time.
    plot!(figure, feedback.time, feedback.reporter;
        label="Feedback, fitted", linewidth=2, linestyle=:dash);
    scatter!(figure, residuals.time, residuals.measured;
        label="Feedback, measured", markersize=3);

    # Save the assembled comparison figure in the requested file format -
    savefig(figure, path);
    return nothing;
end

"""
    write_demo_report(io::IO, demo::NamedTuple) -> Nothing

Append the full practicum comparison to the open Markdown report `io`.
The result of `run_demo(...)` supplies the fitted parameters for Y repressing
X and the sampled reporter trajectories. Report each circuit's peak and its
time, then the largest difference from Tsit5 at each zero-order hold step.
For a circuit compiled from text, also report agreement with the TOML result.
"""
function write_demo_report(io::IO, demo::NamedTuple)::Nothing

    # With io as its first argument, @printf writes formatted numbers into the report.
    # For example, %.4f prints the fitted Gibbs energy with four digits after the decimal.
    println(io, "\n## Demo\n");
    @printf(io, "Fitted edge, protein Y represses gene X: dG = %.4f kJ/mol, K = %.2f nM, final loss %.6g.\n",
        demo.fit.dG, demo.fit.K, demo.fit.loss);

    println(io, "\n| Circuit | Peak reporter (nM) | Time of peak (h) |");
    println(io, "| --- | ---: | ---: |");

    # Report the highest sampled concentration and its time for each circuit -
    for (name, trace) ∈ (("Baseline", demo.baseline), ("Feedback", demo.feedback))
        peak, index = findmax(trace.reporter); # index selects the time of the first sampled maximum
        @printf(io, "| %s | %.4f | %.2f |\n", name, peak, trace.time[index]);
    end

    # Each row contains the largest absolute reporter difference over the shared half-hour times.
    println(io, "\nLargest reporter difference between the zero-order hold and Tsit5, at every half hour:\n");
    println(io, "| Zero-order hold step (h) | Baseline (nM) | Feedback (nM) |");
    println(io, "| ---: | ---: | ---: |");

    # Write one comparison row per zero-order hold step -
    for row ∈ demo.comparison
        @printf(io, "| %.3f | %.4f | %.4f |\n", row.step, row.baseline, row.feedback);
    end

    # Include the text-versus-TOML comparison when both circuits were compiled -
    if demo.difference !== nothing
        @printf(io, "\nLargest reporter difference between the text and TOML descriptions of the feedback circuit: %.8g nM.\n",
            demo.difference);
    end

    # Link the plotted data and the fitted parameters from the report -
    println(io, "\n[Reporter data](reporter.csv) · [Residuals](residuals.csv) · [Reporter plot](reporter.svg) · [Fitted parameters](parameters-fitted.toml)");
    return nothing;
end
