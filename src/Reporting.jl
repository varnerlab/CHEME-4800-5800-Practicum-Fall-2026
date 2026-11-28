# Save the practicum figures without opening a display.
get!(ENV, "GKSwstype", "100")
using Plots # plot and save the reporter trajectories

"""
    write_plot(path, baseline::MyReporterTrajectoryModel, feedback::MyReporterTrajectoryModel, residuals::NamedTuple) -> Nothing

Save the two reporter trajectories and the measurements on common axes.

### Arguments
- `path` is the output figure path. The extension selects the format.
- `baseline` and `feedback` give the time (h) and reporter concentration (nM)
  for the two simulated circuits, with the fitted parameters.
- `residuals` holds the measurement times (h) and measurements (nM).

### Effects
Write the plot to `path` and return `nothing`. The inputs are read only. File
or rendering errors propagate to the caller.
"""
function write_plot(
    path::AbstractString,
    baseline::MyReporterTrajectoryModel,
    feedback::MyReporterTrajectoryModel,
    residuals::NamedTuple,
)::Nothing
    # Draw the baseline first, then a dashed curve for the feedback variant and its measurements -
    figure = plot(baseline.time, baseline.reporter;
        label="Baseline", linewidth=2, xlabel="Time (h)", ylabel="Reporter (nM)",
        title="Cell-free reporter trajectories", legend=:topright, size=(700, 420))
    plot!(figure, feedback.time, feedback.reporter; label="Feedback, fitted", linewidth=2, linestyle=:dash)
    scatter!(figure, residuals.time, residuals.measured; label="Feedback, measured", markersize=3)
    savefig(figure, path)
    return nothing
end

"""
    write_demo_report(io::IO, demo::NamedTuple) -> Nothing

Append the fit, the reporter peaks, and the zero-order hold comparison to the
Markdown report.

### Arguments
- `io` is the stream for `Report.md` in the results directory.
- `demo` is the output of `run_demo`.

### Effects
Write the fitted values, the sampled peaks (nM) and their times (h), the
comparison table, and links to the tables and plot. Return `nothing`. Write
errors propagate.
"""
function write_demo_report(io::IO, demo::NamedTuple)::Nothing
    println(io, "\n## Demo\n")
    @printf(io, "Fitted edge, protein Y represses gene X: dG = %.4f kJ/mol, K = %.2f nM, final loss %.6g.\n",
            demo.fit.dG, demo.fit.K, demo.fit.loss)
    println(io, "\n| Circuit | Peak reporter (nM) | Time of peak (h) |")
    println(io, "| --- | ---: | ---: |")
    # Use the index of the largest sampled concentration to recover its time -
    for (name, trace) in (("Baseline", demo.baseline), ("Feedback", demo.feedback))
        peak, index = findmax(trace.reporter)
        @printf(io, "| %s | %.4f | %.2f |\n", name, peak, trace.time[index])
    end
    println(io, "\nLargest reporter difference between the zero-order hold and Tsit5, at every half hour:\n")
    println(io, "| Zero-order hold step (h) | Baseline (nM) | Feedback (nM) |")
    println(io, "| ---: | ---: | ---: |")
    for row in demo.comparison
        @printf(io, "| %.3f | %.4f | %.4f |\n", row.step, row.baseline, row.feedback)
    end
    # Only CHEME 5800 with a text front end compiles two descriptions of the feedback circuit -
    if demo.difference !== nothing
        @printf(io, "\nLargest reporter difference between the text and TOML descriptions of the feedback circuit: %.8g nM.\n", demo.difference)
    end
    println(io, "\n[Reporter data](reporter.csv) · [Residuals](residuals.csv) · [Reporter plot](reporter.svg) · [Fitted parameters](parameters-fitted.toml)")
    return nothing
end
