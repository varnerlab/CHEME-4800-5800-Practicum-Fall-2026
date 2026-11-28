# Generated from a validated circuit description. Every number comes from the circuit model P.
const STATE_LABELS = ["m_R", "p_R"]
# REPORTER_INDEX is the position of the reporter protein in the state vector.
const REPORTER_INDEX = 2

"""
    controls!(u, x, P) -> Nothing

Write the control variable of each gene into u, from the state x (nM) and the circuit model P.
u follows gene declaration order and x follows STATE_LABELS order.
"""
function controls!(u::AbstractVector{Float64}, x::AbstractVector{Float64}, P)::Nothing
    # Regulator indices refer to genes, so take a view of only the protein block.
    proteins = view(x, 2:2)
    # Gene R: the leak state.
    u[1] = control(proteins, ((P.genes[1].leak_weight, true, ()),))
    return nothing
end
