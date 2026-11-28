# Cell-free model and input files

The teaching model uses the balances and the kinetic limits of Adhikari et al.
(2020). Concentrations are in nM and time is in hours. Gene `j` has an mRNA
concentration `m` and a protein concentration `p`, and each one has a balance.

    dm/dt = r_X * u - theta_m * m
    dp/dt = r_L * w - theta_p * p

Transcription is the transcription limit `r_X` times the control variable `u`,
and translation is the translation limit `r_L` times the translation control
`w`. The two rate constants `theta_m` and `theta_p` give first-order
degradation. A cell-free reaction does not grow, so nothing dilutes.
[Adhikari et al. (2020)](https://doi.org/10.3389/fbioe.2020.539081)

## The kinetic limits

The transcription limit is the gene's transcription rate with its promoter
always active. The translation limit saturates as mRNA rises.

    r_X = Vmax_X * G / (tau_X * K_X + (1 + tau_X) * G + O_X)
    r_L = Vmax_L * m / (tau_L * K_L + (1 + tau_L) * m + O_L)

In these limits, `G` is the gene concentration, `K_X` and `K_L` are the saturation constants,
and `tau_X` and `tau_L` are time constants that compare the time to start
with the time to finish. The model generation system derives the four
per-gene values from the shared reaction values, which include the two
characteristic lengths, and the gene's two lengths.

    Vmax_X = rnap_concentration * (3600 * transcription_elongation_rate) / characteristic_length_of_gene_in_nt * (characteristic_length_of_gene_in_nt / length_of_gene_in_nt)
    tau_X  = (transcription_elongation_rate / characteristic_length_of_gene_in_nt) * transcription_initiation_time_constant
    Vmax_L = average_polysome_number * ribosome_concentration * (3600 * translation_elongation_rate) / characteristic_length_of_protein_in_aa * (characteristic_length_of_protein_in_aa / length_of_protein_in_aa)
    tau_L  = (translation_elongation_rate / characteristic_length_of_protein_in_aa) * translation_initiation_time_constant

The maximum rates and the time constants are computed at the characteristic
lengths, and every gene has the same time constants. The length factor, the
characteristic length divided by the actual length, corrects each maximum rate. A longer gene has a smaller maximum
transcription rate, and a longer protein has a smaller maximum translation rate.

The terms `O_X` and `O_L` describe how the other genes draw on the same
polymerase and the same ribosomes. Each has one contribution per other gene
`i`, written here for gene `j`.

    O_X = sum over i != j of (K_X * tau_X,j) / (K_X * tau_X,i) * (1 + tau_X,i) * G_i
    O_L = sum over i != j of (K_L * tau_L,j) / (K_L * tau_L,i) * (1 + tau_L,i) * m_i

The term `O_X` does not change during a run, because the gene concentrations
do not change. The term `O_L` changes, because the mRNA concentrations change.
The paper neglects both terms
for its own circuits; this model keeps them. A one-gene circuit has no other
gene, so both terms are zero.

## The control variables

A promoter state is one arrangement of proteins bound to a gene's promoter.
The empty promoter is the reference state: it never transcribes and its
weight is `1`. Every other state is listed, and each one has a weight.

    W = exp(-dG / (R * T))

Here `dG` is the Gibbs energy of the state relative to the empty promoter
(kJ/mol), `R` is the gas constant, and `T` is the temperature. A state that
binds a regulator is occupied in proportion to that regulator's protein
concentration `a`.

    f = a^n / (K^n + a^n)

Here `K` is the half-binding level and `n` is the binding order. The weight of a
listed state is `W` times the bound fraction of each regulator bound in it.
The control variable adds up the states that transcribe and divides by all of
them plus the reference state.

    u = (the sum of the active state weights) / (1 + the sum of all state weights)

Every gene has a leak state, which transcribes with nothing bound. An
activating edge gives an active state, and a repressing edge gives an
inactive one, which counts only in the denominator. The translation control
is the fraction of the reaction's translation activity that remains, which
falls by half over each translation half-life.

    w = 2^(-t / translation_half_life)

The supplied `weight` function computes the weight of one state and the
supplied `control` function computes `u` from a gene's promoter states. The
supplied `kinetics`, `txlimit`, and `tlconstants` functions compute the values
of the two limits.
[Adhikari et al. (2020)](https://doi.org/10.3389/fbioe.2020.539081)

## The state-space form and the zero-order hold

Translation is the gene's own mRNA times a rate per unit of mRNA,

    r_L * w = k_L * w * m,    k_L = Vmax_L / (tau_L * K_L + (1 + tau_L) * m + O_L)

so the balances of all genes can be written exactly in state-space form, with
the state `x = [m_1, ..., m_N, p_1, ..., p_N]` and the control variables
`u = [u_1, ..., u_N]` as the input.

    dx/dt = A(x, t) x + B u

The state matrix `A(x, t)` is `2N x 2N`. It has `-theta_m` of gene `j` at row `j`, column `j`,
`-theta_p` of gene `j` at row `N + j`, column `N + j`, and `k_L * w` of gene
`j` at row `N + j`, column `j`; every other entry is zero. The input matrix `B` is `2N x N`,
with the transcription limit `r_X` of gene `j` at row `j`, column `j`, and
zeros elsewhere. Nothing is linearized: the values of `k_L` and `w` depend on the state and
the time, so `A` changes as the run goes on, and the regulation stays inside
the control variables.

The zero-order hold holds `A` and `u` at their values at the start of each
step of length `dt` and solves the held system exactly over the step.

    A_k = A(x_k, t_k),    u_k = u(x_k)
    Abar = exp(A_k * dt),    Bbar = A_k^-1 * (Abar - I) * B
    x_(k+1) = Abar * x_k + Bbar * u_k

The matrix `A_k` is invertible because every decay constant is greater than
zero. The supplied `txlimit(...)` and `tlconstants(...)` functions give `r_X`
and the parts of `k_L`.

## The input files

- The circuit TOML declares an ordered array of gene names, a reporter
  name, and zero or more `[[edges]]` tables. Each edge names a source gene,
  a target gene, and an effect, either `activates` or `represses`.
- The parameter TOML has a `[parameters]` table of the values every gene
  shares, one `[genes.NAME]` table per gene, and one `[[edges]]` table per
  parameterized edge. The model generation system finds the parameters of an
  edge by its source, target, and effect. One parameter file can cover several
  circuit variants. For example, `parameters.toml` also has the parameters of
  the edge in which protein R represses gene R, which Question 4 adds. The
  edge in which protein Y represses gene X holds untuned starting values;
  Part 3 fits its `dG` and `K` to the measurements.
- `run.toml` sets the duration, the time step, the zero-order hold steps
  that the demo compares with Tsit5 (`comparison_steps`), and optional
  initial concentrations in an `[initial]` table. The state labels are
  `m_NAME` and `p_NAME`.
- `estimation.toml` holds the settings of simulated annealing in an
  `[annealing]` table and names the edge that Part 3 fits in a `[fit]`
  table, with the lower and upper bounds of its `dG` (kJ/mol) and `K` (nM).
  The starting values of that edge are the ones in `parameters.toml`.
- `measurements.csv` holds the plate reader's measurements of reporter R in
  the feedback circuit, `time_h,reporter_nM`, every 0.2 h from 0.2 h to 8 h.
  The data are synthetic: they come from the model with values of the
  Y-represses-X edge that the practicum does not give you, plus noise whose
  standard deviation is 3% of the signal, as a plate reader's would be.
- `reporter.toml` isolates the two balances of one gene. The baseline and
  feedback circuits share the same genes, parameters, and run settings. The
  feedback circuit adds one repressive edge.
- `reference.csv` holds reporter values of the two circuits at the shipped
  parameter values, from a separate implementation of the equations with a
  much smaller integration step.

## Units, ranges, and sources

Every value comes from Table 1 of Adhikari et al. (2020) unless the comment
in the file says otherwise. The reactions in that study ran at 29 °C.

| Parameter | Unit and valid range |
| --- | --- |
| `temperature` | K, greater than zero |
| `rnap_concentration`, `ribosome_concentration` | nM, greater than zero |
| `transcription_elongation_rate` | nt per second, greater than zero |
| `translation_elongation_rate` | aa per second, greater than zero |
| `transcription_initiation_time_constant`, `translation_initiation_time_constant` | Seconds, greater than zero |
| `transcription_saturation_constant`, `translation_saturation_constant` | nM, greater than zero |
| `average_polysome_number` | Dimensionless, greater than zero |
| `characteristic_length_of_gene_in_nt` | Nucleotides, greater than zero |
| `characteristic_length_of_protein_in_aa` | Amino acids, greater than zero |
| `translation_half_life` | Hours, greater than zero |
| `gene_concentration` | nM, greater than zero |
| `length_of_gene_in_nt` | Nucleotides, greater than zero |
| `length_of_protein_in_aa` | Amino acids, greater than zero |
| `leak_dG`, `dG` | kJ per mole, any finite value |
| `mrna_decay`, `protein_decay` | Per hour, greater than zero |
| `K` | nM, greater than zero |
| `n` | Dimensionless, greater than zero |

A Gibbs energy is negative for a state more likely than the empty promoter,
so it is the one field that may be below zero. Every other numerical
parameter must be finite and greater than zero. A circuit has at most one
edge per ordered pair of genes.

The `control` function takes the protein block of the state vector and a
tuple of promoter states. Each state is `(W, active, bound)`, where `bound`
is a tuple with one `(source, K, n)` tuple per regulator bound in that state.
In each of these tuples, `source` is the gene index of the regulator. Pass `()` for a state that binds
nothing.
