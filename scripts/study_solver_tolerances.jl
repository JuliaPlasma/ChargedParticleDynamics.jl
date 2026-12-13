#
# Which absolute tolerance can the nonlinear solve of each model reach, and what does one below
# its reach cost?
#
# GeometricSolvers stops a solve once the residual norm is at most
#
#     max(f_abstol, f_reltol * ‖F(x₀)‖)
#
# with `F(x₀)` the residual of the initial guess. `GeometricIntegratorsBase.default_options` sets
# `f_reltol = 0`, so `f_abstol` alone ends a solve, and a solve whose residual cannot fall below
# `f_abstol` runs to `max_iterations` (100 by default).
#
#   * The residual of the 4D guiding centre carries the momentum equation p = ϑ(q), and ‖ϑ‖ ≈ 15 in
#     an ITER-scale field, so no residual can be driven below `‖ϑ‖ eps ≈ 3.3E-15`. Section 1
#     tabulates that floor for each equilibrium.
#
#   * Section 2 sweeps `f_abstol` and `f_reltol` on three workloads: one above its floor at
#     `f_abstol = 1E-15`, and two below it.
#
# Section 3 measures the per-step cost of each model, formulation and integrator at the tolerance
# of the test suite.
#
# See the comment on `options` in `test/GuidingCenter3d.jl`.
#
# Run with:  julia --project=scripts scripts/study_solver_tolerances.jl
#

using ChargedParticleDynamics
using ElectromagneticFields: A♭, b♭
using GeometricIntegrators
import GeometricSolvers
using LinearAlgebra
using Printf

const GC3 = ChargedParticleDynamics.GuidingCenter3d
const GC4 = ChargedParticleDynamics.GuidingCenter4d
const P3 = ChargedParticleDynamics.PauliParticle3d

# The tolerance the test suite settled on, for reference in the tables below.
const F_ABSTOL = 1E-12

mean(x) = isempty(x) ? 0.0 : sum(x) / length(x)

# ---------------------------------------------------------------------------------------------
# The status of every step, from the callback of `integrate`.
#
# `integrate` calls `callback(run, n, status)` after each step that it copies into the solution, and
# `status` is the `GeometricSolvers.SolverStatus` of that step's solve: `status.iterations` is the
# work the step cost, and `status.code == MAXITERS` marks a step that reached `max_iterations`.
# ---------------------------------------------------------------------------------------------

"""
    StepLog()

The iteration count and the return code of each step of a run, collected by calling the log as the
`callback` of `integrate`.
"""
struct StepLog
    iterations::Vector{Int}
    codes::Vector{GeometricSolvers.ReturnCode}
end

StepLog() = StepLog(Int[], GeometricSolvers.ReturnCode[])

function (log::StepLog)(run, n, status)
    push!(log.iterations, Int(status.iterations))
    push!(log.codes, status.code)
    nothing
end

"""
    solver_work(problem, method; options...)

Integrate `problem` once and return the per-step cost together with the Newton iteration statistics
behind it. A first integration is discarded so that compilation does not land in the timing.
"""
function solver_work(problem, method; kwargs...)
    nsteps = GeometricIntegrators.GeometricBase.ntime(problem)
    integrate(problem, method; callback = StepLog(), kwargs...)
    log = StepLog()
    elapsed = @elapsed sol = integrate(problem, method; callback = log, kwargs...)
    # a `NONFINITE` or `SINGULAR` step ends the run, which then has no per-step cost
    sol.stats.naccept == nsteps ||
        error("the run ended at step $(sol.stats.naccept + 1) of $(nsteps)")
    its = log.iterations
    (ms_per_step = elapsed / nsteps * 1E3,
        nsteps = nsteps,
        mean_iterations = mean(its),
        peak_iterations = isempty(its) ? 0 : maximum(its),
        capped_steps = count(==(GeometricSolvers.MAXITERS), log.codes))
end

# ---------------------------------------------------------------------------------------------
# 1. Magnitudes entering the residual, and the round-off floor they imply
# ---------------------------------------------------------------------------------------------

const SCALE_CASES = (("GC4d", GC4.SolovevIterXpoint),
    ("GC4d", GC4.SolovevIter),
    ("GC4d", GC4.SolovevSymmetricField),
    ("GC4d", GC4.TokamakIterCylindrical),
    ("GC4d", GC4.TokamakMediumCartesian),
    ("GC4d", GC4.TokamakSmallCartesian),
    ("Pauli3d", P3.SolovevIter),
    ("Pauli3d", P3.SolovevIterXpoint),
    ("Pauli3d", P3.TokamakIterCylindrical))

"""
    residual_scale(family, M)

The magnitude of the momentum appearing in the residual at `M`'s shipped
`initial_conditions_barely_passing`. For the 4D guiding centre that is the one-form ϑ = A + u b
evaluated at q₀; for the Pauli model the momentum p₀ is supplied directly. Returns `nothing` if the
equilibrium does not ship that initial condition.
"""
function residual_scale(family, M)
    isdefined(M, :initial_conditions_barely_passing) || return nothing
    ic = M.initial_conditions_barely_passing()

    if family == "GC4d"
        q = ic[1]
        x, u = q[1:3], q[4]
        A = A♭(M.FIELD, 0.0, x)
        b = b♭(M.FIELD, 0.0, x)
        return (x = x, normA = norm(A), normp = norm(A .+ u .* b), what = "‖ϑ‖")
    else
        q, p = ic[1], ic[2]
        A = A♭(M.FIELD, 0.0, q)
        return (x = q, normA = norm(A), normp = norm(p), what = "‖p‖")
    end
end

function residual_scales()
    println("""
    1. Magnitudes entering the residual
    ===================================

    Evaluated at each equilibrium's shipped `initial_conditions_barely_passing`. Note that the
    Solov'ev modules work in coordinates normalised by R₀, so their q₀ is ~0.4 rather than 2.5.

    An *absolute* tolerance below the last column is unreachable for a residual of that magnitude.
    """)

    @printf("  %-8s %-26s %-20s %10s %12s %12s  %s\n",
        "family", "equilibrium", "q₀", "‖A‖", "‖ϑ‖ or ‖p‖", "·eps", "f_abstol=1E-15")

    for (family, M) in SCALE_CASES
        s = residual_scale(family, M)
        s === nothing && continue
        floor = s.normp * eps(Float64)
        @printf("  %-8s %-26s %-20s %10.4g %12.4g %12.3e  %s\n",
            family, string(nameof(M)), string(round.(s.x; digits = 3)),
            s.normA, s.normp, floor, floor < 1E-15 ? "reachable" : "UNREACHABLE")
    end

    println("""

    For the 4D guiding centre, the ITER-like Solov'ev equilibria and `TokamakIterCylindrical` all
    sit above 1E-15 because ‖A‖ ~ B₀R₀² and ITER has B₀ = 5.3, R₀ = 6.2, while the medium and
    small tokamaks sit comfortably below it. The Pauli rows sit below it too: their momentum is
    small, whatever the size of A.

    `SolovevSymmetricField` is by far the worst at ‖ϑ‖ ≈ 256, and its difficulty is a step-size
    limit rather than a tolerance one. `Gauss(2)` on its `odeproblem`, 100 steps at
    f_abstol = 1E-12:
    """)

    M = GC4.SolovevSymmetricField
    @printf("    %8s %12s %14s\n", "Δt", "mean iters", "steps at cap")
    for Δt in (1E2, M.DEFAULT_TIMESTEP)
        problem = M.odeproblem(M.initial_conditions_barely_passing();
            timespan = (0.0, 100Δt), timestep = Δt)
        log = StepLog()
        integrate(problem, Gauss(2); f_abstol = F_ABSTOL, callback = log)
        @printf("    %8.0e %12.1f %10d/%d\n", Δt, mean(log.iterations),
            count(==(GeometricSolvers.MAXITERS), log.codes), length(log.codes))
    end

    println("""

    So the floor of this table rules out simply dropping the `options` from the test suite.
    `GeometricIntegratorsBase.default_options` scales its tolerance with the stage system,
    `f_abstol = max(8, solversize(method, problem)) * eps(datatype(problem))`, which is 1.8E-15 for
    the 4D guiding centre and Pauli solves and 2.7E-15 for the 3D `hodeproblem` — both still below
    the 4D guiding centre's ITER floor.""")
end

# ---------------------------------------------------------------------------------------------
# 2. Which knob is responsible
# ---------------------------------------------------------------------------------------------

# (label, options) — `f_reltol` unset means it keeps the `GeometricIntegratorsBase` default of 0.
const TOLERANCE_SETTINGS = (
    ("f_abstol=1E-15, f_reltol=1E-15", (f_abstol = 1E-15, f_reltol = 1E-15)),
    ("f_abstol=1E-15, f_reltol=√eps", (f_abstol = 1E-15, f_reltol = sqrt(eps()))),
    ("f_abstol=1E-15", (f_abstol = 1E-15,)),
    ("f_abstol=1E-14", (f_abstol = 1E-14,)),
    ("f_abstol=1E-12", (f_abstol = 1E-12,)),
    ("f_abstol=1E-12, f_reltol=1E-12", (f_abstol = 1E-12, f_reltol = 1E-12)))

const SWEEP_CASES = (
    ("GC4d SolovevIterXpoint iode",
        () -> GC4.SolovevIterXpoint.iodeproblem(
            GC4.SolovevIterXpoint.initial_conditions_barely_passing();
            timespan = (0.0, 20.0), timestep = 0.1), VPRKGauss(2)),
    ("Pauli3d SolovevIter iode",
        () -> P3.SolovevIter.iodeproblem(
            P3.SolovevIter.initial_conditions_barely_passing();
            timespan = (0.0, 20.0), timestep = 0.1), VPRKGauss(2)),
    ("GC4d TokamakMediumCartesian iode",
        () -> GC4.TokamakMediumCartesian.iodeproblem(
            GC4.TokamakMediumCartesian.initial_conditions_barely_passing();
            timespan = (0.0, 20.0), timestep = 0.1), VPRKGauss(2)))

function tolerance_sweep()
    println("""


    2. Which knob is responsible
    ============================
    """)

    for (label, makeproblem, method) in SWEEP_CASES
        println("  $label")
        @printf("    %-34s %12s %12s %10s %14s\n",
            "setting", "ms/step", "mean iters", "peak", "steps at cap")
        for (setting, opts) in TOLERANCE_SETTINGS
            try
                w = solver_work(makeproblem(), method; opts...)
                @printf("    %-34s %12.3f %12.1f %10d %10d/%d\n",
                    setting, w.ms_per_step, w.mean_iterations, w.peak_iterations,
                    w.capped_steps, w.nsteps)
            catch e
                @printf("    %-34s %s\n", setting, sprint(showerror, e))
            end
        end
        println()
    end

    println("""    The 4D guiding centre degrades at `f_abstol = 1E-15` whatever `f_reltol` is, and recovers
    between 1E-15 and 1E-14 — exactly where section 1 puts its floor. Below the floor a solve does
    not stall out: it runs to `max_iterations` on a large share of the steps, so a tolerance below
    the floor multiplies the cost per step. `f_reltol = √eps` does not help it, because the relative
    bound `f_reltol ‖F(x₀)‖` lies below the floor when the initial guess is good.

    The Pauli model and the medium tokamak sit above their floors at every setting. Below 1E-14 the
    Pauli model takes about one more iteration per step and the medium tokamak about 0.2 more, and
    `f_reltol = √eps` saves them, because their relative bound lies above 1E-15.

    `f_abstol = 1E-12` with `f_reltol` at its default of 0 is comfortable for all three, and is what
    the test suite uses.""")
end

# ---------------------------------------------------------------------------------------------
# 3. Per-step cost by model, formulation and integrator
# ---------------------------------------------------------------------------------------------

const COST_CASES = (
    ("GC3d SolovevIterXpoint hodeproblem +extrapolation",
        () -> GC3.SolovevIterXpoint.hodeproblem(
            GC3.SolovevIterXpoint.initial_conditions_barely_passing();
            timespan = (0.0, 10.0), timestep = 0.1), PartitionedGauss(2),
        (initialguess = MidpointExtrapolation(5),)),
    ("GC3d SolovevIterXpoint hodeproblem",
        () -> GC3.SolovevIterXpoint.hodeproblem(
            GC3.SolovevIterXpoint.initial_conditions_barely_passing();
            timespan = (0.0, 10.0), timestep = 0.1), PartitionedGauss(2), NamedTuple()),
    ("GC3d TokamakMediumCartesian hodeproblem +extrapolation",
        () -> GC3.TokamakMediumCartesian.hodeproblem(
            GC3.TokamakMediumCartesian.initial_conditions_barely_passing();
            timespan = (0.0, 10.0), timestep = 0.1), PartitionedGauss(2),
        (initialguess = MidpointExtrapolation(5),)),
    ("GC3d TokamakMediumCartesian hodeproblem",
        () -> GC3.TokamakMediumCartesian.hodeproblem(
            GC3.TokamakMediumCartesian.initial_conditions_barely_passing();
            timespan = (0.0, 10.0), timestep = 0.1), PartitionedGauss(2), NamedTuple()),
    ("GC4d SolovevIterXpoint ode",
        () -> GC4.SolovevIterXpoint.odeproblem(
            GC4.SolovevIterXpoint.initial_conditions_barely_passing();
            timespan = (0.0, 200.0), timestep = 1.0), Gauss(2), NamedTuple()),
    ("GC4d SolovevIterXpoint iode",
        () -> GC4.SolovevIterXpoint.iodeproblem(
            GC4.SolovevIterXpoint.initial_conditions_barely_passing();
            timespan = (0.0, 20.0), timestep = 0.1), VPRKGauss(2), NamedTuple()),
    ("Pauli3d SolovevIter hodeproblem",
        () -> P3.SolovevIter.hodeproblem(
            P3.SolovevIter.initial_conditions_barely_passing();
            timespan = (0.0, 10.0), timestep = 0.1), PartitionedGauss(2), NamedTuple()),
    ("Pauli3d SolovevIter iode",
        () -> P3.SolovevIter.iodeproblem(
            P3.SolovevIter.initial_conditions_barely_passing();
            timespan = (0.0, 10.0), timestep = 0.1), VPRKGauss(2), NamedTuple()))

function step_costs()
    println("""


    3. Per-step cost at the tolerance the suite now uses (f_abstol = $(F_ABSTOL))
    ============================================================================
    """)

    @printf("    %-50s %12s %12s\n", "workload", "ms/step", "mean iters")
    for (label, makeproblem, method, extra) in COST_CASES
        try
            w = solver_work(makeproblem(), method; f_abstol = F_ABSTOL, extra...)
            @printf("    %-50s %12.3f %12.1f\n", label, w.ms_per_step, w.mean_iterations)
        catch e
            @printf("    %-50s %s\n", label, first(sprint(showerror, e), 40))
        end
    end

    println("""

    Once the tolerance is sound, the remaining spread has nothing to do with ITER: Newton converges
    in one or two iterations on every row. On the 3D `hodeproblem`, `MidpointExtrapolation(5)` as
    the initial guess costs more than the solve itself, about six times the step with the default
    initial guess, and it buys no iteration. Without it, the 3D `hodeproblem` costs 1.1 to 1.5 times
    the Pauli `hodeproblem`.

    The cost is not nested ForwardDiff over the second derivatives of the Hamiltonian: `hodeproblem`
    never evaluates one, and only `hodeproblem_canonical` does. Each right-hand side evaluates the
    field tensors it reads once per call, into a `FieldPoint` (see `ChargedParticleDynamics.FieldPoints`),
    so the per-step cost is the number of right-hand side evaluations times the arithmetic of the
    formulation on that point.""")
end

function main()
    residual_scales()
    tolerance_sweep()
    step_costs()
end

main()
