#
# The positive control of `helpers/quiet_solver_warnings.jl`: its `QuietLogger` counts the messages
# of `GeometricIntegratorsBase`, passes the first one on with a `caller` field, and passes the
# messages of other modules on uncounted. Without it, a filter on a module that no longer warns
# would leave every file's zero-count assertion passing on a count that cannot rise.
#
# The file provokes counted messages on purpose, so it has no zero-count footer of its own. Its
# counts stay in its own `COUNTS`, because each test file includes the helper into a module of its
# own.
#

using SafeTestsets
using Test

include("../helpers/quiet_solver_warnings.jl")
current_test_file!("integration/quiet_solver_warnings.jl")

module QuietSolverWarningsTests

using ChargedParticleDynamics.GuidingCenter4d.SolovevIterXpoint
using GeometricIntegrators
using Logging
using Test
using ..QuietSolverWarnings

export short_problem, quiet_run, counted

# A short run of a nonlinear field: four steps of the 4D guiding centre.
function short_problem()
    odeproblem(initial_conditions_trapped(); timespan = (0.0, 4.0), timestep = 1.0)
end

"The result of `f()` and the records that reach the parent logger, `f` run under the filter."
function quiet_run(f)
    parent = Test.TestLogger(; min_level = Logging.Debug)
    result = with_logger(f, QuietSolverWarnings.QuietLogger(parent))
    return result, parent.logs
end

counted() = suppressed_warning_count()

end

@safetestset "A capped run is counted, and its first message reaches the log with its caller     " begin
    using GeometricIntegrators
    using Logging
    using Test
    using ..QuietSolverWarningsTests

    before = counted()
    # One Newton iteration at `f_abstol = 0` cannot meet the tolerance on this nonlinear field, so
    # every step reaches the iteration cap.
    sol, logs = quiet_run(() -> integrate(short_problem(), Gauss(2); f_abstol = 0.0,
        max_iterations = 1))

    @test Symbol(sol.retcode) === :MaxIters
    @test counted() - before ≥ 1
    @test length(logs) == 1
    record = only(logs)
    @test record.level == Logging.Warn
    @test nameof(record._module) === :GeometricIntegratorsBase
    @test occursin(r"^GeometricSolvers returned MAXITERS", record.message)
    @test haskey(record.kwargs, :caller)
end

@safetestset "A warning of another module passes uncounted, and a healthy run stays quiet       " begin
    using GeometricIntegrators
    using Logging
    using Test
    using ..QuietSolverWarningsTests

    before = counted()
    _, logs = quiet_run(() -> @warn "a warning of the test file")

    @test counted() == before
    @test length(logs) == 1
    record = only(logs)
    @test record.level == Logging.Warn
    @test record.message == "a warning of the test file"
    @test record._module === @__MODULE__

    sol, logs = quiet_run(() -> integrate(short_problem(), Gauss(2); f_abstol = 1E-12,
        max_iterations = 50))

    @test Symbol(sol.retcode) === :Success
    @test counted() == before
    @test isempty(logs)
end
