#
# Count the nonlinear-solver warnings the test suite provokes, per test file, and keep all but the
# first of each file out of the log. There should be none, and each test file asserts it at its end.
#
# The run loop of `GeometricIntegratorsBase` 0.8 warns, from its own module, when a step's nonlinear
# solve fails: at the failures 1, 2, 4, 8, … of a run for a solve that reaches `max_iterations`,
# stalls or fails its line search, naming the code, the step, the iterations and the residual norm;
# and once for a non-finite or singular solve or a NaN in the solution, which end the run. Its
# Hermite extrapolation warns from the same module when two points of its history are identical.
# Every such message below `Error` is counted per test file, and each test file then *asserts* that
# its count is zero. The first message of a test file reaches the log with a `caller` field, the
# test-file lines that led to it, so that a failing count names the solve that warned; the rest are
# dropped. The suppression is what keeps a regression from flooding the log on its way to failing
# that assertion.
#
# That assertion is the point, and it rests on the run loop: a step whose solve converges is
# silent, and a step whose solve fails says so, naming the residual it achieved. Anything that
# appears is therefore attributable, and a file that starts warning is a real change rather than
# noise — a tolerance that has slipped below a residual floor, or a step at which the integrators
# no longer converge. `integration/quiet_solver_warnings.jl` checks that the filter catches these
# messages and passes on those of other modules.
#
# `GeometricIntegratorsBase` is not a direct dependency of this environment — it reaches the suite
# through `GeometricIntegrators` — so its messages are identified by the name of the module they
# originate from rather than by importing it.
#
# ## Why the count is zero, and what would make it rise again
#
# Three things keep it there, and each is a place a regression could appear.
#
# `GeometricIntegratorsBase` scales its default tolerance with the stage system,
# `f_abstol = max(8, solversize(method, problem)) * eps(datatype(problem))`. That is what keeps the
# calls which deliberately pass no options at all — `integrate(prob, Gauss(2))` in
# `integration/structure.jl` and the three in `Plots.jl` — quiet while still exercising the library
# defaults.
#
# Every equilibrium declares a step at which its own model integrates. Where one does not, the
# solver reaches its iteration cap on a large fraction of steps; `GuidingCenter4d`'s and
# `PauliParticle3d`'s `TokamakSmallCartesian` are the two that are easiest to get wrong, both being
# unusable at `Δt = 500`.
#
# The 4D variational problems are integrated with `SymmetricProjection(VPRKGauss(2))`. Plain
# `VPRKGauss(2)` does not control the parasitic mode of the degenerate discretisation, and a solve
# asked to continue a trajectory that has left the device caps rather than converges. See
# `GuidingCenter4d.jl` and `docs/src/findings.md`.
#
# The count is per *run*, not per session: `quiet_solver_warnings!` resets it and is idempotent, so
# re-running a test file in a live session starts from zero rather than inheriting the previous
# run's counts and failing the assertion spuriously.
#
# Each test file runs in a module of its own (`@safetestset`), includes this file there, and so has
# a `QuietSolverWarnings` of its own. `quiet_solver_warnings!` therefore replaces a `QuietLogger`
# that an earlier file installed, recognised by its type name, rather than nesting a second one.
#
# This is deliberately not a way of hiding failures: the tests assert that `integrate` returns a
# solution, which is unaffected by the warnings. Note also that the converse does not hold — an
# orbit can be lost with the solver perfectly quiet — so silence here is a necessary condition for a
# healthy suite, not a sufficient one.
#
module QuietSolverWarnings

using Logging

export quiet_solver_warnings!, suppressed_warning_count, suppressed_warning_counts
export current_test_file!

const QUIET_MODULES = (:GeometricIntegratorsBase,)
const TEST_DIR = dirname(@__DIR__)
const COUNTS = Dict{String, Int}()
const CURRENT = Ref("<startup>")

struct QuietLogger{L <: AbstractLogger} <: AbstractLogger
    parent::L
end

# `shouldlog` returns `true` for the quiet modules so that `handle_message` is reached; it counts
# the record there and passes on only the first of each test file. Counting cannot be done here,
# because `shouldlog` is consulted once per *call site* for loggers that cache it, whereas
# `handle_message` runs once per message.
function Logging.shouldlog(logger::QuietLogger, level, _module, group, id)
    level < Logging.Error && nameof(_module) ∈ QUIET_MODULES && return true
    Logging.shouldlog(logger.parent, level, _module, group, id)
end

Logging.min_enabled_level(logger::QuietLogger) = Logging.min_enabled_level(logger.parent)
Logging.catch_exceptions(logger::QuietLogger) = Logging.catch_exceptions(logger.parent)

function Logging.handle_message(logger::QuietLogger, level, message, _module, group, id,
        file, line; kwargs...)
    if level < Logging.Error && nameof(_module) ∈ QUIET_MODULES
        n = COUNTS[CURRENT[]] = get(COUNTS, CURRENT[], 0) + 1
        n == 1 || return nothing
        # The message names the step and the residual; the frames in the test files name the
        # call that reached it.
        caller = [relpath(String(fr.file), TEST_DIR) * ":" * string(fr.line)
                  for fr in stacktrace()
                  if startswith(String(fr.file), TEST_DIR) && String(fr.file) != @__FILE__]
        return Logging.handle_message(
            logger.parent, level, message, _module, group, id, file, line; kwargs..., caller)
    end
    Logging.handle_message(
        logger.parent, level, message, _module, group, id, file, line; kwargs...)
end

# Installing resets the counters and is idempotent, so that re-running a test file in a live
# session starts from zero instead of carrying the previous run's counts into the assertion, and
# does not nest a second `QuietLogger` around the first — its own or another test file's,
# recognised by its type name. (Re-`include`ing *this* file into the same module is not the case
# being handled: that replaces the module, and the `using` below then fails on an ambiguous
# binding before any of this is reached.)
function quiet_solver_warnings!()
    empty!(COUNTS)
    CURRENT[] = "<startup>"
    logger = global_logger()
    logger isa QuietLogger && return logger
    while nameof(typeof(logger)) === :QuietLogger
        logger = logger.parent
    end
    global_logger(QuietLogger(logger))
end

"""Attribute subsequent counted messages to test file `f`."""
current_test_file!(f) = (CURRENT[] = f)

"""Counted messages per test file, the first one that reaches the log included."""
suppressed_warning_counts() = COUNTS

"""Total number of counted messages, over all test files."""
suppressed_warning_count() = sum(values(COUNTS); init = 0)

end

using .QuietSolverWarnings
