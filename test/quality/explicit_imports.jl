using ChargedParticleDynamics
using ExplicitImports
using Test

# Each name in an ignore tuple carries its owner in a comment.
const NON_PUBLIC_IMPORTS = (
    :crossproduct,  # ElectromagneticFields
)

const EXT_NON_PUBLIC_IMPORTS = (
    :plot_components_figure,             # ChargedParticleDynamics
    :plot_fieldlines_figure,             # ChargedParticleDynamics
    :plot_poloidal_figure,               # ChargedParticleDynamics
    :plot_trajectory_3d_figure,          # ChargedParticleDynamics
    :plot_trajectory_projection_figure  # ChargedParticleDynamics
)

# `test_explicit_imports(ChargedParticleDynamics)` walks any extension already loaded in the
# worker process (e.g. under `ParallelTestRunner` worker reuse), so merge `EXT_NON_PUBLIC_IMPORTS`.
# `no_implicit_imports` is disabled while `ChargedParticleDynamics` uses implicit imports.
test_explicit_imports(ChargedParticleDynamics;
    no_implicit_imports = false,
    all_explicit_imports_are_public = (;
        ignore = (NON_PUBLIC_IMPORTS..., EXT_NON_PUBLIC_IMPORTS...)))

using CairoMakie
using LaTeXStrings

const PLOTS_EXT = Base.get_extension(ChargedParticleDynamics, :ChargedParticlePlots)
@test PLOTS_EXT isa Module
# `no_implicit_imports` is disabled while `ChargedParticlePlots` uses implicit imports.
test_explicit_imports(PLOTS_EXT;
    no_implicit_imports = false,
    all_explicit_imports_are_public = (; ignore = EXT_NON_PUBLIC_IMPORTS))
