# The models of processor.R with MixedModels.jl, one thread, shortest of five runs after a first run that includes compilation.
using MixedModels, CSV, DataFrames, LinearAlgebra, Printf
BLAS.set_num_threads(1); d = CSV.read(joinpath(ARGS[1], "insteval.csv"), DataFrame)
for v in (:s, :d, :dept, :service) d[!, v] = CSV.PooledArrays.PooledArray(string.(d[!, v])) end
gauss(f) = fit(MixedModel, f, d; REML = false, progress = false); binary(f) = fit(MixedModel, f, d, Bernoulli(); progress = false)
for (name, f, fitter) in (("intercepts", @formula(y ~ 1 + service + (1 | s) + (1 | d) + (1 | dept)), gauss),
                          ("interaction", @formula(y ~ 1 + service * dept + (1 | s) + (1 | d)), gauss),
                          ("binary", @formula(high ~ 1 + service + (1 | s) + (1 | d) + (1 | dept)), binary))
    m = fitter(f); best = minimum([(GC.gc(); @elapsed fitter(f)) for _ in 1:5])
    @printf("%-24s %-12s %8.3f s  %.4f\n", "MixedModels.jl " * string(pkgversion(MixedModels)), name, best, loglikelihood(m))
end
