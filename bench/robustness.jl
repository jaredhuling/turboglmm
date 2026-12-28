# Fits the data sets that robustness.R has written with MixedModels.jl (default settings, one thread).
#   julia --project=<environment with MixedModels, CSV, DataFrames> bench/robustness.jl <output folder>
using MixedModels, CSV, DataFrames, LinearAlgebra; BLAS.set_num_threads(1)
dir = ARGS[1]; index = CSV.read(joinpath(dir, "index.csv"), DataFrame)
formulas = Dict("y ~ x + z + (1 | a)" => @formula(y ~ 1 + x + z + (1 | a)), "y ~ x + z + (1 | a) + (1 | b)" => @formula(y ~ 1 + x + z + (1 | a) + (1 | b)),
                "y ~ x + z + (1 + x | a) + (1 | b)" => @formula(y ~ 1 + x + z + (1 + x | a) + (1 | b)))
out = DataFrame(seed = Int[], error = Bool[], code = String[], reported = String[], beta = String[], factors = String[], lambda = String[])
for r in eachrow(index)
    d = CSV.read(joinpath(dir, "$(r.seed).csv"), DataFrame); d.a = string.(d.a); d.b = string.(d.b); d.y = float.(d.y)
    try
        m = fit(MixedModel, formulas[r.model], d, r.family == "binomial" ? Bernoulli() : Poisson(); progress = false)
        push!(out, (r.seed, false, string(m.optsum.returnvalue), string(loglikelihood(m)), join(coef(m), " "), join(string.(fnames(m)), " "), join([join(vec(Matrix(l)), " ") for l in m.λ], ";")))
    catch
        push!(out, (r.seed, true, "", "", "", "", ""))
    end
end
CSV.write(joinpath(dir, "julia.csv"), out)
