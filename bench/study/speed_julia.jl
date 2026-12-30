# Fits the data sets written by speed_julia.R with MixedModels.jl. One thread, CPU seconds, shortest of three runs if a run takes less than
# 1.5 seconds. A first fit, which includes compilation, is not counted. Fits of a few milliseconds are repeated 20 times in each run.
using MixedModels, CSV, DataFrames, LinearAlgebra, Printf; using MixedModels.StatsModels: term
BLAS.set_num_threads(1)
cputime() = (r = zeros(Int64, 18); ccall(:uv_getrusage, Cint, (Ptr{Int64},), r); r[1] + r[2] / 1e6 + r[3] + r[4] / 1e6)
fitone(f, d, fam) = fam == "gaussian" ? fit(MixedModel, f, d; REML = true, progress = false) :
    fit(MixedModel, f, d, fam == "binomial" ? Bernoulli() : Poisson(); progress = false)
function formula(study, size)
    study in ("rows", "groups", "family") && return @formula(y ~ 1 + x1 + x2 + (1 | g))
    study in ("crossed", "shared") && return @formula(y ~ 1 + x + (1 | a) + (1 | b))
    z = [term(Symbol("z", j)) for j in 1:5]
    size == 1 ? (@formula(y ~ 1 + z1 + z2 + z3 + z4 + z5 + (1 | g))) :
        term(:y) ~ term(1) + sum(z) + (foldl(+, z[1:size-1]; init = term(1)) | term(:g))
end
dir, out = ARGS[1], ARGS[2]; version = string(pkgversion(MixedModels))
res = DataFrame(study = String[], family = String[], size = Int[], package = String[], time = Float64[], loglik = Float64[], version = String[])
files = filter(f -> endswith(f, ".csv") && count("_", f) == 2, readdir(dir))
for file in sort(files; by = f -> filesize(joinpath(dir, f)))
    study, fam, size = split(replace(file, ".csv" => ""), "_"); size = parse(Int, size)
    d = CSV.read(joinpath(dir, file), DataFrame); for v in (:g, :a, :b) hasproperty(d, v) && (d[!, v] = CSV.PooledArrays.PooledArray(string.(d[!, v]))) end # as a factor in R
    f = formula(study, size); m = nothing; best = Inf; k = nrow(d) <= 2e4 && fam == "gaussian" ? 20 : 1
    nrow(d) <= 1e5 && !(study == "crossed" && size > 1000) && fitone(f, d, fam)
    for i in 1:3
        GC.gc(); a = cputime(); for j in 1:k m = fitone(f, d, fam) end; t = (cputime() - a) / k; best = min(best, t); t > 1.5 && break
    end
    ll = m isa LinearMixedModel ? -m.optsum.fmin / 2 : loglikelihood(m); push!(res, (study, fam, size, "MixedModels.jl", best, ll, version))
    @printf("%-13s %-9s %8d %9.4f  %.4f\n", study, fam, size, best, ll); flush(stdout); CSV.write(out, res)
end
