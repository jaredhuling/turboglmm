# MixedModels.jl on the data written by compare.R. Times the second fit, so that
# compilation is excluded. Usage: julia compare.jl <folder with the csv files>
using MixedModels, CSV, DataFrames, LinearAlgebra
BLAS.set_num_threads(1)
cputime() = (r = zeros(Int64, 18); ccall(:uv_getrusage, Cint, (Ptr{Int64},), r); r[1] + r[2] / 1e6 + r[3] + r[4] / 1e6)
function run(label, f, d)
    fit(MixedModel, f, d, Bernoulli(); progress = false, fast = false)
    a = cputime(); e = time()
    m = fit(MixedModel, f, d, Bernoulli(); progress = false, fast = false)
    println(label, "  cpu ", round(cputime() - a, digits = 2), "  elapsed ", round(time() - e, digits = 2), "  loglik ", loglikelihood(m), "  evaluations ", m.optsum.feval)
end
dir = ARGS[1]
d = CSV.read(joinpath(dir, "bench_crossed.csv"), DataFrame); d.g1 = string.(d.g1); d.g2 = string.(d.g2)
run("(1|g1)", @formula(y ~ 1 + X1 + X2 + X3 + X4 + X5 + (1 | g1)), d)
run("(1|g1)+(1|g2)", @formula(y ~ 1 + X1 + X2 + X3 + X4 + X5 + (1 | g1) + (1 | g2)), d)
run("(1+X1|g1)+(1|g2)", @formula(y ~ 1 + X1 + X2 + X3 + X4 + X5 + (1 + X1 | g1) + (1 | g2)), d)
if isfile(joinpath(dir, "bench_insteval.csv"))
    i = CSV.read(joinpath(dir, "bench_insteval.csv"), DataFrame)
    for v in (:s, :d, :dept, :service) i[!, v] = string.(i[!, v]) end
    run("InstEval", @formula(high ~ 1 + service + (1 | s) + (1 | d) + (1 | dept)), i)
end
