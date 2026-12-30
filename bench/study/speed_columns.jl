using MixedModels, CSV, DataFrames, LinearAlgebra
BLAS.set_num_threads(1)
cputime() = (r = zeros(Int64, 18); ccall(:uv_getrusage, Cint, (Ptr{Int64},), r); r[1] + r[2] / 1e6 + r[3] + r[4] / 1e6)
function measure(p)
    d = CSV.read(joinpath(ARGS[1], "$p.csv"), DataFrame)
    for v in (:x, :g)
        d[!, v] = CSV.PooledArrays.PooledArray(string.(d[!, v]))
    end
    run() = fit(MixedModel, @formula(y ~ 0 + x + (1 | g)), d; REML = true, progress = false)
    p == 10 && run()
    best = Inf
    m = nothing
    for i in 1:3
        GC.gc()
        a = cputime()
        m = run()
        t = cputime() - a
        best = min(best, t)
        t > 1.5 && break
    end
    @assert length(fixef(m)) == p
    (; columns = p, package = "MixedModels.jl", time = best, loglik = -m.optsum.fmin / 2)
end
CSV.write(joinpath(ARGS[1], "times.csv"), measure.([10, 100, 1000]))
