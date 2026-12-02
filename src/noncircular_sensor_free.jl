using LinearAlgebra, Statistics, Random, Printf

function zscore_col(x::Vector{Float64})
    mu = mean(x)
    sd = std(x; corrected=false)
    sd < 1e-12 ? zeros(length(x)) : (x .- mu) ./ sd
end

function shift_series(x::Vector{Float64}, lag_steps::Float64)
    T = length(x)
    out = zeros(T)
    for t in 1:T
        src = Float64(t) - lag_steps
        i0 = floor(Int, src)
        frac = src - i0
        c0 = clamp(i0, 1, T)
        c1 = clamp(i0 + 1, 1, T)
        out[t] = (1.0 - frac) * x[c0] + frac * x[c1]
    end
    return out
end

function moving_avg(x::Vector{Float64}, half_win::Int)
    T = length(x)
    out = zeros(T)
    for t in 1:T
        lo = clamp(t - half_win, 1, T)
        hi = clamp(t + half_win, 1, T)
        out[t] = mean(x[lo:hi])
    end
    return out
end

function regress_out_cols(y::Vector{Float64}, X::Matrix{Float64})
    p = size(X, 2)
    p == 0 && return copy(y)
    XtX = X' * X + 1e-8 * I(p)
    beta = XtX \ (X' * y)
    return y .- X * beta
end

function safe_r2(a::Vector{Float64}, b::Vector{Float64})
    if std(a; corrected=false) < 1e-12 || std(b; corrected=false) < 1e-12
        return 0.0
    end
    r = cor(a, b)
    return isnan(r) ? 0.0 : clamp(r^2, 0.0, 1.0)
end

function run_seed(vasc_amp::Float64, seed::Int)
    rng = MersenneTwister(seed)
    T = 240
    N = 60
    tr = 2.0
    t = collect(0:(T-1)) .* tr

    true_arousal = zscore_col(sin.(2pi * 0.017 .* t .+ 0.4) .+ 0.35 .* cos.(2pi * 0.023 .* t .- 0.2))
    vasc_wave = zscore_col(sin.(2pi * 0.072 .* t .+ 1.1) .+ 0.30 .* cos.(2pi * 0.095 .* t .+ 0.5))
    net_waves = [zscore_col(randn(rng, T)) for _ in 1:6]

    bold = zeros(T, N)
    true_vasc_parcel = zeros(T, N)
    lags_sec = collect(range(-2.0, 2.0; length=N))

    for n in 1:N
        vp = shift_series(vasc_wave, lags_sec[n] / tr)
        true_vasc_parcel[:, n] = vp
        ar_load = 0.70 + 0.25 * cos(pi * n / N)
        bold[:, n] = 0.80 .* net_waves[mod1(n, 6)] .+ 0.75 * ar_load .* true_arousal .+ vasc_amp .* vp .+ 0.35 .* randn(rng, T)
    end

    gs = vec(mean(bold; dims=2))
    slow_mat = hcat([moving_avg(bold[:, n], 7) for n in 1:N]...)
    F = svd(slow_mat)
    svd1 = zscore_col(F.U[:, 1])
    svd2 = zscore_col(F.U[:, 2])
    slow_gs = zscore_col(moving_avg(gs, 7))
    sensor_free_basis = hcat(slow_gs, svd1, svd2)
    vasc_gs_sf = regress_out_cols(gs, sensor_free_basis)

    oracle_basis = hcat(true_arousal, moving_avg(true_arousal, 7))
    vasc_gs_or = regress_out_cols(gs, oracle_basis)

    hf_gs = zscore_col(vcat([0.0], [gs[k] - 0.85 * gs[k-1] for k in 2:T]))
    est_lags = zeros(N)
    for n in 1:N
        p_ts = bold[:, n]
        hf_p = zscore_col(vcat([0.0], [p_ts[k] - 0.85 * p_ts[k-1] for k in 2:T]))
        best_r = -2.0
        best_l = 0.0
        for step in -12:12
            cand = step * 0.25
            r = cor(hf_p, shift_series(hf_gs, cand))
            if !isnan(r) && r > best_r
                best_r = r
                best_l = cand
            end
        end
        est_lags[n] = best_l
    end

    methods = ["Mean_GSR", "Lag_Adjusted_GSR", "SVD_Sensor_Free_Reg", "Oracle_Arousal_Protected_Reg"]
    out = Dict{String, Tuple{Float64, Float64, Float64}}()
    for m in methods
        ar_acc = 0.0
        va_acc = 0.0
        for n in 1:N
            y = bold[:, n]
            cleaned = if m == "Mean_GSR"
                regress_out_cols(y, reshape(gs, T, 1))
            elseif m == "Lag_Adjusted_GSR"
                regress_out_cols(y, reshape(shift_series(gs, est_lags[n]), T, 1))
            elseif m == "SVD_Sensor_Free_Reg"
                regress_out_cols(y, reshape(shift_series(vasc_gs_sf, est_lags[n]), T, 1))
            else
                regress_out_cols(y, reshape(shift_series(vasc_gs_or, est_lags[n]), T, 1))
            end
            ar_acc += safe_r2(cleaned, true_arousal)
            va_acc += safe_r2(cleaned, true_vasc_parcel[:, n])
        end
        mar = ar_acc / N
        mva = va_acc / N
        out[m] = (mar, mva, mar / (mva + 1e-6))
    end
    return out
end

function main()
    length(ARGS) < 1 && error("Usage: julia noncircular_sensor_free.jl <out_csv>")
    out_csv = ARGS[1]
    amps = [0.3, 0.7, 1.1, 1.5]
    seeds = [101, 202, 303, 404]
    open(out_csv, "w") do io
        println(io, "vasc_amp,method,noncircular_arousal_r2,true_vasc_r2,selectivity")
        for amp in amps
            acc = Dict(m => [0.0, 0.0, 0.0] for m in ["Mean_GSR", "Lag_Adjusted_GSR", "SVD_Sensor_Free_Reg", "Oracle_Arousal_Protected_Reg"])
            for s in seeds
                res = run_seed(amp, s)
                for (m, tup) in res
                    acc[m][1] += tup[1]
                    acc[m][2] += tup[2]
                    acc[m][3] += tup[3]
                end
            end
            ns = Float64(length(seeds))
            for m in ["Mean_GSR", "Lag_Adjusted_GSR", "SVD_Sensor_Free_Reg", "Oracle_Arousal_Protected_Reg"]
                @printf(io, "%.2f,%s,%.6f,%.6f,%.6f\n", amp, m, acc[m][1]/ns, acc[m][2]/ns, acc[m][3]/ns)
            end
        end
    end
end

main()
