using Dates
using TOML
using DimensionalData
using DataFrames
using Statistics
using NaNStatistics
using CairoMakie
import AlgebraOfGraphics as AoG
include("calibration.jl")

# Run this script with e.g.
# julia --project=.. --threads 10 compare_calibrations.jl settings/calibration_251120.toml settings/calibration_MNA4.toml

function hydyearextrema(timesteps)
    y_1 = year(timesteps[1])
    if timesteps[1] > Date(y_1, 9, 1)
        y_1 += 1
    end
    y_e = year(timesteps[end])
    if timesteps[end] < Date(y_e, 8, 31)
        y_e -= 1
    end
    return y_1, y_e
end

function isvalidobs(x)
    !isnan(x) & (x > 0)
end

function kge12(sim, obs)
    ok = isvalidobs.(obs)
    bias, cverr, rho = let
        if sum(ok) > 2
            x = obs[ok]
            y = sim[ok]
            m_x = mean(x)
            m_y = mean(y)
            ratio_m = m_y / m_x
            (ratio_m - 1, std(y) / std(x) / ratio_m - 1, cor(y, x))
         else
            (NaN, NaN, NaN)
        end
    end
    kge_prime = 1 - sqrt(bias^2 + cverr^2 + (1 - rho)^2)
    return kge_prime, rho, bias, cverr
end


# Check shell arguments
@assert length(ARGS) >= 2
# Load calibration TOML files
calibrations = [from_toml(SettingsCalibration, f) for f in ARGS]
# Find common catchments and periods
catchments = intersect((readCatchmentList(c.path_catchments_list) for c in calibrations)...)
periods = collect(intersect((keys(c.periods) for c in calibrations)...))
# Comparison folder
root = "/hdata/hmdata01/DDD_calibration/comparisons/"
subdir = join([c.name for c in calibrations], "_VS_")
dir_out = mkpath(joinpath(root, subdir))
println("Comparison results in $(dir_out)")
# Dimensions of data to be loaded
dim_run = Dim{:calibration}(getproperty.(calibrations, :name))
n_run = length(calibrations)
dim_cat = Dim{:catchment}(catchments)
dummy_par = ParameterSet(values=Float64[])
dim_par = Dim{:parameter}(dummy_par.names[dummy_par.positions_hyd])
dim_iod = Dim{:period}(periods)
# Score dimension
dim_sco = Dim{:score}(["KGE'", "Correlation", "Bias", "Variability error"])
# Colors for each calibration
colors_runs = Makie.wong_colors()[1:length(dim_run)]
alpha = .3
# Load parameters
loadpar(s, i) = getHydrologicParameters(ParameterSet(pathCalibratedParameters(s, i)))
raw_par = DimArray(
    stack(stack(loadpar(s, i) for i in catchments) for s in calibrations),
    (dim_par, dim_cat, dim_run)
)
is_calibrated = let
    _dp = dims(raw_par)[2:end]
    dropdims(maximum(raw_par; dims=_dp) .!= minimum(raw_par; dims=_dp); dims=_dp)
end
parameters = raw_par[is_calibrated,:,:]
# Load KGE
kge_score = cat(
    [cat([loadKGE(s, p)[catchment=At(catchments)] for p in periods]...; dims=dim_iod) for s in calibrations]...;
    dims=dim_run
)
# Load discharge
print("Loading discharge ... ")
discharge = DimArray(
    [loadDischarge(s, p)[catchment=At(catchments)] for p in periods, s in calibrations],
    (dim_iod, dim_run)
)
println("done")
# Find first and last hydrologic year for each period
period_selectors = Dict(p => let
    h_1, h_e = 0, 9999
    for k in calibrations
        timesteps = lookup(discharge[period=At(p), calibration=At(k.name)], Ti).data
        y_1, y_e = hydyearextrema(timesteps)
        h_1 = max(h_1, y_1)
        h_e = min(h_e, y_e)
    end
    DimensionalData.Between(Date(h_1, 9, 1), Date(h_e, 9, 1))
end for p in periods)
# Trim discharge time series
for (p, k) in Base.product(periods, calibrations)
    discharge[period=At(p),calibration=At(k.name)] = discharge[period=At(p),calibration=At(k.name)][Ti=period_selectors[p]]
end
# KGE components for whole periods: scatterplots
print("Computing KGE components ... ")
kge_compo = DimArray{Float64}(undef, (dim_sco, dim_cat, dim_iod, dim_run))
for k in dim_run
    for p in dim_iod
        q = discharge[period=At(p),calibration=At(k)]
        Threads.@threads for i in dim_cat
            obs = q[source=At("Observed"),catchment=At(i)]
            sim = q[source=At("Simulated"),catchment=At(i)]
            kge_compo[catchment=At(i),period=At(p),calibration=At(k)] .= kge12(sim, obs)
        end
    end
end
println("done")
for (s, sco) in enumerate(dim_sco)
    fig = Figure()
    for k1 in 1:n_run-1
        for k2 in 2:n_run
            r = (k1 - 1) * (n_run - 1) + (k2 - 1)
            for (c, per) in enumerate(dim_iod)
                ax = Axis(fig[r,c], width=400, height=300)
                o2o = collect(extrema(kge_compo[s,:,c,[k1,k2]]))
                o2o += ([-1, 1] / 2) .* o2o
                vertices = s < 3 ?
                    [Point2d(o2o[[i, j]]) for (i, j) in ((1, 1), (2, 2), (2, 1))] :
                    [Point2d(z .* o2o[2]) for z in ([-1, -1], [1, 1], [-1, 1], [1, -1])]
                CairoMakie.poly!(ax, vertices, color=:lightgray, alpha=.5; xautolimits=false, yautolimits=false)
                CairoMakie.scatter!(ax, kge_compo[s,:,c,k1].data, kge_compo[s,:,c,k2].data)
                (r == 1) && setproperty!(ax, :title, per)
                ax.xlabel = dim_run[k1]
                ax.ylabel = dim_run[k2]
            end
        end
    end
    Label(fig[0,:], sco, fontsize = 24)
    resize_to_layout!(fig)
    save(joinpath(dir_out, "$(sco)_scatter.pdf"), fig)
end
# Scatterplots of calibrated parameters
for (i, a) in enumerate(dims(parameters, :parameter))
    fig = Figure()
    for k1 in 1:n_run-1
        for k2 in 2:n_run
            o2o = collect(extrema(parameters[i,:,[k1,k2]]))
            j = (k1 - 1) * (n_run - 1) + (k2 - 1)
            ax = Axis(fig[j,:], width=400, height=300)
            CairoMakie.lines!(ax, o2o, o2o, linestyle=:dash, color=:gray, label="1:1")
            CairoMakie.scatter!(ax, parameters[i,:,k1].data, parameters[i,:,k2].data)
            ax.xlabel = dim_run[k1]
            ax.ylabel = dim_run[k2]
            CairoMakie.axislegend(ax)
        end
    end
    Label(fig[0,:], a, fontsize = 24)
    resize_to_layout!(fig)
    save(joinpath(dir_out, "$(a)_scatter.pdf"), fig)
end
# KGE components per hydrologic year (end-year naming)
print("Computing KGE components per year ... ")
dims_hyy = Dict(p => let
    hy_1, hy_e = [1, 0] .+ year.(period_selectors[p].val)
    Dim{:hyear}(Vector(range(hy_1, hy_e)))
end for p in periods)
scores_hy = Dict(p => fill(NaN, dim_sco, dims_hyy[p], dim_cat, dim_run) for p in periods)
for p in periods
    for k in dim_run
        q = discharge[period=At(p),calibration=At(k)]
        Threads.@threads for i in dim_cat
            obs = q[source=At("Observed"),catchment=At(i)]
            sim = q[source=At("Simulated"),catchment=At(i)]
            for y in dims_hyy[p]
                sel_hy = DimensionalData.Between(Date(y - 1, 9, 1), Date(y, 9, 1))
                obs_hy = obs[Ti=sel_hy].data
                if mean(isvalidobs.(obs_hy)) >= .5
                    sim_hy = sim[Ti=sel_hy].data
                    scores_hy[p][hyear=At(y),catchment=At(i),calibration=At(k)] .= kge12(sim_hy, obs_hy)
                end
            end
        end
    end
end
println("done")
## boxplots
for p in periods
    fig = Figure()
    graph = nothing
    for (s, row, col) in zip(dim_sco.val, repeat(1:2, 2), repeat(1:2, inner=2))
        df = DataFrame(scores_hy[p][score=At(s)])[:,[:hyear, :calibration, :value]]
        filter!(row -> !isnan(row[:value]), df)
        plt = (AoG.data(df) *
            AoG.mapping(:hyear, :value, color=:calibration, dodge=:calibration) *
            AoG.visual(BoxPlot, show_median=true))
        ax = Axis(fig[row,col], width=400, height=300, title=s)
        graph = AoG.draw!(ax, plt)
        ax.xlabelvisible = false
        ax.ylabelvisible = false
        (row == 1) && (ax.xticklabelsvisible = false)
    end
    AoG.legend!(fig[3,:], graph; orientation = :horizontal, tellheight = true)
    Label(fig[0,:], "Scores - $(p)", fontsize = 24)
    resize_to_layout!(fig)
    save(joinpath(dir_out, "KGE_year_boxplot_$(p).pdf"), fig)
end
## time series plots
for p in periods
    fig = Figure()
    axs = [Axis(fig[r,c], width=400, height=300, xautolimitmargin=(0, 0)) for r in 1:2, c in 1:2]
    for (j, s) in enumerate(dim_sco.val) 
        for (k, o) in zip(dim_run.val, colors_runs)
            med = dropdims(nanmedian(scores_hy[p][score=At(s),calibration=At(k)], dims=:catchment), dims=:catchment)
            upp = dropdims(nanquantile(scores_hy[p][score=At(s),calibration=At(k)], .75, dims=:catchment), dims=:catchment)
            low = dropdims(nanquantile(scores_hy[p][score=At(s),calibration=At(k)], .25, dims=:catchment), dims=:catchment)
            axs[j].title = dim_sco.val[j]
            band!(axs[j], dims_hyy[p].val, low.data, upp.data; color=o, alpha=alpha)
            lines!(axs[j], med; color=o, linewidth=3)
        end
    end
    setproperty!.(axs[1,:], :xticklabelsvisible, false)
    leg_grid = fig[3,:] = GridLayout()
    leg_line = LineElement(color = :gray, linewidth = 3)
    leg_band = PolyElement(color = (:gray, alpha))
    legend1 = Legend(leg_grid[1,1], [leg_line, leg_band], ["Median", "Interquartile range"],
                     framevisible = false, tellheight = true)
    leg_band = [PolyElement(color=o) for o in colors_runs]
    legend2 = Legend(leg_grid[1,2], leg_band, dim_run.val,
                     framevisible = false, tellheight = true)
    Label(fig[0,:], "Scores - $(p)", fontsize = 24)
    resize_to_layout!(fig)
    save(joinpath(dir_out, "KGE_year_series_$(p).pdf"), fig)
end

# TODO
## - Analysis using catchment properties?
## - Group catchments by region or hydrologic regime with different colors in scatterplots?
