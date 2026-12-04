using CSV
using DataFrames
using ProgressMeter
include("calibration.jl")

periods = ("kal", "val", "test")
root = "/hdata/h/HB/HB-modellering/DDD3h/inndataV2"
pathin(id, per) = joinpath(root, id, "$(id)_3h_ptq_SN2018_2209_$(per).csv")
pathout(id) = pathin(id, "full")

# To run this script:
# julia --project=.. merge_seNorge_PTQ.jl settings/catchments/catchments_251120.txt

@assert length(ARGS) == 1
catchments = readCatchmentList(ARGS[1])
println("Merged seNorge PTQ will be written to $(pathout("*")):")
@showprogress for id in catchments
    dfs_in = [CSV.read(pathin(id, p), DataFrame; header=false) for p in periods]
    df_out = reduce(vcat, dfs_in)
    sort!(df_out, 1:5)
    unique!(df_out, 1:5)
    CSV.write(pathout(id), df_out; delim=";", header=false)
end
