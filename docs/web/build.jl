# The calculation of the example web page: a DeltaRCM river delta (Liang et al., 2015), run in the browser with DeltaRCM.jl compiled to WebAssembly. The page (`index.html`, through
# `build/deltarcm.worker.mjs`, which the compilation writes) calls `start`, `advance` and `show_frame`, and draws the frames that it is sent. See README.md.
using StaticRuntime: StaticRuntime, @jsimport, compile_shlib
using DeltaRCM

## --- What the page is given (in ordinary Julia this prints a summary)

# a frame of the delta: the number of the time step and how many there will be, the size of the grid (the first index, downstream, is the first of the arrays, with the inlet at the first), the model time [s], and the
# fields, each of `rows` by `cols` values in column-major order: the bed elevation [m], the water depth [m], the flow velocity [m/s] and the sand fraction at the surface
@jsimport function frame(step::Int, nsteps::Int, rows::Int, cols::Int, time::Float64, eta::Vector{Float64}, depth::Vector{Float64}, velocity::Vector{Float64}, sandfrac::Vector{Float64})::Nothing
    println("step ", step, " of ", nsteps, ": ", rows, " x ", cols, " cells, t = ", round(time / 86400; digits = 2), " days, mean bed elevation ", sum(eta) / length(eta))
end

## --- The calculation

# the page's own copy of a field (a view of the model, which the next step changes)
snapshot(field) = vec(copy(field))

# The model that the page is running. A library keeps its state between calls, which is what lets the page stop a run, and continue it, or start another: `start` makes the model and `advance` steps it
# (the one global that there is, for a model of the page that the page can not pass back and forth)
const Model = DeltaModel{Float64,typeof((;))}
const CURRENT = Ref{Union{Nothing,Model}}(nothing)

send_frame(model::Model, total::Int) = frame(model.iter, total, size(model.eta, 1), size(model.eta, 2), model.time, snapshot(model.eta), snapshot(model.depth), snapshot(model.uw), snapshot(model.sand_frac))

# A new delta of `Length` by `Width` meters in cells of `dx`, with the parameters of pyDeltaRCM that have these names, and everything else the default of `DeltaParameters`, which is that of pyDeltaRCM; its first frame is
# sent, for a run of `total` time steps. The results depend only on `seed`.
function start(Length::Float64, Width::Float64, dx::Float64, seed::Int, total::Int,
        Np_water::Int, Np_sed::Int, f_bedload::Float64, C0_percent::Float64, u0::Float64, h0::Float64, S0::Float64, N0_meters::Float64, L0_meters::Float64)
    model = DeltaModel{Float64}(; Length, Width, dx, seed, Np_water, Np_sed, f_bedload, C0_percent, u0, h0, S0, N0_meters, L0_meters)
    CURRENT[] = model
    send_frame(model, total)
    return model.iter
end

# `nsteps` more time steps of the model that was started (and a frame, if `send` is 1); the number of the time step that it is at. 0 if there is no model.
function advance(nsteps::Int, total::Int, send::Int)
    model = CURRENT[]
    model === nothing && return 0
    for _ in 1:nsteps
        step!(model)
    end
    send == 1 && send_frame(model, total)
    return model.iter
end

# the frame of the model as it is (after a run was stopped)
function show_frame(total::Int)
    model = CURRENT[]
    model === nothing && return 0
    send_frame(model, total)
    return model.iter
end

## --- Compile

# Writes the WebAssembly to `build/` in this folder, or, given a folder, the whole page to that one
if abspath(PROGRAM_FILE) == @__FILE__
    site = isempty(ARGS) ? (@__DIR__) : mkpath(abspath(only(ARGS)))
    if site != @__DIR__
        cp(joinpath(@__DIR__, "index.html"), joinpath(site, "index.html"); force=true)
    end
    build = joinpath(site, "build")
    # (the model can write NetCDF files and checkpoints, which a browser can not, and that code is there though it is not used: it is the loading of the packages that it needs that the compiler would refuse, so that is what is allowed,
    # and what would stop the program if it were reached)
    wasm = compile_shlib([(start, (Float64, Float64, Float64, Int, Int, Int, Int, Float64, Float64, Float64, Float64, Float64, Float64, Float64)), (advance, (Int, Int, Int)), (show_frame, (Int,))], build, "deltarcm";
        target="wasm64-unknown-unknown", allow=("ijl_matching_methods", "ijl_load_and_lookup"))
    rm(joinpath(build, "deltarcm.o"); force=true)   # (not part of the page)
    println(wasm, ": ", filesize(wasm), " bytes")
end
