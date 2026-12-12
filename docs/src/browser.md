# In the browser

Experimental: [a delta in the browser](wasm/index.html), by compiling DeltaRCM.jl to WebAssembly with [StaticRuntime.jl](https://github.com/brenhinkeller/StaticRuntime.jl). To run this, your browser must support WebAssembly memory64 and relaxed SIMD (recent versions of Firefox and Chrome should work).

The default domain (100 x 200 cells) takes about 40 ms per time step, and a larger domain takes longer (a step takes about 3 times as long at 160,000 cells, and the page warns when a run will take more than a couple of minutes). For larger or longer runs, and for NetCDF output, checkpoints and hooks, use the native Julia version (see the [Guide](guide.md)).

The page is built by [`docs/web/build.jl`](https://github.com/brenhinkeller/DeltaRCM.jl/tree/main/docs/web), which requires Julia 1.14.
