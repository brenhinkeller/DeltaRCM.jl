# A river delta in a web browser

A page that runs the [DeltaRCM](https://github.com/csdms-contrib/DeltaRCM) river-delta model of Liang et al.
([2015a](https://doi.org/10.5194/esurf-3-67-2015), [2015b](https://doi.org/10.5194/esurf-3-87-2015)), with DeltaRCM.jl compiled to
WebAssembly by [StaticRuntime.jl](https://github.com/brenhinkeller/StaticRuntime.jl). Everything runs in the browser of whoever opens the page.
The parameters have the names and the defaults of pyDeltaRCM; the page draws the bed elevation, the water depth, the flow velocity or the surface
sand fraction as the model goes, and the figure can be downloaded as an SVG (the image, with the axes and the color bar as vector graphics) or a PNG.

## Building and running

This needs Julia 1.14. StaticRuntime is taken from its `main` branch (see `Project.toml`) until there is a release with what the page needs. From this folder:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. build.jl          # writes build/deltarcm.wasm and the JavaScript that loads it
python3 -m http.server              # a page of modules is not read from a file
```

Then open <http://localhost:8000>. The browser needs 64-bit WebAssembly memory and relaxed SIMD (a recent Firefox, Chrome or Safari: the page shows a
banner if it looks as if the browser lacks them). With `?run` after the address the page runs the defaults by itself, and `?nsteps=50` and so on set a parameter.

## What is where

* `build.jl`: the calculation, in Julia, and its compilation: `start` makes a `DeltaModel`, `advance` takes a few more time steps of it (and sends a frame of its fields), and `show_frame` sends the frame of where it is. The library keeps the model between calls, which is how the page stops a run, continues it, or starts another (Run, Stop, Reset)
* `build/deltarcm.worker.mjs` (written by the build): runs it in a Web Worker, so that the page does not freeze. The page calls it as `await julia.advance(...)` (a few steps at a time, so that it can look at the stop button between them; `new Julia(handlers, { keep: true })` is the one library that all the calls use), and the function that `build.jl` declares with `@jsimport` (`frame`) is the handler that it gives `new Julia(...)`
* `index.html`: the parameters, and the drawing of what the calculation sends

## Limits

* A step takes about 40 ms for the default domain (100 by 200 cells) in the browser, which is about 1.4 times as long as it takes natively. A larger delta takes longer, but less than in proportion to its size (80 000 cells took about 2.8 times as long as the default, and 160 000 cells 3.3 times), and a mature delta takes thousands of steps: the page warns, and does not refuse, when its estimate of a run is more than a couple of minutes (or the domain is over a million cells, which a browser tab may not have the memory for). For long runs, and for
  anything that the page does not have (sea-level rise, subsidence, hooks, ensembles, output files), use DeltaRCM.jl itself.
* The model is compiled without its output: NetCDF files, checkpoints and figures need packages and a file system that a browser does not have, and the part of the model that calls them is not run (the compiler is told that it may be there: see `allow` in `build.jl`).
* The model of DeltaRCM.jl is a single thread, as is the page.
