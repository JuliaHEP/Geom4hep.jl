#  Check of the GPU (CUDA) path on NVIDIA GPUs: X-ray images of CMS 2018, LHCb and of a world with all
#  the shapes and kinds of boolean shapes, computed on the CPU (Julia threads) and with CUDA, in Float32
#  and Float64. Reports the compilation time and the size of the PTX code of the kernel, its resources
#  (registers, stack frame and register spills reported by ptxas; functions not inlined and calls in
#  the PTX), the CPU and GPU times and the pixels of the images that differ.
#
#  Usage (it creates ./gpucheck, in the current directory, with its own environment, the downloaded GDML
#  files, the report and the results):
#     julia -t auto GPUCheck.jl                       # Geom4hep of the checkout of this file, or else
#                                                     # from GitHub (master) for a downloaded file
#     julia -t auto GPUCheck.jl /path/to/Geom4hep.jl  # a given checkout of Geom4hep
#  The report is gpucheck/report.txt, the results in gpucheck/results.csv.

const WORK = abspath("gpucheck")
const CHECKOUT = let dir = length(ARGS) > 0 ? abspath(ARGS[1]) : dirname(@__DIR__)
    isfile(joinpath(dir, "Project.toml")) && occursin("name = \"Geom4hep\"", read(joinpath(dir, "Project.toml"), String)) ? dir : nothing
end
length(ARGS) > 0 && isnothing(CHECKOUT) && error("$(ARGS[1]) is not a checkout of Geom4hep")
mkpath(WORK)
using Pkg
Pkg.activate(WORK; io=devnull)
if !haskey(Pkg.project().dependencies, "Geom4hep")
    isnothing(CHECKOUT) ? Pkg.add(url="https://github.com/JuliaHEP/Geom4hep.jl", rev="master") :
                          Pkg.develop(path=CHECKOUT)
    Pkg.add(["CUDA", "Printf", "Dates", "Downloads"])
end

using Geom4hep, CUDA, Printf, Dates, Downloads, Logging

#---report: printed and written to report.txt------------------------------------------------------
const REPORT = open(joinpath(WORK, "report.txt"), "w")
function say(args...)
    s = string(args...)
    println(s); println(REPORT, s); flush(stdout); flush(REPORT)
end

say("Geom4hep GPU (CUDA) check, ", now())
say("Geom4hep from ", something(CHECKOUT, "GitHub (master)"))
say("Julia ", VERSION, ", threads ", Threads.nthreads(), ", CPU ", Sys.cpu_info()[1].model)
say("Packages: ", join(["$(p.name) $(p.version)" for p in values(Pkg.dependencies())
                        if p.name in ("Geom4hep", "CUDA", "GPUCompiler", "LLVM", "KernelAbstractions")], ", "))
CUDA.functional() || (say("CUDA is not functional"); exit(1))
say(sprint(io -> CUDA.versioninfo(io)))

#---the geometries-----------------------------------------------------------------------------------
function download_once(url, file)
    path = joinpath(WORK, file)
    isfile(path) || Downloads.download(url, path)
    return path
end
cmsfile  = isnothing(CHECKOUT) ? download_once("https://raw.githubusercontent.com/JuliaHEP/Geom4hep.jl/master/examples/cms2018.gdml", "cms2018.gdml") :
                               joinpath(CHECKOUT, "examples", "cms2018.gdml")
lhcbfile = download_once("https://raw.githubusercontent.com/JuliaHEP/Geant4.jl/master/docs/src/examples/LHCb_Upgrade_fullLHCb.gdml", "LHCb_Upgrade_fullLHCb.gdml")

# All the shapes of the VecGeom suite and the three kinds of CSG programs in one world
function shapes_world(::Type{T}) where T
    tr(x, y, z) = Transformation3D{T}(x, y, z)
    rot(x, y, z, a, b, c) = Transformation3D{T}(x, y, z, RotXYZ{T}(a, b, c))
    S(a, b, t) = BooleanSubtraction(a, b, t)
    U(a, b, t) = BooleanUnion(a, b, t)
    I(a, b, t) = BooleanIntersection(a, b, t)
    shapes = Any[(b.name, b.shape) for b in vecgeom_suite(T)]
    push!(shapes, ("subchain", S(S(S(Box{T}(30, 20, 10), Tube{T}(0, 5, 20, 0, 2π), tr(-12, 0, 0)), Tube{T}(0, 5, 20, 0, 2π), tr(12, 0, 0)), Sphere{T}(0, 8, 0, 2π, 0, π), rot(0, 10, 5, 0.3, 0, 0))))
    push!(shapes, ("unions", U(U(U(Box{T}(10, 10, 10), Tube{T}(0, 5, 20, 0, 2π), tr(0, 0, 0)), Sphere{T}(0, 8), tr(15, 0, 0)), Box{T}(3, 20, 3), rot(-12, 0, 0, 0, 0, 0.4))))
    push!(shapes, ("generic", I(S(Box{T}(20, 20, 20), Sphere{T}(0, 12), tr(0, 0, 10)), U(Tube{T}(0, 15, 25, 0, 2π), Box{T}(25, 5, 5), tr(0, 0, 0)), rot(2, 0, 0, 0.2, 0.3, 0))))
    ncol = ceil(Int, sqrt(length(shapes)))
    cell = T(250)
    half = cell * ncol / 2 + 10
    world = Volume{T}("world", Box{T}(half, half, 200), Material{T}("world"; density=1))
    for (k, (name, s)) in enumerate(shapes)
        lo, hi = extent(s)
        maximum(hi .- lo) > 0.8cell && continue          # GenTrap type 2 (too large for a cell)
        c = -(lo .+ hi) ./ 2
        i, j = divrem(k - 1, ncol)
        t = rot(-half + 10 + (i + 0.5) * cell + c[1], -half + 10 + (j + 0.5) * cell + c[2], c[3], 0.1k, 0.2k, 0.05k)
        place_daughter!(world, t, Volume{T}(name, s, Material{T}("m$k"; density=k)))
    end
    return world
end

geometries = [("cms2018", T -> read_gdml(cmsfile, T)),
              ("lhcb",    T -> read_gdml(lhcbfile, T)),
              ("shapes",  shapes_world)]

#---the resources of the kernel----------------------------------------------------------------------
# CUDA.jl compiles the PTX with `ptxas --verbose` and passes its output to a debug message: this
# logger keeps it (and passes the other messages, of level Info and above, to the global logger)
struct PtxasLogger <: AbstractLogger
    logs::Vector{String}
end
Logging.min_enabled_level(::PtxasLogger) = Logging.Debug
# (the group of the message is :CUDA, or the name of the file, :compilation, in CUDA.jl 5)
Logging.shouldlog(::PtxasLogger, level, _module, group, id) = level >= Logging.Info || group in (:CUDA, :compilation)
Logging.catch_exceptions(::PtxasLogger) = true
function Logging.handle_message(l::PtxasLogger, level, msg, args...; kwargs...)
    s = string(msg)
    if startswith(s, "PTX compiler log")
        push!(l.logs, s)
    elseif level >= Logging.Info
        Logging.handle_message(global_logger(), level, msg, args...; kwargs...)
    end
end

# Resources of the xray kernel from the ptxas output: registers, stack frame and spills of the entry
# function, and the functions not inlined (with their largest stack frame and their total spills)
function kernel_resources(ptxas)
    props = Dict{String,NTuple{3,Int}}()              # function => (stack frame, spill stores, spill loads)
    regs = Dict{String,Int}()
    entry, fn = "", ""
    for line in split(ptxas, '\n')
        if (m = match(r"Compiling entry function '([^']+)'", line)) !== nothing
            entry = m[1]
        elseif (m = match(r"Function properties for (\S+)", line)) !== nothing
            fn = m[1]
        elseif (m = match(r"(\d+) bytes stack frame, (\d+) bytes spill stores, (\d+) bytes spill loads", line)) !== nothing
            props[fn] = parse.(Int, (m[1], m[2], m[3]))
        elseif (m = match(r"Used (\d+) registers", line)) !== nothing
            regs[entry] = parse(Int, m[1])
        end
    end
    entries = filter(e -> occursin("xray", e), collect(keys(regs)))
    isempty(entries) && return nothing
    e = first(entries)
    stack, st, ld = get(props, e, (0, 0, 0))
    funcs = [v for (f, v) in props if !haskey(regs, f)]
    return (regs=regs[e], stack, spill_st=st, spill_ld=ld, nfuncs=length(funcs),
            fstack=maximum(first, funcs; init=0), fspills=sum(v -> v[2] + v[3], funcs; init=0))
end

# Functions not inlined (.func, by name: declared and then defined) and calls in the PTX code
ptx_calls(ptx) = (funcs=length(unique(m[1] for m in eachmatch(r"^\s*(?:\.visible\s+|\.weak\s+)?\.func\s+(?:\([^)]*\)\s*)?([\w$.]+)"m, ptx))),
                  calls=count(r"^\s*(?:@!?%p\d+\s+)?call(?:\.uni)?\b"m, ptx))

#---the check----------------------------------------------------------------------------------------
const NPIX = 400
results = String["geometry,T,axis,compile_s,ptx_MB,registers,stack_B,spill_st_B,spill_ld_B,funcs,calls,cpu_s,gpu_s,steps_cpu,steps_gpu,pixels,differing"]

for T in (Float32, Float64), (name, build) in geometries
    say("\n=== $name $T")
    model = try
        close_geometry(build(T))
    catch e
        say("  building the model failed: ", sprint(showerror, e)); continue
    end
    say("  ", model)
    # compilation (with the PTX code written to a directory, to measure its size)
    ptxdir = joinpath(WORK, "ptx-$name-$T")
    rm(ptxdir; force=true, recursive=true)
    local tcomp, ptxsize, ptxfiles
    logger = PtxasLogger(String[])
    try
        # (the code is dumped only when the kernel is compiled: the first call for this model type)
        tcomp = @elapsed with_logger(logger) do
            CUDA.@device_code dir=ptxdir xray(model, 1, 8; backend=CUDABackend())
        end
        # the PTX code is in the .asm files
        ptxfiles = isdir(ptxdir) ? filter(f -> endswith(f, ".asm") && occursin("xray", f), readdir(ptxdir)) : String[]
        ptxsize = sum(f -> filesize(joinpath(ptxdir, f)), ptxfiles; init=0) / 1e6
        say(@sprintf "  compiled in %.1f s (including the code dumps), PTX %.1f MB" tcomp ptxsize)
    catch e
        say("  CUDA COMPILATION FAILED: ", first(sprint(showerror, e), 2000)); continue
    end
    # resources of the kernel: from ptxas (its whole output is in ptxas.log) and from the PTX
    isdir(ptxdir) && write(joinpath(ptxdir, "ptxas.log"), join(logger.logs, "\n\n"))
    res = kernel_resources(join(logger.logs, "\n"))
    cl = isempty(ptxfiles) ? (funcs=-1, calls=-1) : ptx_calls(read(joinpath(ptxdir, first(ptxfiles)), String))
    if res === nothing
        say("  ptxas output not found (no resources of the kernel)")
        res = (regs=-1, stack=-1, spill_st=-1, spill_ld=-1, nfuncs=-1, fstack=-1, fspills=-1)
    else
        say(@sprintf "  kernel: %d registers, stack frame %d B, spills %d B stored / %d B loaded" res.regs res.stack res.spill_st res.spill_ld)
        say(@sprintf "  functions not inlined: %d (largest stack frame %d B, spills %d B)" res.nfuncs res.fstack res.fspills)
    end
    say(@sprintf "  PTX: %d functions (.func), %d calls" cl.funcs cl.calls)
    for axis in 1:3
        xray(model, axis, 8)
        tc = @elapsed _, _, ic, nc = xray(model, axis, NPIX)
        local ig, ng, tg
        try
            xray(model, axis, 8; backend=CUDABackend())
            tg = @elapsed _, _, ig, ng = xray(model, axis, NPIX; backend=CUDABackend())
        catch e
            say("  axis $axis CUDA RUN FAILED: ", first(sprint(showerror, e), 2000)); break
        end
        ic, ig, nc, ng = Array(ic), Array(ig), Array(nc), Array(ng)
        atol = T(1e-4) * max(one(T), maximum(ic))
        bad = findall(i -> !isapprox(ic[i], ig[i]; rtol=T(1e-2), atol), eachindex(ic))
        say(@sprintf "  axis %d: cpu %.3f s, gpu %.3f s (%.1f× faster), steps cpu %d gpu %d, pixels differing >1%%: %d/%d (%.3f%%)" axis tc tg tc/tg sum(nc) sum(ng) length(bad) length(ic) 100length(bad)/length(ic))
        for b in bad[1:min(end, 5)]
            say(@sprintf "     pixel %s: cpu %.6g (%d steps), gpu %.6g (%d steps)" Tuple(CartesianIndices(ic)[b]) ic[b] nc[b] ig[b] ng[b])
        end
        push!(results, @sprintf "%s,%s,%d,%.2f,%.2f,%d,%d,%d,%d,%d,%d,%.4f,%.4f,%d,%d,%d,%d" name T axis tcomp ptxsize res.regs res.stack res.spill_st res.spill_ld cl.funcs cl.calls tc tg sum(nc) sum(ng) length(ic) length(bad))
    end
end

write(joinpath(WORK, "results.csv"), join(results, "\n") * "\n")
say("\nResults in ", joinpath(WORK, "results.csv"))
close(REPORT)
