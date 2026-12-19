#  Geant4 solids for the shape benchmarks of examples/Benchmarks.jl (option --geant4): the solids of
#  `vecgeom_suite` made with Geant4.jl, with the Geant4 class of each case (G4Para, G4Orb, G4Tet,
#  G4GenericTrap, G4ExtrudedSolid... even when Geom4hep implements it with another shape), and timed
#  by the C++ loops of G4SolidBench.cc, built here into a shared library linked with Geant4_jll, with
#  the same points and directions (`benchmark_samples`) as Geom4hep. In a module, as Geant4 and
#  Geom4hep export some of the same names (kInside, kOutside...).
module G4Bench
export g4solid, benchmark_g4solid, g4agreement, g4ops

using Geom4hep, Geant4, Libdl
using Geant4.SystemOfUnits: deg

const g4keep = Any[]                          # Geant4 objects that Julia must not delete
g4k(x) = (push!(g4keep, x); x)
const G4P = G4ThreeVector
g4v2(ps) = (v = StdVector{CLHEP!Hep2Vector}(); for (a, b) in ps push!(v, CLHEP!Hep2Vector(a, b)) end; v)

#---The helper library----------------------------------------------------------------------------
function g4bench_library()
    g4dir = Geant4.Geant4_jll.artifact_dir
    src = joinpath(@__DIR__, "G4SolidBench.cc")
    lib = joinpath(mkpath(joinpath(first(DEPOT_PATH), "scratchspaces", "Geom4hep", "g4bench")),
                   "G4SolidBench-" * string(hash((g4dir, read(src))), base=16) * "." * Libdl.dlext)
    if !isfile(lib)
        cxx = get(ENV, "CXX", "c++")
        run(`$cxx -O2 -std=c++17 -shared -fPIC -o $lib $src -I$(joinpath(g4dir, "include", "Geant4"))
             -L$(joinpath(g4dir, "lib")) -lG4geometry -lG4global -lG4clhep -Wl,-rpath,$(joinpath(g4dir, "lib"))`)
    end
    return Libdl.dlopen(lib)
end
const g4lib = g4bench_library()
const g4time_ptr = Libdl.dlsym(g4lib, :g4bench_time)
const g4tess_ptr = Libdl.dlsym(g4lib, :g4bench_tessellated)

_solidptr(s) = Ptr{Cvoid}(s.cpp_object)       # the classes of the solids derive only from G4VSolid

#---The solids of the cases of vecgeom_suite------------------------------------------------------
function g4tessellated(name, facets)
    nv = Cint[length(f) for f in facets]
    v = Float64[c for f in facets for p in f for c in p]
    Ptr{Cvoid}(ccall(g4tess_ptr, Ptr{Cvoid}, (Cstring, Ptr{Float64}, Ptr{Cint}, Cint), name, v, nv, length(nv)))
end

# The facets of the tessellated sphere of the suite (Geom4hep._tessellated_orb), with quadrangles
function g4tessellated_orb(r, ngrid)
    vtx(i, j) = (r * sinpi(i / ngrid) * cospi(2j / ngrid), r * sinpi(i / ngrid) * sinpi(2j / ngrid), r * cospi(i / ngrid))
    facets = Vector{NTuple{3,Float64}}[]
    for i in 0:ngrid-1, j in 0:ngrid-1
        if i == 0
            push!(facets, [(0.0, 0.0, Float64(r)), vtx(1, j), vtx(1, j + 1)])
        elseif i == ngrid - 1
            push!(facets, [vtx(i, j), (0.0, 0.0, -Float64(r)), vtx(i, j + 1)])
        else
            push!(facets, [vtx(i, j), vtx(i + 1, j), vtx(i + 1, j + 1), vtx(i, j + 1)])
        end
    end
    g4tessellated("g4b_tessellated", facets)
end

const g4polycones = Dict(0 => ([0.1, 0, 0, 0.2], [1, 2, 2, 1.5], [-1, -0.5, 0.5, 10]),
                         1 => ([0.2, 0], [1, 1.5], [-1, 3]),
                         2 => ([0, 0, 0, 0], [1, 2, 2, 1.5], [-1, -0.5, 0.5, 10]),
                         3 => ([0.1, 0.2, 0.2, 0.5], [1, 2, 2, 1.5], [-1, -0.5, 0.5, 10]))
const g4polyhedra = Dict(0 => (5, [0, 0, 0, 0, 0], [2, 3, 2, 3, 2], [-4, -2, 0, 2, 4], 0, 360),
                         1 => (5, [1, 0.75, 0.5, 0.75, 1], fill(1.5, 5), [-4, -1, 0, 1, 4], 0, 360),
                         2 => (5, [1, 0.75, 0.5, 0.75, 1], fill(1.5, 5), [-4, -1, 0, 1, 4], 15, 45),
                         3 => (5, [1, 0.75, 0.5, 0.75, 1], fill(1.5, 5), [-4, -1, 0, 1, 4], 15, 340),
                         4 => (6, fill(1, 17), [2, 2, 3, 3, 2, 2, 3, 3, 2, 2, 3, 3, 2, 2, 3, 3, 2], collect(-8:8), 0, 360),
                         5 => (5, [0, 1, 0.5, 1, 0], [1, 2, 2, 2.5, 1], [-2, -1, 1, 1, 2], 15, 340))
const g4gentraps = Dict(0 => ([-3, -2.5, 3, 2.5, -2, -2, 2, 2], [-2.5, 3, 2.5, -3, -2, 2, 2, -2], 10),
                        1 => ([-3, -3, 3, 3, -2, -2, 2, 2], [-3, 3, 3, -3, -2, 2, 2, -2], 10),
                        2 => ([0.896627857949204, -0.948748880854048, -1.63491584809173, 1.46457499100965,
                               -5.65714565287452, -7.50463942638245, -23.6312418315791, -20.5248321431158],
                              [613.710713143274, 613.710713143274, 2000.80727630046, 2000.80727630046,
                               616.052231799555, 616.052231799555, 2008.45977950464, 2008.45977950464], 7.08333333333333))
_type(name) = parse(Int, last(split(name)))

"""
    g4solid(b::ShapeBenchmark)

The Geant4 solid (a pointer to its G4VSolid) of the case `b` of `vecgeom_suite`, or `nothing`.
"""
function g4solid(b::ShapeBenchmark)
    s, name = b.shape, b.name
    solid = if name == "Box"
        G4Box("g4b_box", s.fDimensions...)
    elseif name == "Trd"
        G4Trd("g4b_trd", s.x1, s.x2, s.y1, s.y2, s.z)
    elseif startswith(name, "Trap")
        G4Trap("g4b_trap", s.z, s.θ, s.ϕ, s.y1, s.x1, s.x2, s.α1, s.y2, s.x3, s.x4, s.α2)
    elseif name == "Para"
        G4Para("g4b_para", 20, 30, 40, 30deg, 15deg, 30deg)
    elseif name == "Tube"
        G4Tubs("g4b_tube", s.rmin, s.rmax, s.z, s.ϕ₀, s.Δϕ)
    elseif name == "Cone"
        G4Cons("g4b_cone", s.rmin1, s.rmax1, s.rmin2, s.rmax2, s.z, s.ϕ₀, s.Δϕ)
    elseif name == "CutTube"
        t = s.tube
        G4CutTubs("g4b_cuttube", t.rmin, t.rmax, s.z, t.ϕ₀, t.Δϕ, G4P(s.planes[1].normal...), G4P(s.planes[2].normal...))
    elseif name == "Sphere"
        G4Sphere("g4b_sphere", s.rmin, s.rmax, s.ϕ₀, s.Δϕ, s.θ₀, s.Δθ)
    elseif name == "Orb"
        G4Orb("g4b_orb", s.rmax)
    elseif startswith(name, "Polycone")
        rmin, rmax, z = g4polycones[_type(name)]
        G4Polycone("g4b_polycone", 0, 2π, length(z), Float64.(z), Float64.(rmin), Float64.(rmax))
    elseif startswith(name, "Polyhedron")
        n, rmin, rmax, z, ϕ₀, Δϕ = g4polyhedra[_type(name)]
        G4Polyhedra("g4b_polyhedra", ϕ₀ * deg, Δϕ * deg, n, length(z), Float64.(z), Float64.(rmin), Float64.(rmax))
    elseif name == "Torus"
        G4Torus("g4b_torus", s.rmin, s.rmax, s.rtor, s.ϕ₀, s.Δϕ)
    elseif name == "MultiUnion"
        mu = G4MultiUnion("g4b_multiunion")
        for (box, t) in zip(s.shapes, s.transformations)
            # t is the frame transformation p' = R (p - t) of the box: the node has the rotation R'
            R = t.rotation
            rot = G4RotationMatrix(G4P(R[1, :]...), G4P(R[2, :]...), G4P(R[3, :]...))   # columns of R'
            AddNode(mu, g4k(G4Box("g4b_mubox", box.fDimensions...)), G4Transform3D(rot, G4P(t.translation...)))
        end
        Voxelize(mu)
        mu
    elseif name == "EllipticalTube"
        G4EllipticalTube("g4b_etube", s.dx, s.dy, s.dz)
    elseif name == "Ellipsoid"
        G4Ellipsoid("g4b_ellipsoid", s.dx, s.dy, s.dz, s.zbottom, s.ztop)
    elseif name == "EllipticalCone"
        G4EllipticalCone("g4b_econe", s.a, s.b, s.h, s.dz)
    elseif name == "Paraboloid"
        G4Paraboloid("g4b_paraboloid", s.dz, s.rlo, s.rhi)
    elseif name == "Hype"
        G4Hype("g4b_hype", s.rmin, s.rmax, s.inst, s.outst, s.dz)
    elseif name == "Tet"
        G4Tet("g4b_tet", G4P(0, 0, 2), G4P(0, 0, 0), G4P(2, 0, 0), G4P(0, 2, 0))
    elseif startswith(name, "GenTrap")
        xs, ys, z = g4gentraps[_type(name)]
        G4GenericTrap("g4b_gentrap", z, g4v2(zip(xs, ys)))
    elseif name == "Extruded"
        G4ExtrudedSolid("g4b_extruded", g4v2([(20cos(i * π / 4), 20sin(i * π / 4)) for i in 0:7]), 20.,
                        CLHEP!Hep2Vector(0, 0), 1.0, CLHEP!Hep2Vector(0, 0), 1.0)
    elseif name == "Tessellated"
        return g4tessellated_orb(100, 10)
    else
        return nothing
    end
    return _solidptr(g4k(solid))
end

#---Timing----------------------------------------------------------------------------------------
const g4ops = (:inside, :contains, :distance_to_in, :safety_to_in, :distance_to_out, :safety_to_out)

_flat(v) = reinterpret(Float64, v)            # a vector of Point3{Float64} or Vector3{Float64}

"""
    benchmark_g4solid(solid, b::ShapeBenchmark; nrep=b.nrep)

Time the functions of the Geant4 `solid` with the points of `benchmark_samples` for the case `b`.
Returns a named tuple, by function, of (ns per call, results).
"""
function benchmark_g4solid(solid::Ptr{Cvoid}, b::ShapeBenchmark{Float64}; nrep=b.nrep)
    smp = benchmark_samples(b.shape; world=b.world, placement=b.placement, npoints=b.npoints)
    R, t = b.placement.rotation, b.placement.translation
    tr = Float64[vec(Matrix(R)')..., t...]   # R by rows, then t
    args = ((smp.pin, smp.pin), (smp.pin, smp.pin), (smp.ptoin, smp.dtoin), (smp.ptoin, smp.ptoin),
            (smp.ptoout, smp.dtoout), (smp.ptoout, smp.ptoout))
    n = b.npoints
    res = map(enumerate(args)) do (op, (p, d))
        out = Vector{Float64}(undef, n)
        call(r) = ccall(g4time_ptr, Float64, (Ptr{Cvoid}, Cint, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Cint, Cint, Ptr{Float64}),
                        solid, op - 1, tr, _flat(p), _flat(d), n, r, out)
        call(1)                                # warm up
        (ns = 1e9 * call(nrep) / (n * nrep), out = out)
    end
    return NamedTuple{g4ops}(res)
end

# Agreement of the results of Geant4 and Geom4hep at the points of the benchmarks: the fraction of
# points with a different inside (kOutside, kSurface, kInside are 0, 1, 2 in Geant4 and 2, 1, 0 in
# Geom4hep) and with distances
# that differ by more than 1e-6 (relative, for distances larger than 1)
function g4agreement(g4, b::ShapeBenchmark{Float64})
    s, tr = b.shape, b.placement
    smp = benchmark_samples(s; world=b.world, placement=tr, npoints=b.npoints)
    g4inf(x) = x >= 9e99 ? Inf : x           # kInfinity
    differ(a, b) = !(isinf(a) && isinf(b)) && abs(a - b) > 1e-6 * max(1, abs(b))
    frac(v) = count(v) / length(v)
    (inside = frac(2 - inside(s, tr * p) != Int(g) for (p, g) in zip(smp.pin, g4.inside.out)),
     distance_to_in = frac(differ(g4inf(g), distance_to_in(s, tr * p, tr * d)) for (p, d, g) in zip(smp.ptoin, smp.dtoin, g4.distance_to_in.out)),
     distance_to_out = frac(differ(g4inf(g), distance_to_out(s, p, d)) for (p, d, g) in zip(smp.ptoout, smp.dtoout, g4.distance_to_out.out)))
end

end # module G4Bench
