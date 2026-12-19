module Geom4hepMakieExt

using Geom4hep
using Geom4hep: AbstractShape, Volume, Transformation3D, AABB, BVH, build_bvh, extent, inside,
                kInside, kOutside, distance_to_in, distance_to_out, Point3, Vector3, _gbpoint,
                shape_to_mesh
import Geom4hep: draw, draw!, draw_distance_to_in, draw_distance_to_out
using GeometryBasics: GeometryBasics, Mesh, coordinates, faces
using LinearAlgebra: normalize, det
using Makie

# Grey levels from light (outer volumes) to dark (deep daughters)
const colors = [Makie.RGBf(g, g, g) for g in range(0.95f0, 0.05f0, length=16)]

#---Colors of the materials------------------------------------------------------
# Colors by atomic number (as in Geant4.jl), for the mean atomic number of the material; the other
# numbers are grey
const element_colors = Dict{Int,Symbol}(
    3 => :silver, 4 => :slategray, 5 => :gray30, 6 => :gray30, 7 => :skyblue, 8 => :white,
    9 => :lightyellow, 10 => :orange, 11 => :silver, 12 => :silver, 13 => :silver, 14 => :yellow,
    16 => :yellowgreen, 20 => :gold, 22 => :lightgray, 24 => :darkgray, 26 => :orangered,
    29 => :blue, 47 => :lightgray, 79 => :gold, 82 => :lightyellow)

# Materials lighter than this (gases, vacuum, foams) are not drawn when coloring by material
const min_density = 0.25    # g/cm3

# Color of a volume at a level of the hierarchy, or nothing if it is not drawn
function volume_color(vol::Volume, level::Int, colorby::Symbol, wireframe::Bool)
    vol.shape isa Geom4hep.NoShape && return nothing
    i = clamp(level, 1, length(colors))
    grey = Makie.to_color(colors[wireframe ? end + 1 - i : i])
    colorby == :level && return grey
    colorby == :material || throw(ArgumentError("colorby must be :material or :level, not :$colorby"))
    mat = vol.material
    mat.density < min_density && return nothing
    isempty(mat.elements) && return grey                       # only a density
    # the mean atomic number: electrons per atom (as Geant4.jl)
    Z = round(Int, Geom4hep.electron_density(mat) / sum(Geom4hep.atoms_per_volume(mat)))
    return Makie.to_color(get(element_colors, Z, :gray))
end

#---Merged mesh of volumes-------------------------------------------------------
# Placements (volume, transformation to the world, color) of the volumes to draw. The world
# (level 1) is not drawn, and only its daughters `selected` are.
function collect_placements!(placements::Vector, vol::Volume{T}, t::Transformation3D{T}, level::Int,
                             maxlevel::Int, colorby::Symbol, wireframe::Bool, selected=vol.daughters) where T
    if level > 1
        c = volume_color(vol, level, colorby, wireframe)
        c === nothing || push!(placements, (vol, t, c))
    end
    if level < maxlevel
        for daughter in selected
            collect_placements!(placements, daughter.volume, daughter.transformation * t, level + 1,
                                maxlevel, colorby, wireframe)
        end
    end
    return placements
end

#---Clipping----------------------------------------------------------------------
# The region removed by `clip` (as in Geant4.jl): the points with positive coordinates along the
# clipped axes, e.g. x > 0 and y > 0 for :xy. It is a box (the cutter) larger than the world, placed
# in the world with `placement`, slightly beyond the planes of the axes (by `eps`) to avoid
# coplanar faces with the volumes that end at these planes.
struct Clipper{T}
    axes::Vector{Int}
    cutter::Geom4hep.Box{T}
    placement::Transformation3D{T}
    eps::T
end

function Clipper(world::Volume{T}, clip::Symbol) where T
    clip in (:x, :y, :z, :xy, :xz, :yz, :xyz) ||
        throw(ArgumentError("clip must be :none, :x, :y, :z, :xy, :xz, :yz or :xyz, not :$clip"))
    axes = [findfirst(c, "xyz") for c in String(clip)]
    lo, hi = extent(world.shape)
    half = max.(abs.(lo), abs.(hi))
    half = half .+ max(maximum(half) / 10, T(1))                 # margin
    eps = max(maximum(half) * T(1e-6), T(1e-2))
    offset = [a in axes ? half[a] - eps : zero(T) for a in 1:3]
    Clipper{T}(axes, Geom4hep.Box{T}(half...), Transformation3D{T}(offset...), eps)
end

# The local mesh of a placement (the mesh of its shape, or of its shape minus the cutter if it
# crosses the clipped region), or nothing if it is all in the clipped region. `local_mesh` makes the
# mesh of a shape, and `mesh_points` gives its points.
function clipped_mesh(vol::Volume{T}, t::Transformation3D{T}, cache::Dict, clipper,
                      local_mesh, mesh_points) where T
    m = get!(() -> local_mesh(vol.shape), cache, vol.id)
    clipper === nothing && return m
    # bounding box of the points in the world, along the clipped axes
    lo = fill(T(Inf), 3)
    hi = fill(T(-Inf), 3)
    for p in mesh_points(m)
        pw = Point3{T}(p) * t
        lo .= min.(lo, pw)
        hi .= max.(hi, pw)
    end
    isempty(mesh_points(m)) && return m
    # The volumes that end within eps of the planes of the region are not cut: cutting them would
    # remove (or leave) a sliver of width eps along a face parallel to the cutter, which is fragile
    # in single precision (e.g. volumes that end at the plane x = 0 in the other quadrants)
    all(a -> lo[a] >= -clipper.eps, clipper.axes) && return nothing       # all in the region
    any(a -> hi[a] <= clipper.eps, clipper.axes) && return m              # all outside
    # placement of the cutter in the frame of the volume: world -> cutter after local -> world
    cut = Geom4hep.BooleanSubtraction(vol.shape, clipper.cutter, clipper.placement * inv(t))
    return local_mesh(cut)
end

#---Merged mesh of volumes----------------------------------------------------------
# A single mesh (triangles with normals and colors at the vertices) of all the placements. The mesh
# of each volume is computed once, whatever its number of placements (except the ones clipped). A
# single mesh is also drawn with the triangles sorted by depth by the backends without a depth
# buffer (CairoMakie).
function merged_mesh(placements::Vector{Tuple{Volume{T},Transformation3D{T},Makie.RGBAf}}, clipper) where T
    cache = Dict{Int,Any}()
    points = GeometryBasics.Point3{T}[]
    normals = GeometryBasics.Vec3f[]
    colors = Makie.RGBAf[]
    tris = GeometryBasics.TriangleFace{Int}[]
    for (vol, t, color) in placements
        m = clipped_mesh(vol, t, cache, clipper, shape_to_mesh, coordinates)
        m === nothing && continue
        offset = length(points)
        for p in coordinates(m)
            push!(points, _gbpoint(Point3{T}(p) * t))
            push!(colors, color)
        end
        for n in m.normal
            push!(normals, GeometryBasics.Vec3f(Vector3{T}(n) * t))
        end
        reflected = det(t.rotation.mat) < 0
        for f in faces(m)
            push!(tris, reflected ?
                GeometryBasics.TriangleFace{Int}(f[1] + offset, f[3] + offset, f[2] + offset) :
                f .+ offset)
        end
    end
    return Mesh(points, tris; normal=normals), colors
end

# The edges of the faces of a shape (without the diagonals of triangles), as pairs of points
function shape_edges(shape::AbstractShape{T}) where T
    m = GeometryBasics.mesh(shape)
    pts = Point3{T}.(coordinates(m))
    segs = Point3{T}[]
    for f in faces(m), i in eachindex(f)
        push!(segs, pts[f[i]], pts[f[mod1(i + 1, length(f))]])
    end
    return segs
end

# The edges of all the placements, as pairs of points for linesegments, and their colors
function merged_edges(placements::Vector{Tuple{Volume{T},Transformation3D{T},Makie.RGBAf}}, clipper) where T
    cache = Dict{Int,Any}()
    segments = GeometryBasics.Point3{T}[]
    colors = Makie.RGBAf[]
    for (vol, t, color) in placements
        local_segments = clipped_mesh(vol, t, cache, clipper, shape_edges, identity)
        local_segments === nothing && continue
        for p in local_segments
            push!(segments, _gbpoint(p * t))
            push!(colors, color)
        end
    end
    return segments, colors
end

#---Draw a Volume---------------------------------------------------------------
function draw!(s::LScene, vol::Volume{T}; wireframe::Bool=false, bvh::Bool=false, maxlevel::Int64=999,
               colorby::Symbol=(wireframe ? :level : :material), clip::Symbol=:none, daughters=:, kwargs...) where T
    clipper = clip == :none ? nothing : Clipper(vol, clip)
    selected = vol.daughters[daughters isa Integer ? (daughters:daughters) : daughters]
    placements = collect_placements!(Tuple{Volume{T},Transformation3D{T},Makie.RGBAf}[], vol,
                                     one(Transformation3D{T}), 1, maxlevel, colorby, wireframe, selected)
    if !isempty(placements)
        if wireframe
            segments, colors = merged_edges(placements, clipper)
            linesegments!(s, segments; color=colors, kwargs...)
        else
            m, colors = merged_mesh(placements, clipper)
            mesh!(s, m; color=colors, kwargs...)
        end
    end
    if bvh && maxlevel > 1 && !isempty(selected)
        for daughter in selected
            draw!(s, Geom4hep.AABB(daughter))
        end
        draw!(s, build_bvh(selected))
    end
    return s
end

function draw(vol::Volume{T}; kwargs...) where T
    fig = Figure(size=(1280, 720))
    s = LScene(fig[1,1])
    draw!(s, vol; kwargs...)
    return fig
end

#---Draw a Shape---------------------------------------------------------------
function draw!(s::LScene, shape::AbstractShape; wireframe::Bool=false, kwargs...)
    m = wireframe ? GeometryBasics.mesh(shape) : shape_to_mesh(shape)
    if wireframe
        wireframe!(s, m; kwargs...)
    else
        mesh!(s, m; color=colors[2], transparency=true, kwargs...)
    end
    return s
end

function draw(shape::AbstractShape; wireframe::Bool=false, kwargs...)
    fig = Figure()
    s = LScene(fig[1,1])
    draw!(s, shape; wireframe, kwargs...)
    return fig
end

#---Draw a AABB------------------------------------------------------------------
function draw!(s::LScene, aabb::AABB; color=:blue, kwargs...)
    wireframe!(s, Mesh(_gbpoint.(coordinates(aabb)), faces(aabb)); color, kwargs...)
    return s
end

function draw!(s::LScene, bvh::BVH; color=:green, kwargs...)
    if isempty(bvh.children)
        draw!(s, bvh.aabb; color, kwargs...)
    else
        for c in bvh.children
            draw!(s, c; color, kwargs...)
        end
    end
    return s
end

function draw(bvh::BVH; color=:green, kwargs...)
    fig = Figure()
    s = LScene(fig[1,1])
    draw!(s, bvh; color, kwargs...)
    return fig
end

#---Testing functions------------------------------------------------------------
function draw_distance_to_out(shape::AbstractShape{T}, N::Integer) where T<:AbstractFloat
    low, hi = extent(shape)
    dim = hi - low
    points = (low + rp * dim for rp in rand(Vector3{T}, N))
    result = Vector{Point3{T}}()
    for point in points
        if inside(shape, point) == kInside
            dir = normalize(rand(Vector3{T}) + Vector3{T}(-.5,-.5,-.5))
            push!(result, point + dir * distance_to_out(shape, point, dir))
        end
    end
    fig = Figure()
    s = LScene(fig[1, 1])
    scatter!(s, _gbpoint.(result), color=:black, markersize=1)
    scatter!(s, _gbpoint.([low, hi]), color=:blue, markersize=10)
    return fig
end

function draw_distance_to_in(shape::AbstractShape{T}, N::Integer) where T<:AbstractFloat
    low, hi = extent(shape)
    dim = hi - low
    low -= dim/10
    hi  += dim/10
    dim = hi - low
    points = (low + rp * dim for rp in rand(Vector3{T}, N))
    dirs = normalize.(rand(Vector3{T}, N) .+ Ref(Vector3{T}(-.5,-.5,-.5)))
    result = Vector{Point3{T}}()
    for (point, dir) in zip(points, dirs)
        if inside(shape, point) == kOutside
            dist = distance_to_in(shape, point, dir)
            if dist != Inf
                push!(result, point + dir * dist)
            end
        end
    end
    fig = Figure()
    s = LScene(fig[1, 1])
    scatter!(s, _gbpoint.(result), color=:black, markersize=1)
    scatter!(s, _gbpoint.([extent(shape)...]), color=:blue, markersize=10)
    return fig
end

end # module
