#---Build a flat GeometryModel from a hierarchy of volumes----------------------------------------------
const MAX_NAV_DEPTH = 24     # maximum depth of the volume hierarchy supported by the navigator

mutable struct _ModelBuilder{T}
    kinds::Dict{DataType,Int}             # concrete flat shape type => kind
    arrays::Vector{Vector}                # one array per kind
    shaperefs::IdDict{Any,ShapeRef}       # tree shape => reference (shared shapes are stored once)
    depth::Dict{ShapeRef,Int}             # boolean nesting level of each shape
    volumes::Vector{FlatVolume}
    volidx::IdDict{Any,Int32}
    placements::Vector{FlatPlacement{T}}
    materials::Vector{FlatMaterial{T}}
    matidx::IdDict{Any,Int32}
    bvhnodes::Vector{BVHNode{T}}
    bvhindices::Vector{Int32}
    cones::Vector{Cone{T}}
    zoffsets::Vector{T}
    pgons::Vector{PolyhedraSection{T}}
    facets::Vector{TessFacet{T}}
    csg_components::Vector{CSGComponent{T}}
    csg_program::Vector{Int32}
    bvh_threshold::Int
    frames::IdDict{Any,Any}               # tree shape => (stored shape, offset of its frame)
end

function _ModelBuilder{T}(bvh_threshold) where T
    _ModelBuilder{T}(Dict{DataType,Int}(), Vector[], IdDict{Any,ShapeRef}(), Dict{ShapeRef,Int}(),
                     FlatVolume[], IdDict{Any,Int32}(), FlatPlacement{T}[], FlatMaterial{T}[], IdDict{Any,Int32}(),
                     BVHNode{T}[], Int32[], Cone{T}[], T[], PolyhedraSection{T}[], TessFacet{T}[], CSGComponent{T}[], Int32[], bvh_threshold, IdDict{Any,Any}())
end

function _store!(b::_ModelBuilder, flat, depth::Int)
    S = typeof(flat)
    isbitstype(S) || error("Shape type $S is not isbits and cannot be stored in a GeometryModel")
    kind = get!(b.kinds, S) do
        push!(b.arrays, S[])
        length(b.arrays)
    end
    push!(b.arrays[kind], flat)
    ref = ShapeRef(kind, length(b.arrays[kind]))
    b.depth[ref] = depth
    return ref
end

_aabb(shape, t::Transformation3D) = AABB(transform_extent(extent(shape), t)...)
function _tol_aabb(shape, t::Transformation3D{T}) where T
    tol = Vector3{T}(tolerance(T), tolerance(T), tolerance(T))
    lo, hi = transform_extent(extent(shape), t)
    AABB{T}(lo - tol, hi + tol)
end

#---Frames of the shapes-----------------------------------------------------------------------------------
#   A small segment of a large sphere (e.g. a flat mirror with a radius of kilometres) is stored in a
#   frame with its origin near the segment (see `recenter`), so that the coordinates of the points
#   near it are small, which is needed for the precision in Float32. Likewise, a boolean shape far
#   from its origin (e.g. with such a segment) gets a CSG frame at the centre of its extent. The
#   transformations of their placements (or CSG components) and of the daughters of their volumes
#   are adjusted.
function _frame!(b::_ModelBuilder{T}, shape) where T
    get!(b.frames, shape) do
        shape isa Sphere{T} && return recenter(shape)
        shape isa _BooleanLike{T} && return (shape, _far_offset(T, extent(shape)...))
        return (shape, zero(Vector3{T}))
    end::Tuple{Any,Vector3{T}}
end

# Extent of a shape in its frame in the model (padded for the rounding of a moved frame)
function _frame_extent(b::_ModelBuilder{T}, shape) where T
    stored, o = _frame!(b, shape)
    (iszero(o) || stored !== shape) && return extent(stored)      # same frame, or a recentered sphere
    lo, hi = extent(shape)
    O = Float64.(o)
    pad = 4 * Float64(eps(T)) * norm(O)
    return Point3{T}((Float64.(lo) .- O .- pad)...), Point3{T}((Float64.(hi) .- O .+ pad)...)
end
_frame_aabb(b::_ModelBuilder, shape, t::Transformation3D) = AABB(transform_extent(_frame_extent(b, shape), t)...)
function _frame_tol_aabb(b::_ModelBuilder{T}, shape, t::Transformation3D{T}) where T
    tol = Vector3{T}(tolerance(T), tolerance(T), tolerance(T))
    lo, hi = transform_extent(_frame_extent(b, shape), t)
    AABB{T}(lo - tol, hi + tol)
end

# A transformation `t` (frame A -> frame B) when the origin of A moves by `oa` and the one of B by `ob`:
# p_B - ob = R (p_A + oa - t) - ob = R (p_A - t'), with t' = t - oa + Rᵀ ob
function _shift_transformation(t::Transformation3D{T}, oa::Vector3{T}, ob::Vector3{T}) where T
    iszero(oa) && iszero(ob) && return t
    Transformation3D{T}(t.rotation, t.translation - oa + ob * t)
end

#---Conversion of shapes---------------------------------------------------------------------------------
function _add_shape!(b::_ModelBuilder{T}, shape) where T
    haskey(b.shaperefs, shape) && return b.shaperefs[shape]
    ref = _convert_shape!(b, first(_frame!(b, shape)))
    b.shaperefs[shape] = ref
    return ref
end

_convert_shape!(b::_ModelBuilder{T}, shape::Union{Box{T},Trd{T},Trap{T},Tube{T},Cone{T},CutTube{T},Sphere{T},Torus{T},EllipticalTube{T},Ellipsoid{T},EllipticalCone{T},Paraboloid{T},Hype{T}}) where T = _store!(b, shape, 0)
_convert_shape!(b::_ModelBuilder{T}, shape::NoShape{T}) where T = _store!(b, FlatNoShape{T}(), 0)

function _convert_shape!(b::_ModelBuilder{T}, shape::Polycone{T}) where T
    first = length(b.cones)
    append!(b.cones, shape.sections)
    append!(b.zoffsets, shape.zᵢ)
    _store!(b, FlatPolycone{T}(first, length(shape.sections), shape.ϕ₀, shape.Δϕ), 0)
end

function _convert_shape!(b::_ModelBuilder{T}, shape::Polyhedra{T}) where T
    first = length(b.pgons)
    append!(b.pgons, shape.sections)
    _store!(b, FlatPolyhedra{T}(first, length(shape.sections), shape.nsides, shape.ϕ₀, shape.Δϕ, shape.fullϕ, shape.wedge), 0)
end

function _convert_shape!(b::_ModelBuilder{T}, shape::Tessellated{T}) where T
    first = length(b.facets)
    append!(b.facets, shape.facets)
    _store!(b, FlatTessellated{T}(first, length(shape.facets), shape.lo, shape.hi), 0)
end

# Boolean shapes become CSG programs over primitive components
const _BooleanLike{T} = Union{BooleanShape{T}, MultiUnion{T}}

# Emit the program of `shape`, placed with `t` (CSG frame -> shape frame). Returns the stack depth used.
function _emit_csg!(b::_ModelBuilder{T}, comps, prog, shape, t::Transformation3D{T}) where T
    if shape isa BooleanShape
        op = shape isa BooleanUnion ? CSG_UNION : shape isa BooleanSubtraction ? CSG_SUBTRACTION : CSG_INTERSECTION
        dl = _emit_csg!(b, comps, prog, shape.left, t)
        dr = _emit_csg!(b, comps, prog, shape.right, shape.transformation * t)
        push!(prog, op)
        return max(dl, dr + 1)
    elseif shape isa MultiUnion
        depth = 0
        for i in 1:ncomponents(shape)
            d = _emit_csg!(b, comps, prog, shape.shapes[i], shape.transformations[i] * t)
            depth = max(depth, d + (i > 1))
            i > 1 && push!(prog, CSG_UNION)
        end
        return depth
    else
        _, o = _frame!(b, shape)
        ts = _shift_transformation(t, zero(Vector3{T}), o)
        push!(comps, CSGComponent{T}(_add_shape!(b, shape), ts, _frame_tol_aabb(b, shape, ts)))
        push!(prog, Int32(length(comps)))
        return 1
    end
end

function _convert_shape!(b::_ModelBuilder{T}, shape::_BooleanLike{T}) where T
    comps, prog = CSGComponent{T}[], Int32[]
    _, o = _frame!(b, shape)                       # the CSG frame (origin at o in the frame of the shape)
    depth = _emit_csg!(b, comps, prog, shape, _shift_transformation(one(Transformation3D{T}), o, zero(Vector3{T})))
    depth <= CSG_MAX_STACK || error("Boolean shape too complex: the CSG program needs a stack of $depth > $CSG_MAX_STACK")
    # a chain of subtractions A - B₁ - B₂ - ... (the program 1 2 - 3 - ... n -) or a union of components
    # A ∪ B ∪ C ... (1 2 ∪ 3 ∪ ... n ∪, e.g. a MultiUnion, with a BVH over its components)
    n = length(comps)
    chainof(op) = n >= 2 && prog == Int32[1; reduce(vcat, ([k, op] for k in 2:n))]
    kind = chainof(CSG_SUBTRACTION) ? CSG_SUBCHAIN : chainof(CSG_UNION) ? CSG_UNIONS : CSG_GENERIC
    bvh = kind == CSG_UNIONS ? flatten_bvh!(b.bvhnodes, b.bvhindices, build_bvh([c.aabb for c in comps])) : Int32(0)
    csg = FlatCSG{T}(length(b.csg_components), n, length(b.csg_program), length(prog),
                     _frame_tol_aabb(b, shape, one(Transformation3D{T})), kind, bvh)
    append!(b.csg_components, comps)
    append!(b.csg_program, prog)
    _store!(b, csg, 1)
end

_convert_shape!(b::_ModelBuilder, shape) = error("Shape $(typeof(shape)) is not supported in a GeometryModel")

#---Materials, volumes and BVHs--------------------------------------------------------------------------
function _add_material!(b::_ModelBuilder{T}, mat) where T
    get!(b.matidx, mat) do
        push!(b.materials, FlatMaterial{T}(mat.density, mat.radlen, mat.nuclen, mat.electrondensity))
        Int32(length(b.materials))
    end
end

function _add_volume!(b::_ModelBuilder{T}, vol::Volume{T}, depth::Int) where T
    depth < MAX_NAV_DEPTH || error("The volume hierarchy is deeper than $MAX_NAV_DEPTH levels")
    haskey(b.volidx, vol) && return b.volidx[vol]
    vol.shape isa Aggregate && error("Volume $(vol.label) is an assembly: assemblies can only be placed")
    push!(b.volumes, FlatVolume(ShapeRef(0, 0), 0, 0, 0, 0))     # reserve the slot (preorder numbering)
    idx = Int32(length(b.volumes))
    b.volidx[vol] = idx
    shape = _add_shape!(b, vol.shape)
    _, o = _frame!(b, vol.shape)
    material = _add_material!(b, vol.material)
    # daughters are stored contiguously
    first = Int32(length(b.placements))
    n = length(vol.daughters)
    shifted = !iszero(o)
    for d in vol.daughters
        _, od = _frame!(b, d.volume.shape)
        if iszero(o) && iszero(od)
            push!(b.placements, FlatPlacement{T}(0, d.transformation, d.aabb))
        else
            shifted = true
            t = _shift_transformation(d.transformation, o, od)
            push!(b.placements, FlatPlacement{T}(0, t, _frame_aabb(b, d.volume.shape, t)))
        end
    end
    bvh = n <= b.bvh_threshold ? Int32(0) :
          shifted ? flatten_bvh!(b.bvhnodes, b.bvhindices, build_bvh([b.placements[first + i].aabb for i in 1:n]), i -> first + Int32(i)) :
          _add_bvh!(b, vol, first)
    for (i, d) in enumerate(vol.daughters)
        dv = _add_volume!(b, d.volume, depth + 1)
        p = b.placements[first + i]
        b.placements[first + i] = FlatPlacement{T}(dv, p.transformation, p.aabb)
    end
    b.volumes[idx] = FlatVolume(shape, material, first, n, bvh)
    return idx
end

# Number of levels of placements below the world: the length of the paths of the NavStates. A volume
# can be placed at several depths, so this is the height of the graph, not the depths seen first.
function _hierarchy_depth(volumes, placements)
    height = zeros(Int, length(volumes))         # 0: not computed yet, else height + 1
    function h(v)
        height[v] > 0 && return height[v] - 1
        vol = volumes[v]
        hv = 0
        for k in 1:vol.ndaughters
            hv = max(hv, 1 + h(placements[vol.first_daughter + k].volume))
        end
        height[v] = hv + 1
        return hv
    end
    depth = h(1)
    depth < MAX_NAV_DEPTH || error("The volume hierarchy is deeper than $MAX_NAV_DEPTH levels")
    return depth
end

# The BVH of the daughters, flattened into the arrays of the model (see FlatBVH.jl)
_add_bvh!(b::_ModelBuilder{T}, vol::Volume{T}, first::Int32) where T =
    flatten_bvh!(b.bvhnodes, b.bvhindices, build_bvh(vol.daughters), i -> first + Int32(i))

"""
    close_geometry(world::Volume; bvh_threshold=4, with_index=false)

Build a flat [`GeometryModel`](@ref) from a hierarchy of volumes. Boolean shapes are converted to
CSG programs over primitive shapes, and a BVH is built for the daughters of volumes with more than
`bvh_threshold` daughters. Small segments of large spheres, and boolean shapes far from the origin of
their frame, are stored in a frame with its origin near them (see [`recenter`](@ref)), for the
precision in Float32 (e.g. the flat mirrors of the LHCb RICH1, spheres of kilometres).

With `with_index=true` it returns `(model, index)`, where `index.volumes[i]` is the `Volume` stored
as volume `i` of the model (the `volume` field of a `NavState`) and `index.materials[i]` the
`Material` with index `i` (see `material_index`). This allows to attach information to the volumes
and materials of the model, e.g. by name.
"""
function close_geometry(world::Volume{T}; bvh_threshold::Integer=4, with_index::Bool=false) where T
    b = _ModelBuilder{T}(bvh_threshold)
    _add_volume!(b, world, 0)
    shapes = Tuple(b.arrays)
    D = isempty(b.depth) ? 0 : maximum(values(b.depth))
    model = GeometryModel{T,D}(shapes, b.volumes, b.placements, b.materials, b.bvhnodes, b.bvhindices,
                               b.cones, b.zoffsets, b.pgons, b.facets, b.csg_components, b.csg_program,
                               Val(max(_hierarchy_depth(b.volumes, b.placements), 1)))
    with_index || return model
    volumes = Vector{Volume{T}}(undef, length(b.volumes))
    for (v, i) in b.volidx
        volumes[i] = v
    end
    materials = Vector{Material{T}}(undef, length(b.materials))
    for (m, i) in b.matidx
        materials[i] = m
    end
    return model, (volumes = volumes, materials = materials)
end
