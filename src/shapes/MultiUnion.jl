#---MultiUnion--------------------------------------------------------------------------------------
#   Union of any number of shapes, each one with its own placement (equivalent to G4MultiUnion), with
#   a BVH over the bounding boxes of the components (flat, see FlatBVH.jl). In a flat GeometryModel a
#   MultiUnion is a CSG union of its components (with its own BVH, see model/CSG.jl).
"""
    MultiUnion{T}(shapes, transformations)
    MultiUnion{T}()

Union of any number of shapes (as G4MultiUnion), each one placed with its transformation (as in
[`place_daughter!`](@ref)). Components can be added with [`add_component!`](@ref). The functions go
through a bounding volume hierarchy (BVH) over the bounding boxes of the components, rebuilt when a
component is added.
"""
struct MultiUnion{T<:AbstractFloat, VS<:AbstractVector, VT<:AbstractVector{Transformation3D{T}}, VA<:AbstractVector{AABB{T}},
                  VN<:AbstractVector{BVHNode{T}}, VE<:AbstractVector{Int32}} <: AbstractShape{T}
    shapes::VS              # component shapes
    transformations::VT     # placement of each component (`transformation * point` gives the component frame)
    aabbs::VA               # bounding box of each component in the frame of the MultiUnion (with tolerance)
    bvhnodes::VN            # BVH over the bounding boxes of the components (FlatBVH.jl), rooted at node 1
    bvhentries::VE          # entries of its leaves: indices of the components
end

#---Constructors-------------------------------------------------------------------------------------
function MultiUnion{T}(shapes::AbstractVector, transformations::AbstractVector{Transformation3D{T}}) where T<:AbstractFloat
    @assert length(shapes) == length(transformations) "Different number of shapes and transformations"
    tol = Vector3{T}(tolerance(T), tolerance(T), tolerance(T))
    aabbs = [(e = transform_extent(extent(s), t); AABB{T}(e[1] - tol, e[2] + tol)) for (s, t) in zip(shapes, transformations)]
    mu = MultiUnion{T,Vector{TreeOperand{T}},Vector{Transformation3D{T}},Vector{AABB{T}},Vector{BVHNode{T}},Vector{Int32}}(
        collect(TreeOperand{T}, shapes), collect(transformations), aabbs, BVHNode{T}[], Int32[])
    _build_bvh!(mu)
end
MultiUnion{T}() where T<:AbstractFloat = MultiUnion{T}(TreeOperand{T}[], Transformation3D{T}[])
MultiUnion(shapes::AbstractVector{<:AbstractShape{T}}, transformations::AbstractVector{Transformation3D{T}}) where T = MultiUnion{T}(shapes, transformations)

# (Re)build the BVH over the components
function _build_bvh!(mu::MultiUnion{T}) where T
    empty!(mu.bvhnodes); empty!(mu.bvhentries)
    isempty(mu.aabbs) || flatten_bvh!(mu.bvhnodes, mu.bvhentries, build_bvh(mu.aabbs))
    return mu
end

"""
    add_component!(mu::MultiUnion, shape, transformation=one(Transformation3D{T}))

Add a component to a MultiUnion built by the user.
"""
function add_component!(mu::MultiUnion{T}, shape::AbstractShape{T}, transformation::Transformation3D{T}=one(Transformation3D{T})) where T
    tol = Vector3{T}(tolerance(T), tolerance(T), tolerance(T))
    e = transform_extent(extent(shape), transformation)
    push!(mu.shapes, shape)
    push!(mu.transformations, transformation)
    push!(mu.aabbs, AABB{T}(e[1] - tol, e[2] + tol))
    return _build_bvh!(mu)
end

ncomponents(mu::MultiUnion) = length(mu.shapes)

#---Printing and Plotting----------------------------------------------------------------------------
function Base.show(io::IO, mu::MultiUnion{T}) where T
    print(io, "MultiUnion{$T} with ", ncomponents(mu), " components")
end

# The mesh of the union of the components (see csg_mesh)
function GeometryBasics.mesh(mu::MultiUnion{T}; facets::Integer=64) where T
    ncomponents(mu) == 0 && return GeometryBasics.Mesh(GeometryBasics.Point3{T}[], TriangleFace{Int}[])
    return csg_mesh(mu; facets)
end

#---Basic functions----------------------------------------------------------------------------------
function extent(mu::MultiUnion{T})::Tuple{Point3{T},Point3{T}} where T
    tol = Vector3{T}(tolerance(T), tolerance(T), tolerance(T))
    lo = Point3{T}(typemax(T), typemax(T), typemax(T))
    hi = Point3{T}(typemin(T), typemin(T), typemin(T))
    for bb in mu.aabbs
        lo = min.(lo, bb.min + tol)
        hi = max.(hi, bb.max - tol)
    end
    return (lo, hi)
end

capacity(mu::MultiUnion; npoints::Integer=1_000_000) = estimate_capacity(mu; npoints)
surface(mu::MultiUnion; npoints::Integer=1_000_000) = estimate_surface(mu; npoints)

# The components whose bounding box contains the point (through the BVH): `i, it = _next_at(mu, p, it)`
# from `it = _bvh_root(mu)`, until i == 0
@inline _bvh_root(mu::MultiUnion) = bvh_start(isempty(mu.bvhnodes) ? 0 : 1)
@inline _next_at(mu::MultiUnion, p, it) = bvh_next(mu.bvhnodes, mu.bvhentries, it, bb -> inside(bb, p), i -> inside(@inbounds(mu.aabbs[i]), p))

function inside(mu::MultiUnion{T}, point::Point3{T})::Int64 where T
    first_surface = 0
    i, it = _next_at(mu, point, _bvh_root(mu))
    while i != 0
        t = mu.transformations[i]
        pos = inside(mu.shapes[i], t * point)
        pos == kInside && return kInside
        if pos == kSurface
            if first_surface == 0
                first_surface = i
            else
                # two components touching with opposite normals: the point is inside the union  -)(-
                t1 = mu.transformations[first_surface]
                n1 = normal(mu.shapes[first_surface], t1 * point) * t1
                n2 = normal(mu.shapes[i], t * point) * t
                n1 ⋅ n2 < 0 && return kInside
            end
        end
        i, it = _next_at(mu, point, it)
    end
    return first_surface == 0 ? kOutside : kSurface
end

function normal(mu::MultiUnion{T}, point::Point3{T})::Vector3{T} where T
    # normal of a component on whose surface the point is, unless the point is inside another one
    n = zero(Vector3{T})
    i, it = _next_at(mu, point, _bvh_root(mu))
    while i != 0
        t = mu.transformations[i]
        pos = inside(mu.shapes[i], t * point)
        pos == kInside && return zero(Vector3{T})
        pos == kSurface && n ⋅ n == 0 && (n = normal(mu.shapes[i], t * point) * t)
        i, it = _next_at(mu, point, it)
    end
    return n
end

function distance_to_in(mu::MultiUnion{T}, point::Point3{T}, dir::Vector3{T})::T where T
    # The smallest distance to the components, through the BVH in front-to-back order: the nearer
    # child of a node is visited first, and a node entered beyond the best distance found so far is
    # not visited. In the flat BVH the children of the internal node k are k + 1 and the escape
    # index of k + 1.
    invdir = inv.(dir)
    distance = T(Inf)
    nodes, entries = mu.bvhnodes, mu.bvhentries
    isempty(nodes) && return distance
    stack = MVector{64,Int32}(undef)
    tstack = MVector{64,T}(undef)
    nstack = 1
    stack[1], tstack[1] = Int32(1), T(-Inf)
    while nstack > 0
        node, tnode = stack[nstack], tstack[nstack]
        nstack -= 1
        tnode < distance || continue
        n = @inbounds nodes[node]
        if n.count > 0                                    # leaf: the components
            for j in n.first:n.first + n.count - Int32(1)
                i = @inbounds entries[j]
                tin, tout = intersect_aabox_ray(mu.aabbs[i].min, mu.aabbs[i].max, point, dir, invdir)
                (tin <= tout && tout >= 0 && tin < distance) || continue
                t = mu.transformations[i]
                d = distance_to_in(mu.shapes[i], t * point, t * dir)
                d < distance && (distance = d)
            end
        else                                              # internal: push the farther child first
            l = node + Int32(1)
            r = @inbounds nodes[l].skip
            tl, ul = intersect_aabox_ray(nodes[l].aabb.min, nodes[l].aabb.max, point, dir, invdir)
            tr, ur = intersect_aabox_ray(nodes[r].aabb.min, nodes[r].aabb.max, point, dir, invdir)
            hitl = tl <= ul && ul >= 0 && tl < distance
            hitr = tr <= ur && ur >= 0 && tr < distance
            if hitl && hitr
                (a, ta), (b, tb) = tl <= tr ? ((r, tr), (l, tl)) : ((l, tl), (r, tr))
                stack[nstack + 1], tstack[nstack + 1] = a, ta
                stack[nstack + 2], tstack[nstack + 2] = b, tb
                nstack += 2
            elseif hitl
                nstack += 1; stack[nstack], tstack[nstack] = l, tl
            elseif hitr
                nstack += 1; stack[nstack], tstack[nstack] = r, tr
            end
        end
    end
    return distance
end

function distance_to_out(mu::MultiUnion{T}, point::Point3{T}, dir::Vector3{T})::T where T
    # Move to the furthest exit point of the components containing the current point, until the
    # point is outside all of them (overlapping or touching components are crossed). After the
    # first step the probe point is pushed beyond the exit point; with a grazing crossing it can
    # still be within the tolerance of a surface, and then the direction decides.
    distance = zero(T)        # distance to the last exit point found
    offset = zero(T)          # distance to the probe point (distances are measured from there)
    npoint = point
    for iteration in 1:ncomponents(mu) + 1
        dmax = T(-1)
        i, it = _next_at(mu, npoint, _bvh_root(mu))
        while i != 0
            t = mu.transformations[i]
            lpoint = t * npoint
            pos = inside(mu.shapes[i], lpoint)
            ldir = t * dir
            # a probe point on the surface of a component is only followed if the ray enters it
            if pos != kOutside && !(iteration > 1 && pos == kSurface && normal(mu.shapes[i], lpoint) ⋅ ldir >= 0)
                d = distance_to_out(mu.shapes[i], lpoint, ldir)
                d > dmax && (dmax = d)
            end
            i, it = _next_at(mu, npoint, it)
        end
        if dmax < 0                        # outside all components
            return iteration == 1 ? T(-1) : distance
        end
        distance = offset + dmax
        dmax == T(Inf) && return distance
        offset = distance + push_tolerance(T)
        npoint = point + offset * dir
    end
    return distance
end

function safety_to_in(mu::MultiUnion{T}, point::Point3{T})::T where T
    # the distance to the union is the smallest distance to the components (all are lower bounds);
    # a component whose box is farther than the best safety found so far cannot lower it
    safety = T(Inf)
    nodes, entries = mu.bvhnodes, mu.bvhentries
    node, j, jend = isempty(nodes) ? Int32(0) : Int32(1), Int32(1), Int32(0)
    while true
        while j <= jend
            i = @inbounds entries[j]
            j += Int32(1)
            _box_distance(mu.aabbs[i], point) < safety || continue
            s = safety_to_in(mu.shapes[i], mu.transformations[i] * point)
            s < safety && (safety = s)
        end
        node == 0 && break
        n = @inbounds nodes[node]
        if _box_distance(n.aabb, point) < safety
            if n.count > 0
                j, jend = n.first, n.first + n.count - Int32(1)
                node = n.skip
            else
                node += Int32(1)
            end
        else
            node = n.skip
        end
    end
    return safety
end

function safety_to_out(mu::MultiUnion{T}, point::Point3{T})::T where T
    # a ball inside one component is inside the union (the components whose box does not contain
    # the point do not contain it)
    safety = zero(T)
    i, it = _next_at(mu, point, _bvh_root(mu))
    while i != 0
        s = safety_to_out(mu.shapes[i], mu.transformations[i] * point)
        s > safety && (safety = s)
        i, it = _next_at(mu, point, it)
    end
    return safety
end

#---Operand types for shapes built by the user (union-split dispatch)--------------------------------
const TreeOperand{T} = Union{BaseShape{T}, BooleanShape{T}, MultiUnion{T}}
