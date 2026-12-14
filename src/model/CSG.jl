#---Boolean shapes of a flat GeometryModel as CSG expressions---------------------------------------------
#   A boolean shape (unions, subtractions, intersections and multi-unions, nested in any way) is stored
#   as a list of primitive components and a postfix program. The algorithms are generic and do not
#   recurse:
#   - inside: evaluate the program with a stack of inside/surface/outside values (2 bits per entry)
#   - distances: step from one component boundary to the next along the ray, and evaluate the program
#     at a point slightly beyond each boundary
#   - normal: normal of a component on whose surface the point is, checked by probing both sides
#   Chains of subtractions A - B₁ - B₂ - ... (most of the boolean shapes of detectors) and unions of
#   components A ∪ B ∪ C ... (MultiUnions) have fast paths: the distances step from lower bounds of the
#   boundaries of the shape instead of all the boundaries of the components, and the components of a
#   union are found through a BVH (stackless, as for the daughters of volumes).
#   Each primitive function is called from a few places only, so the size of the generated code does
#   not depend on the nesting of the boolean shapes.

"""
A boolean shape of a GeometryModel (view of a `FlatCSG` record).

The functions of the boolean shapes that are not inlined take the model and the record separately
(`_csg_f(model, csg, ...)`, called by an inlined `f(c::CSGShape, ...)`): a `CSGShape` contains a
copy of the model (the descriptors of all its arrays, about 600 bytes on GPUs), which would
otherwise be copied to the stack of the GPU threads at each call, as an argument passed by reference.
Inside them, `c` is rebuilt and only used through its fields or inlined functions, so the compiler
does not store it.
"""
struct CSGShape{T,M} <: AbstractShape{T}
    model::M
    csg::FlatCSG{T}
end

const CSG_MAX_STACK = 32       # 2 bits per entry in a UInt64

@inline _component(c::CSGShape, k) = @inbounds c.model.csg_components[c.csg.first_comp + k + 1]   # k is 0-based
@inline _primitive(f, c::CSGShape, comp::CSGComponent, args...) = dispatch(f, c.model, comp.ref, Val(0), args...)

@inline function _combine(op::Int32, a::UInt64, b::UInt64)::UInt64
    I, S, O = UInt64(kInside), UInt64(kSurface), UInt64(kOutside)
    if op == CSG_UNION
        (a == I || b == I) ? I : (a == S || b == S) ? S : O
    elseif op == CSG_INTERSECTION
        (a == O || b == O) ? O : (a == I && b == I) ? I : S
    else  # CSG_SUBTRACTION
        (a == O || b == I) ? O : (a == I && b == O) ? I : S
    end
end

#---Fast paths: exits from chains of subtractions (A - B₁ - B₂ - ...) and pairs (A - B, A ∩ B)---------
#   From a point inside the shape, the first boundary crossed is the exit: the distance to out is
#   min(distance_to_out(A), distance_to_in(Bᵢ)) for a chain of subtractions and min(distance_to_out(A),
#   distance_to_out(B)) for an intersection, as in Geant4 and VecGeom, with no probe points. The loop
#   (over the run-time number of components, so not unrolled) keeps a single call site of each
#   primitive function: the GPU compilers inline all of them, and Metal takes much longer to compile
#   a kernel when they are repeated.
@inline _pair_op(c::CSGShape) = @inbounds c.model.csg_program[c.csg.first_op + 3]
@inline _is_subchain(c::CSGShape) = c.csg.kind == CSG_SUBCHAIN
@inline _has_fast_exit(c::CSGShape) = _is_subchain(c) || (c.csg.ncomp == 2 && _pair_op(c) == CSG_INTERSECTION)

# The point is inside the shape (otherwise the result is -1 or meaningless, as for the primitives)
@inline _fast_distance_to_out(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T}) where T = _csg__fast_distance_to_out(c.model, c.csg, point, dir)
function _csg__fast_distance_to_out(model::M, csg::FlatCSG{T}, point::Point3{T}, dir::Vector3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    subtraction = _is_subchain(c)
    invdir = inv.(dir)
    dist = T(Inf)
    for k in 0:c.csg.ncomp-1
        comp = _component(c, k)
        if k >= 1 && subtraction         # distance to enter Bₖ, clamped to 0 on its surface moving in
            (inside(comp.aabb, point) || intersect(comp.aabb, point, dir, invdir)) || continue
            d = max(_primitive(distance_to_in, c, comp, comp.transformation * point, comp.transformation * dir), zero(T))
        else
            d = _primitive(distance_to_out, c, comp, comp.transformation * point, comp.transformation * dir)
            d < 0 && return T(-1)
        end
        dist = min(dist, d)
    end
    return dist
end

#---Unions of components (CSG_UNIONS)----------------------------------------------------------------
@inline _is_union(c::CSGShape) = c.csg.kind == CSG_UNIONS

# The components whose bounding box contains the point, through the BVH: `v, it = _comp_at(c, p, it)`
# from `it = bvh_start(c.csg.bvh)` until v == 0; v is the 1-based index of the component
@inline _comp_at(c::CSGShape, p, it) = bvh_next(c.model.bvhnodes, c.model.bvhindices, it, bb -> inside(bb, p),
                                                v -> inside(_component(c, v - 1).aabb, p))

# Inside any component: inside; on the surface of one: surface (as the evaluation of the program)
@inline _union_inside(c::CSGShape{T}, point::Point3{T}) where T = _csg__union_inside(c.model, c.csg, point)
function _csg__union_inside(model::M, csg::FlatCSG{T}, point::Point3{T})::Int64 where {T,M}
    c = CSGShape{T,M}(model, csg)
    surface = false
    v, it = _comp_at(c, point, bvh_start(c.csg.bvh))
    while v != 0
        comp = _component(c, v - 1)
        pos = _primitive(inside, c, comp, comp.transformation * point)
        pos == kInside && return kInside
        surface |= pos == kSurface
        v, it = _comp_at(c, point, it)
    end
    return surface ? kSurface : kOutside
end

# From a probe point outside the union, a lower bound of the distance to enter it: the smallest
# distance to enter a component (0 for a component that contains the probe or that the ray enters
# from its surface), through the BVH: a box entered beyond the best distance so far is not visited
@inline _union_bound(c::CSGShape{T}, probe::Point3{T}, dir::Vector3{T}, invdir::Vector3{T}) where T = _csg__union_bound(c.model, c.csg, probe, dir, invdir)
function _csg__union_bound(model::M, csg::FlatCSG{T}, probe::Point3{T}, dir::Vector3{T}, invdir::Vector3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    t = T(Inf)
    nodes, entries = c.model.bvhnodes, c.model.bvhindices
    node, j, jend = c.csg.bvh, Int32(1), Int32(0)
    while true
        while j <= jend
            v = @inbounds entries[j]
            j += Int32(1)
            comp = _component(c, v - 1)
            tin, tout = intersect_aabox_ray(comp.aabb.min, comp.aabb.max, probe, dir, invdir)
            (tin <= tout && tout >= 0 && tin < t) || continue
            d = _primitive(distance_to_in, c, comp, comp.transformation * probe, comp.transformation * dir)
            t = min(t, max(d, zero(T)))
        end
        node == 0 && return t
        n = @inbounds nodes[node]
        tin, tout = intersect_aabox_ray(n.aabb.min, n.aabb.max, probe, dir, invdir)
        if tin <= tout && tout >= 0 && tin < t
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
end

# From inside: the furthest exit of the components containing the point, repeated from a probe point
# beyond it until the probe is outside all of them (as for the MultiUnion shapes)
@inline _union_distance_to_out(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T}) where T = _csg__union_distance_to_out(c.model, c.csg, point, dir)
function _csg__union_distance_to_out(model::M, csg::FlatCSG{T}, point::Point3{T}, dir::Vector3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    distance = zero(T)                   # distance to the last exit point found
    offset = zero(T)                     # distance to the probe point
    npoint = point
    for iteration in 1:c.csg.ncomp + 1
        dmax = T(-1)
        v, it = _comp_at(c, npoint, bvh_start(c.csg.bvh))
        while v != 0
            comp = _component(c, v - 1)
            lp, ld = comp.transformation * npoint, comp.transformation * dir
            pos = _primitive(inside, c, comp, lp)
            # a probe point on the surface of a component is only followed if the ray enters it
            if pos != kOutside && !(iteration > 1 && pos == kSurface && _primitive(normal, c, comp, lp) ⋅ ld >= 0)
                d = _primitive(distance_to_out, c, comp, lp, ld)
                d > dmax && (dmax = d)
            end
            v, it = _comp_at(c, npoint, it)
        end
        dmax < 0 && return iteration == 1 ? T(-1) : distance
        distance = offset + dmax
        dmax == T(Inf) && return distance
        offset = distance + push_tolerance(T)
        npoint = point + offset * dir
    end
    return distance
end

@inline inside(c::CSGShape{T}, point::Point3{T}) where T = _csg_inside(c.model, c.csg, point)
function _csg_inside(model::M, csg::FlatCSG{T}, point::Point3{T})::Int64 where {T,M}
    c = CSGShape{T,M}(model, csg)
    inside(c.csg.aabb, point) || return kOutside
    _is_union(c) && return _union_inside(c, point)
    stack = UInt64(0)
    for i in 1:c.csg.nops
        op = @inbounds c.model.csg_program[c.csg.first_op + i]
        if op > 0
            comp = _component(c, op - 1)
            v = inside(comp.aabb, point) ? _primitive(inside, c, comp, comp.transformation * point) : kOutside
            stack = (stack << 2) | UInt64(v)
        else
            b = stack & 0x3; stack >>= 2
            a = stack & 0x3; stack >>= 2
            stack = (stack << 2) | _combine(op, a, b)
        end
    end
    return Int64(stack & 0x3)
end

# Distance from `point` to the nearest boundary of a component ahead along `dir` (Inf if none)
@inline _next_boundary(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T}, invdir::Vector3{T}) where T = _csg__next_boundary(c.model, c.csg, point, dir, invdir)
function _csg__next_boundary(model::M, csg::FlatCSG{T}, point::Point3{T}, dir::Vector3{T}, invdir::Vector3{T}) where {T,M}
    c = CSGShape{T,M}(model, csg)
    tmin = T(Inf)
    for k in 0:c.csg.ncomp-1
        comp = _component(c, k)
        (inside(comp.aabb, point) || intersect(comp.aabb, point, dir, invdir)) || continue
        lp, ld = comp.transformation * point, comp.transformation * dir
        pos = _primitive(inside, c, comp, lp)
        entering = pos == kOutside || (pos == kSurface && _primitive(normal, c, comp, lp) ⋅ ld < 0)
        d = pos == kInside ? _primitive(distance_to_out, c, comp, lp, ld) :
            entering && pos == kSurface ? _primitive(distance_to_out, c, comp, lp, ld) :
                                          _primitive(distance_to_in, c, comp, lp, ld)
        d > 0 && d < tmin && (tmin = d)
    end
    return tmin
end

# Classify a probe point beyond a boundary; with a grazing crossing it can still be within the
# tolerance of a surface (at shallow angles the band along the ray is wide, mostly in single
# precision): push it further along the ray until the classification is decisive.
#   A single call of `inside` in a loop that is not unrolled: on GPUs every call is inlined, and each
#   copy of `inside` of a CSG shape contains the code of all the kinds of components.
@inline function _classify_probe(c::CSGShape{T}, point, dir, offset) where T
    push = push_tolerance(T)
    pos = kSurface
    n = 0
    @nounroll while pos == kSurface && n < 7          # up to 6 pushes doubling to 32× the first
        n > 0 && (offset += push; push += push)
        pos = inside(c, point + offset * dir)
        n += 1
    end
    return pos, offset
end

# Chains of subtractions A - B₁ - B₂ - ...: from a probe point outside the shape, a lower bound of the
# distance to enter it. The ray is not in the shape before it enters A, nor before its first exit from
# a Bᵢ that contains the probe: the largest of these distances (0 if none), or Inf if the ray does not
# enter A again. Its first part takes the first component and the second the others (single call
# sites of the primitive functions, see above).
@inline _subchain_bound(c::CSGShape{T}, probe::Point3{T}, dir::Vector3{T}, invdir::Vector3{T}) where T = _csg__subchain_bound(c.model, c.csg, probe, dir, invdir)
function _csg__subchain_bound(model::M, csg::FlatCSG{T}, probe::Point3{T}, dir::Vector3{T}, invdir::Vector3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    t = zero(T)
    for k in 0:c.csg.ncomp-1
        comp = _component(c, k)
        inbox = inside(comp.aabb, probe)
        k == 0 && !(inbox || intersect(comp.aabb, probe, dir, invdir)) && return T(Inf)
        (k == 0 || inbox) || continue
        lp, ld = comp.transformation * probe, comp.transformation * dir
        # in the component: inside it, or on its surface and moving inwards (as in _next_boundary; the
        # distances of a primitive from a point on its surface follow its own rules, and a probe
        # pushed beyond a boundary can remain in the surface band, mostly in single precision)
        pos = inbox ? _primitive(inside, c, comp, lp) : kOutside
        within = pos == kInside || (pos == kSurface && _primitive(normal, c, comp, lp) ⋅ ld < 0)
        if k == 0                                   # A: its entry, unless the probe is in it
            if !within
                d = _primitive(distance_to_in, c, comp, lp, ld)
                d == T(Inf) && return T(Inf)
                t = max(d, zero(T))
            end
        elseif within                               # Bᵢ containing the probe: its first exit
            t = max(t, _primitive(distance_to_out, c, comp, lp, ld))
        end
    end
    return t
end

# From one boundary (or lower bound of one, for chains of subtractions) to the next, classifying a
# probe point beyond each one, until the probe is in the shape. The kind of shape is tested at run
# time, not by specialization: a single copy of the code (see above).
@inline distance_to_in(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T}) where T = _csg_distance_to_in(c.model, c.csg, point, dir)
function _csg_distance_to_in(model::M, csg::FlatCSG{T}, point::Point3{T}, dir::Vector3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    invdir = inv.(dir)
    (inside(c.csg.aabb, point) || intersect(c.csg.aabb, point, dir, invdir)) || return T(Inf)
    chain, union = _is_subchain(c), _is_union(c)
    pos = inside(c, point)
    pos == kInside && return T(-1)
    push = push_tolerance(T)
    # on the surface: entering if the point moved along `dir` gets inside (pushed until decisive,
    # a single push can stay within the surface tolerance when leaving at an angle)
    pos == kSurface && first(_classify_probe(c, point, dir, push)) != kOutside && return zero(T)
    offset = zero(T)                     # distance to the probe point (pushed beyond the boundaries)
    probe = point
    for _ in 1:4 * c.csg.ncomp + 16
        t = chain ? _subchain_bound(c, probe, dir, invdir) :
            union ? _union_bound(c, probe, dir, invdir) : _next_boundary(c, probe, dir, invdir)
        t == T(Inf) && return T(Inf)
        boundary = offset + t
        pos, offset = _classify_probe(c, point, dir, boundary + push)
        pos != kOutside && return boundary
        probe = point + offset * dir
    end
    return T(Inf)
end

@inline distance_to_out(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T}) where T = _csg_distance_to_out(c.model, c.csg, point, dir)
function _csg_distance_to_out(model::M, csg::FlatCSG{T}, point::Point3{T}, dir::Vector3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    _has_fast_exit(c) && return _fast_distance_to_out(c, point, dir)
    _is_union(c) && return _union_distance_to_out(c, point, dir)
    inside(c, point) == kOutside && return T(-1)
    invdir = inv.(dir)
    push = push_tolerance(T)
    offset = zero(T)
    probe = point
    boundary = zero(T)
    for _ in 1:4 * c.csg.ncomp + 16
        t = _next_boundary(c, probe, dir, invdir)
        t == T(Inf) && return boundary
        boundary = offset + t
        pos, offset = _classify_probe(c, point, dir, boundary + push)
        pos == kOutside && return boundary
        probe = point + offset * dir
    end
    return boundary
end

@inline normal(c::CSGShape{T}, point::Point3{T}) where T = _csg_normal(c.model, c.csg, point)
function _csg_normal(model::M, csg::FlatCSG{T}, point::Point3{T})::Vector3{T} where {T,M}
    c = CSGShape{T,M}(model, csg)
    ε = 2 * tolerance(T)
    for k in 0:c.csg.ncomp-1
        comp = _component(c, k)
        inside(comp.aabb, point) || continue
        lp = comp.transformation * point
        _primitive(inside, c, comp, lp) == kSurface || continue
        n = _primitive(normal, c, comp, lp) * comp.transformation
        n ⋅ n > 0 || continue
        out, in = inside(c, point + ε * n), inside(c, point - ε * n)
        out == kOutside && in != kOutside && return n
        in == kOutside && out != kOutside && return -n      # e.g. the surface of a subtracted shape
    end
    return zero(Vector3{T})
end

# the bounding box is enlarged by the tolerance (see _tol_aabb), the extent is not
function extent(c::CSGShape{T}) where T
    tol = Vector3{T}(tolerance(T), tolerance(T), tolerance(T))
    (c.csg.aabb.min + tol, c.csg.aabb.max - tol)
end
#---Safeties: lower bounds of the distances to the shape------------------------------------------------
#   Unions: to enter, the smallest safety of the components (the ones whose box is farther than the
#   best value so far cannot lower it); to leave, the largest safety of the components that contain
#   the point (a ball inside one of them is inside the union).
#   Chains of subtractions A - B₁ - ...: to enter, the safety to enter A, and to leave the Bᵢ that
#   contain the point; to leave, the smallest of the safety to leave A and to enter the Bᵢ.
#   Other boolean shapes: 0 (conservative). Negative on the wrong side, as for the primitives.
@inline safety_to_in(c::CSGShape{T}, point::Point3{T}) where T = _csg_safety_to_in(c.model, c.csg, point)
function _csg_safety_to_in(model::M, csg::FlatCSG{T}, point::Point3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    if _is_union(c)
        s = T(Inf)
        nodes, entries = c.model.bvhnodes, c.model.bvhindices
        node, j, jend = c.csg.bvh, Int32(1), Int32(0)
        while true
            while j <= jend
                v = @inbounds entries[j]
                j += Int32(1)
                comp = _component(c, v - 1)
                _box_distance(comp.aabb, point) < s || continue
                s = min(s, _primitive(safety_to_in, c, comp, comp.transformation * point))
            end
            node == 0 && return s
            n = @inbounds nodes[node]
            if _box_distance(n.aabb, point) < s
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
    elseif _is_subchain(c)
        s = T(-Inf)
        for k in 0:c.csg.ncomp-1
            comp = _component(c, k)
            lp = comp.transformation * point
            if k == 0
                s = _primitive(safety_to_in, c, comp, lp)
            elseif inside(comp.aabb, point) && _primitive(inside, c, comp, lp) != kOutside
                s = max(s, _primitive(safety_to_out, c, comp, lp))
            end
        end
        return s
    end
    return zero(T)
end

@inline safety_to_out(c::CSGShape{T}, point::Point3{T}) where T = _csg_safety_to_out(c.model, c.csg, point)
function _csg_safety_to_out(model::M, csg::FlatCSG{T}, point::Point3{T})::T where {T,M}
    c = CSGShape{T,M}(model, csg)
    if _is_union(c)
        s = zero(T)
        v, it = _comp_at(c, point, bvh_start(c.csg.bvh))
        while v != 0
            comp = _component(c, v - 1)
            s = max(s, _primitive(safety_to_out, c, comp, comp.transformation * point))
            v, it = _comp_at(c, point, it)
        end
        return s
    elseif _is_subchain(c)
        s = T(Inf)
        for k in 0:c.csg.ncomp-1
            comp = _component(c, k)
            k > 0 && _box_distance(comp.aabb, point) >= s && continue
            lp = comp.transformation * point
            s = min(s, k == 0 ? _primitive(safety_to_out, c, comp, lp) : _primitive(safety_to_in, c, comp, lp))
        end
        return s
    end
    return zero(T)
end
