#---Boolean shapes of a flat GeometryModel as CSG expressions---------------------------------------------
#   A boolean shape (unions, subtractions, intersections and multi-unions, nested in any way) is stored
#   as a list of primitive components and a postfix program. The algorithms are generic and do not
#   recurse:
#   - inside: evaluate the program with a stack of inside/surface/outside values (2 bits per entry)
#   - distances: step from one component boundary to the next along the ray, and evaluate the program
#     at a point slightly beyond each boundary
#   - normal: normal of a component on whose surface the point is, checked by probing both sides
#   Chains of subtractions A - B₁ - B₂ - ... (most of the boolean shapes of detectors) have fast paths:
#   the distances step from lower bounds of the boundaries of the shape instead of all the boundaries
#   of the components.
#   Each primitive function is called from a few places only, so the size of the generated code does
#   not depend on the nesting of the boolean shapes.

"A boolean shape of a GeometryModel (view of a `FlatCSG` record)."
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
function _fast_distance_to_out(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T})::T where T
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

function inside(c::CSGShape{T}, point::Point3{T})::Int64 where T
    inside(c.csg.aabb, point) || return kOutside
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
function _next_boundary(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T}, invdir::Vector3{T}) where T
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
function _subchain_bound(c::CSGShape{T}, probe::Point3{T}, dir::Vector3{T}, invdir::Vector3{T})::T where T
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
function distance_to_in(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T})::T where T
    invdir = inv.(dir)
    (inside(c.csg.aabb, point) || intersect(c.csg.aabb, point, dir, invdir)) || return T(Inf)
    chain = _is_subchain(c)
    pos = inside(c, point)
    pos == kInside && return T(-1)
    push = push_tolerance(T)
    # on the surface: entering if the point moved along `dir` gets inside (pushed until decisive,
    # a single push can stay within the surface tolerance when leaving at an angle)
    pos == kSurface && first(_classify_probe(c, point, dir, push)) != kOutside && return zero(T)
    offset = zero(T)                     # distance to the probe point (pushed beyond the boundaries)
    probe = point
    for _ in 1:4 * c.csg.ncomp + 16
        t = chain ? _subchain_bound(c, probe, dir, invdir) : _next_boundary(c, probe, dir, invdir)
        t == T(Inf) && return T(Inf)
        boundary = offset + t
        pos, offset = _classify_probe(c, point, dir, boundary + push)
        pos != kOutside && return boundary
        probe = point + offset * dir
    end
    return T(Inf)
end

function distance_to_out(c::CSGShape{T}, point::Point3{T}, dir::Vector3{T})::T where T
    _has_fast_exit(c) && return _fast_distance_to_out(c, point, dir)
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

function normal(c::CSGShape{T}, point::Point3{T})::Vector3{T} where T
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
safety_to_in(c::CSGShape{T}, point::Point3{T}) where T = zero(T)       # conservative
safety_to_out(c::CSGShape{T}, point::Point3{T}) where T = zero(T)
