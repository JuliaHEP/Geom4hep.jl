#---Box-------------------------------------------------------------------------
"""
    Box{T}(x, y, z)

Box (as G4Box) centred at the origin, with half lengths `x`, `y` and `z` along the axes. `box[i]`
gives the half length along axis `i`.
"""
struct Box{T<:AbstractFloat} <: AbstractShape{T}
    fDimensions::SVector{3,T} # the HALF lengths of the box
end

#---Contructors-----------------------------------------------------------------
Box(x::T,y::T,z::T) where T<:AbstractFloat = Box{T}(SVector{3,T}(x,y,z))
Box{T}(x::Number, y::Number, z::Number) where T<:AbstractFloat = Box{T}(SVector{3,T}(x,y,z))

#---Basic functions-------------------------------------------------------------
Base.getindex(b::Box, i::Integer) = b.fDimensions[i]
capacity(b::Box) = 8 * prod(b.fDimensions)
surface(b::Box) = 8 * (b.fDimensions[1] * b.fDimensions[2] + b.fDimensions[2] * b.fDimensions[3] + b.fDimensions[1] * b.fDimensions[3])
function extent(b::Box{T}) where T<:AbstractFloat
    (Point3{T}(-b.fDimensions), Point3{T}(b.fDimensions))
end

function normal(box::Box{T}, point::Point3{T}) where T<:AbstractFloat
    safety = abs.(abs.(point) - box.fDimensions)
    safmin = minimum(safety)
    safmin < tolerance(T)/2 || return zero(Vector3{T})
    n = Vector3{T}(ntuple(i -> safety[i] - safmin < tolerance(T)/2 ? sign(point[i]) : zero(T), 3))
    return normalize(n)
end

function inside(box::Box{T}, point::Point3{T})::Int64  where T<:AbstractFloat
    dist = T(-Inf)
    for i in 1:3
        d = abs(point[i]) - box.fDimensions[i]
        if d  > dist 
            dist = d 
        end
    end
    abs(dist) <= tolerance(T)/2 ? kSurface : dist < 0 ? kInside : kOutside
end

function distance_to_out(box::Box{T}, point::Point3{T}, direction::Vector3{T})::T where T<:AbstractFloat
    safety = T(-Inf)
    for i in 1:3
        d = abs(point[i]) - box.fDimensions[i]
        if d  > safety 
            safety = d 
        end
    end
    if safety > tolerance(T)/2
        return T(-1)
    end 
    dist = T(Inf)
    for i in 1:3
        d = (copysign(box.fDimensions[i], direction[i]) - point[i])/direction[i]
        if d < dist
            dist = d
        end
    end
    return dist
end

function distance_to_in(box::Box{T}, point::Point3{T}, direction::Vector3{T}, ::Vector3{T})::T where T<:AbstractFloat
    distance_to_in(box, point, direction)
end
function distance_to_in(box::Box{T}, point::Point3{T}, direction::Vector3{T})::T where T<:AbstractFloat
    # One pass over the axes: the slab interval (tin, tout), and the checks by face on the distance to
    # the face (not along the ray, which is large at grazing angles): outside or on a face and moving
    # away from it: no entry (Inf); inside (beyond the tolerance band): -1, as the other shapes.
    # Branchless (no early returns): the branches are unpredictable for random rays and cost more
    # than the work they would skip. The min/max with ifelse ignore the NaN of 0 * Inf (a ray
    # parallel to a face, starting on its plane).
    htol = tolerance(T)/2
    tin, tout, deepest, away = typemin(T), typemax(T), typemin(T), false
    @inbounds for i in 1:3
        D, p, d = box.fDimensions[i], point[i], direction[i]
        r = 1 / d
        t1, t2 = (-D - p) * r, (D - p) * r
        flip = t1 > t2
        tmin, tmax = ifelse(flip, t2, t1), ifelse(flip, t1, t2)
        tin = ifelse(tmin > tin, tmin, tin)
        tout = ifelse(tmax < tout, tmax, tout)
        safe = abs(p) - D
        pd = p * d
        away |= (safe > 2htol) & (pd >= 0) | (safe > -htol) & (pd > 0)
        deepest = ifelse(safe > deepest, safe, deepest)
    end
    # A point on the surface moving in gets distance <= 0. The other checks:
    # - !(tin < tout), also NaN: the ray misses the box
    # - tout <= htol: entering and immediately exiting
    miss = away | !(tin < tout) | (tout <= htol)
    ifelse(deepest < -2htol, T(-1), ifelse(miss, T(Inf), tin))
end

function safety_to_out(box::Box{T}, point::Point3{T}) where T<:AbstractFloat
    minimum(box.fDimensions - abs.(point))
end

function safety_to_in(box::Box{T}, point::Point3{T}) where T<:AbstractFloat
    maximum(abs.(point) - box.fDimensions)
end

function GeometryBasics.coordinates(box::Box{T}, facets=6) where {T<:AbstractFloat}
    x, y, z = box.fDimensions
    return Point3{T}[(-x,-y,-z), ( x,-y,-z), (-x, y,-z), ( x, y,-z),
                     (-x,-y, z), ( x,-y, z), (-x, y, z), ( x, y, z)]
end

function GeometryBasics.faces(box::Box{T}, facets=6) where {T<:AbstractFloat}
    iface = ((1,5,6,2),(3,4,8,7),(1,3,7,5),(2,6,8,4),(1,2,4,3),(5,6,8,7))
    (QuadFace{Int64}(f...) for f in iface)
end

function GeometryBasics.normals(box::Box{T}, facets=24) where {T<:AbstractFloat}
    v = 1/√T(3)
    return Vector3{T}[(-v,-v,-v), ( v,-v,-v), (-v, v,-v), ( v, v,-v),
                      (-v,-v, v), ( v,-v, v), (-v, v, v), ( v, v, v)]
end
