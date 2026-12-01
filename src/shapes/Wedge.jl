#---Wedge -------------------------------------------------------------
struct Wedge{T<:AbstractFloat} <: AbstractShape{T}
    ϕ₀::T             # starting angle
    Δϕ::T             # delta angle representing/defining the wedge
    along1::Vector2{T}  # vector along the first plane
    along2::Vector2{T}  # vector along the second plane
    normal1::Vector2{T} # normal vector for first plane
    normal2::Vector2{T} # normal vector for second plane
    function Wedge{T}(ϕ₀, Δϕ) where T<:AbstractFloat
        along1 = Vector2{T}(cos(ϕ₀), sin(ϕ₀))
        along2 = Vector2{T}(cos(ϕ₀+Δϕ), sin(ϕ₀+Δϕ))
        normal1 = Vector2{T}(-sin(ϕ₀), cos(ϕ₀))
        normal2 = Vector2{T}(sin(ϕ₀+Δϕ), -cos(ϕ₀+Δϕ))
        new(ϕ₀, Δϕ, along1, along2, normal1, normal2)
    end
end

function Base.show(io::IO, wed::Wedge{T}) where T
    print(io, "Wedge{$T}",(wed.ϕ₀,wed.Δϕ))
end

function is_on_surface(along::Vector2{T}, normal::Vector2{T}, x::T, y::T) where T<:AbstractFloat  
    along[1]*x + along[2]*y >= 0 && abs(normal[1]*x + normal[2]*y) < tolerance(T)
end

function is_inside(w::Wedge{T}, x::T, y::T; tol::T=T(0), include_surface::Bool=false) where T<:AbstractFloat
    w.Δϕ == T(2π) && return true
    startCheck = (-x * w.along1[2] + y * w.along1[1])
    endCheck   = (-w.along2[1] * y + w.along2[2] * x)
    if w.Δϕ < T(π)
      inside = startCheck > -tol && endCheck > -tol
    else
      inside = startCheck > -tol || endCheck > -tol
    end
    include_surface && return inside
    inside &= !is_on_surface(w.along1, w.normal1, x, y) && !is_on_surface(w.along2, w.normal2, x, y)
end

function is_outside(w::Wedge{T}, x::T, y::T; tol::T=T(0) ) where T<:AbstractFloat
    w.Δϕ == T(2π) && return false
    startCheck = (-x * w.along1[2] + y * w.along1[1])
    endCheck   = (-w.along2[1] * y + w.along2[2] * x)
    if w.Δϕ < T(π)
      outside = startCheck < tol || endCheck < tol
    else
      outside = startCheck < tol && endCheck < tol
    end
    outside &= !is_on_surface(w.along1, w.normal1, x, y) && !is_on_surface(w.along2, w.normal2, x, y)
end
is_outside(w::Wedge{T}, p::Point2{T}; tol::T=T(0) ) where T<:AbstractFloat = is_outside(w, p[1], p[2]; tol=tol)
is_inside(w::Wedge{T}, p::Point2{T}; tol::T=T(0) ) where T<:AbstractFloat = is_inside(w, p[1], p[2]; tol=tol)

"""
    wedge_distance(w, x, y)

Signed distance from the point (x, y) to the ϕ range of the wedge: positive outside, negative inside
(minus the distance to its boundary). The faces of the wedge are half-planes from the z axis: beyond
the axis, the distance to a face is the distance to the axis.
"""
@inline function wedge_distance(w::Wedge{T}, x::T, y::T) where T<:AbstractFloat
    (; along1, along2, normal1, normal2, Δϕ) = w
    r = sqrt(x * x + y * y)
    s1 = normal1[1] * x + normal1[2] * y         # the normals point into the wedge
    s2 = normal2[1] * x + normal2[2] * y
    d1 = along1[1] * x + along1[2] * y >= 0 ? abs(s1) : r
    d2 = along2[1] * x + along2[2] * y >= 0 ? abs(s2) : r
    d = min(d1, d2)
    isin = Δϕ <= π ? (s1 >= 0) & (s2 >= 0) : (s1 >= 0) | (s2 >= 0)
    isin ? -d : d
end

safety_to_out(w::Wedge{T}, x::T, y::T) where T<:AbstractFloat = -wedge_distance(w, x, y)

"""
    wedge_face_entry(along, normal, p, d)

Distance along the ray (p, d), projected on the xy plane (`d` is not normalized: the distance is in
the units of the 3D ray), to its entry into the wedge through the face with the direction `along`
and the inward `normal`, or `Inf`. The ray must cross the plane of the face towards the inside, in
the half-plane of the face (not beyond the axis). The extent of the face in r and z is not checked.
"""
@inline function wedge_face_entry(along::Vector2{T}, normal::Vector2{T}, p::Point2{T}, d::Vector2{T}) where T<:AbstractFloat
    dn = d[1] * normal[1] + d[2] * normal[2]
    dn <= 0 && return T(Inf)
    t = -(p[1] * normal[1] + p[2] * normal[2]) / dn
    t < -tolerance(T)/2 && return T(Inf)          # the point is already beyond the plane
    hx, hy = p[1] + t * d[1], p[2] + t * d[2]
    hx * along[1] + hy * along[2] < -tolerance(T) && return T(Inf)
    max(t, zero(T))
end