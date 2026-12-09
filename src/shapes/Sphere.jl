#---Sphere------------------------------------------------------------------------------------------
#   Spherical shell rmin ≤ r ≤ rmax with an optional ϕ segment and θ range, as G4Sphere. The shape is
#   the intersection of up to five regions: the ball r ≤ rmax, the outside of the ball r ≥ rmin (if
#   rmin > 0), the ϕ wedge (if Δϕ < 2π), and the regions θ ≥ θ₀ (if θ₀ > 0) and θ ≤ θ₁ = θ₀ + Δθ (if
#   θ₁ < π). The θ boundaries are cones around the z axis, or the plane z = 0 for θ = π/2. A ray
#   leaves the shape at the first exit from any region, and enters it where it crosses into one
#   region at a point that is inside all the others.
#
#   The centre of the sphere is normally the origin of the frame of the shape, but it can be at any
#   point C (see `recenter`). This is for the segments of very large spheres (e.g. the flat mirrors
#   of the LHCb RICH1, with radii of kilometres and a size of 40 cm): in a frame centred on the
#   sphere the coordinates of the points near the segment are rounded to |C|⋅eps (0.25 mm in Float32
#   at 2.6 km), much larger than the tolerance, while in a frame with the origin near the segment
#   they are small. The radial quantities are then computed with |p - C|² - R² = p⋅p - 2p⋅C + k,
#   where k = |C|² - R² is computed once in higher precision, which is accurate for p near the
#   segment. The θ and ϕ boundaries (cones and planes through the centre) use p - C, rounded to
#   |C|⋅eps, which only moves these boundaries across the surface by a relative eps.
#---------------------------------------------------------------------------------------------------
const THETA_NONE, THETA_PLANE, THETA_CONE = Int32(0), Int32(1), Int32(2)

"""
    Sphere{T}(rmin, rmax, ϕ₀=0, Δϕ=2π, θ₀=0, Δθ=π; center=(0, 0, 0))

Spherical shell or section (as G4Sphere): inner and outer radii `rmin` and `rmax`, the ϕ range
[`ϕ₀`, `ϕ₀ + Δϕ`] and the polar range [`θ₀`, `θ₀ + Δθ`]. `Sphere{T}(0, r)` is a full ball (G4Orb).
The centre of the sphere is at `center` (see [`recenter`](@ref)).
"""
struct Sphere{T<:AbstractFloat} <: AbstractShape{T}
    rmin::T
    rmax::T
    ϕ₀::T              # starting ϕ (radians)
    Δϕ::T              # ϕ extent (radians)
    θ₀::T              # starting θ (radians)
    Δθ::T              # θ extent (radians)
    cosθ₀::T
    sinθ₀::T
    cosθ₁::T
    sinθ₁::T
    θkind₀::Int32      # boundary at θ₀: THETA_NONE (θ₀ = 0), THETA_PLANE (θ₀ = π/2) or THETA_CONE
    θkind₁::Int32      # boundary at θ₁: THETA_NONE (θ₁ = π), THETA_PLANE (θ₁ = π/2) or THETA_CONE
    fullϕ::Bool
    shifted::Bool      # the centre is not at the origin
    ϕWedge::Wedge{T}
    center::Vector3{T} # centre C of the sphere
    k₀::T              # |C|² - rmin²
    k₁::T              # |C|² - rmax²
    function Sphere{T}(rmin, rmax, ϕ₀=0, Δϕ=2π, θ₀=0, Δθ=π; center=Vector3{T}(0, 0, 0)) where T<:AbstractFloat
        0 <= rmin < rmax || error("Sphere: invalid radii rmin=$rmin, rmax=$rmax")
        close(a, b) = abs(a - b) < 1e-9
        θ₁ = θ₀ + Δθ
        (close(θ₁, π) || θ₁ > π) && (θ₁ = π)          # as G4Sphere: θ₀ + Δθ >= π is up to π
        (0 <= θ₀ < θ₁ <= π) || error("Sphere: invalid θ range ($θ₀, $(θ₀ + Δθ))")
        # cos and sin of the boundary angles, exact for the special values
        cs(θ) = close(θ, 0) ? (1, 0) : close(θ, π/2) ? (0, 1) : close(θ, π) ? (-1, 0) : (cos(θ), sin(θ))
        kind(θ, none) = close(θ, none) ? THETA_NONE : close(θ, π/2) ? THETA_PLANE : THETA_CONE
        (c₀, s₀), (c₁, s₁) = cs(θ₀), cs(θ₁)
        fullϕ = Δϕ >= 2π - 1e-9
        C = Vector3{T}(center)
        new(rmin, rmax, ϕ₀, fullϕ ? T(2π) : Δϕ, θ₀, θ₁ - θ₀, c₀, s₀, c₁, s₁, kind(θ₀, 0), kind(θ₁, π),
            fullϕ, !iszero(C), Wedge{T}(ϕ₀, fullϕ ? T(2π) : Δϕ), C, _kterm(C, rmin), _kterm(C, rmax))
    end
    # the same sphere centred at C
    Sphere{T}(s::Sphere{T}, C::Vector3{T}) where T<:AbstractFloat =
        new(s.rmin, s.rmax, s.ϕ₀, s.Δϕ, s.θ₀, s.Δθ, s.cosθ₀, s.sinθ₀, s.cosθ₁, s.sinθ₁, s.θkind₀, s.θkind₁,
            s.fullϕ, !iszero(C), s.ϕWedge, C, _kterm(C, s.rmin), _kterm(C, s.rmax))
end
# |C|² - R² with the stored (rounded) values, in higher precision (exact for Float32)
_kterm(C::Vector3{T}, R) where T = T(sum(x -> Float64(x)^2, C) - Float64(T(R))^2)
Sphere(rmax::T) where T<:AbstractFloat = Sphere{T}(zero(T), rmax)

function Base.show(io::IO, s::Sphere{T}) where T
    print(io, "Sphere{$T}", (s.rmin, s.rmax, s.ϕ₀, s.Δϕ, s.θ₀, s.Δθ))
    s.shifted && print(io, " centred at ", Tuple(s.center))
end

#---Basic functions--------------------------------------------------------------------------------
capacity(s::Sphere) = (s.rmax^3 - s.rmin^3) / 3 * s.Δϕ * (s.cosθ₀ - s.cosθ₁)
function surface(s::Sphere{T}) where T
    area = (s.rmax^2 + s.rmin^2) * s.Δϕ * (s.cosθ₀ - s.cosθ₁)                 # spherical surfaces
    s.fullϕ || (area += (s.rmax^2 - s.rmin^2) * s.Δθ)                         # two ϕ faces
    s.θkind₀ == THETA_NONE || (area += (s.rmax^2 - s.rmin^2) * s.sinθ₀ * s.Δϕ / 2)   # θ cones (or plane)
    s.θkind₁ == THETA_NONE || (area += (s.rmax^2 - s.rmin^2) * s.sinθ₁ * s.Δϕ / 2)
    return area
end
# Bounding box of the section relative to the centre, in Float64: x = r sinθ cosϕ, y = r sinθ sinϕ
# and z = r cosθ are products of the ranges of r, sinθ, cosϕ (or sinϕ) and cosθ.
function _sphere_box(s::Sphere)
    rmin, rmax = Float64(s.rmin), Float64(s.rmax)
    c₀, c₁ = Float64(s.cosθ₀), Float64(s.cosθ₁)
    smax = c₀ >= 0 >= c₁ ? 1.0 : max(Float64(s.sinθ₀), Float64(s.sinθ₁))   # θ range with π/2 or not
    smin = min(Float64(s.sinθ₀), Float64(s.sinθ₁))
    # range of cos(ϕ - a) over the ϕ range (a = 0 for cos ϕ, π/2 for sin ϕ)
    function crange(a)
        s.fullϕ && return -1.0, 1.0
        ϕ₀, Δϕ = Float64(s.ϕ₀) - a, Float64(s.Δϕ)
        within(x) = mod(x - ϕ₀, 2π) <= Δϕ
        snap(x) = abs(x) < 1e-15 ? 0.0 : x
        e₀, e₁ = snap(cos(ϕ₀)), snap(cos(ϕ₀ + Δϕ))
        (within(π) ? -1.0 : min(e₀, e₁)), (within(0) ? 1.0 : max(e₀, e₁))
    end
    # range of r⋅f for r in [rmin, rmax] and f in [f₁, f₂]
    scaled(f₁, f₂) = (f₁ >= 0 ? rmin * f₁ : rmax * f₁), (f₂ >= 0 ? rmax * f₂ : rmin * f₂)
    # range of (r sinθ)⋅f, with r sinθ in [rmin⋅smin, rmax⋅smax]
    lateral(f₁, f₂) = (f₁ >= 0 ? rmin * smin * f₁ : rmax * smax * f₁), (f₂ >= 0 ? rmax * smax * f₂ : rmin * smin * f₂)
    (x₁, x₂), (y₁, y₂), (z₁, z₂) = lateral(crange(0)...), lateral(crange(π/2)...), scaled(c₁, c₀)
    return (x₁, y₁, z₁), (x₂, y₂, z₂)
end

function extent(s::Sphere{T}) where T
    lo, hi = _sphere_box(s)
    s.shifted || return Point3{T}(lo...), Point3{T}(hi...)
    # shifted: also cover the rounding of the boundaries (relative eps of the distance to the centre)
    C = Float64.(s.center)
    pad = 4 * Float64(eps(T)) * (norm(C) + Float64(s.rmax))
    return Point3{T}((lo .+ C .- pad)...), Point3{T}((hi .+ C .+ pad)...)
end

"""
    recenter(s::Sphere; ratio=10) -> (shape, offset)

The sphere `s` in a frame with its origin at the centre of its bounding box, if this centre is
further than `ratio` times the size of the box from the origin (a small segment of a large
sphere), and the translation `offset` of the origin (a point `p` of the frame of `s` is `p - offset`
in the frame of `shape`). Otherwise `(s, 0)`. This keeps the coordinates of the points near the
segment small, which is needed for the precision with Float32 (see [`close_geometry`](@ref)).
"""
function recenter(s::Sphere{T}; ratio::Real=10) where T
    lo, hi = _sphere_box(s)
    C = Float64.(s.center)
    o = _far_offset(T, lo .+ C, hi .+ C; ratio)
    iszero(o) && return s, o
    return Sphere{T}(s, s.center - o), o
end

# The centre of the box (lo, hi) if it is further than `ratio` times the size of the box from the
# origin, else zero
function _far_offset(::Type{T}, lo, hi; ratio::Real=10) where T
    c = (Float64.(Tuple(lo)) .+ Float64.(Tuple(hi))) ./ 2
    h = (Float64.(Tuple(hi)) .- Float64.(Tuple(lo))) ./ 2
    norm(c) > ratio * norm(h) ? Vector3{T}(c) : zero(Vector3{T})
end

#---Signed distances to the boundaries of the regions (positive inside)-----------------------------
#   For the θ regions r⋅sin(θ - θ₀) = ρ cos θ₀ - z sin θ₀ and r⋅sin(θ₁ - θ) = z sin θ₁ - ρ cos θ₁, with
#   ρ = √(x² + y²): exact distances to the cones near them, and with the right sign everywhere.
#   The functions of the θ and ϕ boundaries take points relative to the centre (`_rel`), the others
#   points of the frame of the shape.
@inline _rho(p) = sqrt(p[1]^2 + p[2]^2 + p[3]^2)
@inline _rhoxy(p) = sqrt(p[1]^2 + p[2]^2)
@inline _dot3(a, b) = a[1]*b[1] + a[2]*b[2] + a[3]*b[3]
# the point relative to the centre
@inline _rel(s::Sphere, p) = s.shifted ? p - s.center : p
# |p - C|² - R² for R = rmin (k = s.k₀) or R = rmax (k = s.k₁)
@inline function _power(s::Sphere, p, R, k)
    s.shifted || return (_rho(p) - R) * (_rho(p) + R)
    return (_dot3(p, p) - 2 * _dot3(p, s.center)) + k
end
# (p - C)⋅d
@inline _pdot(s::Sphere, p, d) = s.shifted ? _dot3(p, d) - _dot3(s.center, d) : _dot3(p, d)
# signed distances to the inner and outer spheres: r - rmin and rmax - r, with r = |p - C|
@inline function _radial(s::Sphere{T}, p) where T
    if s.shifted
        r = _rho(p - s.center)
        return _power(s, p, s.rmin, s.k₀) / (r + s.rmin), -_power(s, p, s.rmax, s.k₁) / (r + s.rmax)
    end
    r = _rho(p)
    return r - s.rmin, s.rmax - r
end
@inline _plane1(s::Sphere, p) = s.ϕWedge.normal1[1] * p[1] + s.ϕWedge.normal1[2] * p[2]
@inline _plane2(s::Sphere, p) = s.ϕWedge.normal2[1] * p[1] + s.ϕWedge.normal2[2] * p[2]
@inline function _wedge_distance(s::Sphere{T}, p) where T
    s.fullϕ && return T(Inf)
    d1, d2 = _plane1(s, p), _plane2(s, p)
    s.Δϕ <= π ? min(d1, d2) : max(d1, d2)
end
@inline _theta_distance(c, sn, σ, p) = σ * (_rhoxy(p) * c - p[3] * sn)     # σ = +1: θ ≥ θc, -1: θ ≤ θc
@inline function _sphere_distance(s::Sphere{T}, p) where T
    dmin, d = _radial(s, p)
    s.rmin > 0 && (d = min(d, dmin))
    pc = _rel(s, p)
    s.θkind₀ == THETA_NONE || (d = min(d, _theta_distance(s.cosθ₀, s.sinθ₀, 1, pc)))
    s.θkind₁ == THETA_NONE || (d = min(d, _theta_distance(s.cosθ₁, s.sinθ₁, -1, pc)))
    return min(d, _wedge_distance(s, pc))
end

function inside(s::Sphere{T}, point::Point3{T})::Int64 where T<:AbstractFloat
    d = _sphere_distance(s, point)
    d > tolerance(T)/2 ? kInside : d < -tolerance(T)/2 ? kOutside : kSurface
end
safety_to_out(s::Sphere{T}, point::Point3{T}) where T<:AbstractFloat = _sphere_distance(s, point)
safety_to_in(s::Sphere{T}, point::Point3{T}) where T<:AbstractFloat = -_sphere_distance(s, point)

# Outward normal of a θ boundary (the opposite of the gradient of its signed distance)
@inline function _theta_normal(c::T, sn::T, σ, p) where T
    ρ = _rhoxy(p)
    ux, uy = ρ > 0 ? (p[1]/ρ, p[2]/ρ) : (zero(T), zero(T))
    return Vector3{T}(-σ * c * ux, -σ * c * uy, σ * sn)
end

function normal(s::Sphere{T}, point::Point3{T}) where T<:AbstractFloat
    tol = tolerance(T)/2
    pc = _rel(s, point)
    r = _rho(pc)
    n = zero(Vector3{T})
    r > 0 || return n
    u = Vector3{T}(pc[1]/r, pc[2]/r, pc[3]/r)
    dmin, dmax = _radial(s, point)
    abs(dmax) < tol && (n += u)
    s.rmin > 0 && abs(dmin) < tol && (n -= u)
    s.θkind₀ != THETA_NONE && abs(_theta_distance(s.cosθ₀, s.sinθ₀, 1, pc)) < tol && (n += _theta_normal(s.cosθ₀, s.sinθ₀, 1, pc))
    s.θkind₁ != THETA_NONE && abs(_theta_distance(s.cosθ₁, s.sinθ₁, -1, pc)) < tol && (n += _theta_normal(s.cosθ₁, s.sinθ₁, -1, pc))
    if !s.fullϕ
        w = s.ϕWedge
        abs(_plane1(s, pc)) < tol && w.along1[1]*pc[1] + w.along1[2]*pc[2] >= 0 && (n -= Vector3{T}(w.normal1[1], w.normal1[2], 0))
        abs(_plane2(s, pc)) < tol && w.along2[1]*pc[1] + w.along2[2]*pc[2] >= 0 && (n -= Vector3{T}(w.normal2[1], w.normal2[2], 0))
    end
    return n == zero(Vector3{T}) ? n : normalize(n)
end

#---Intersections with the surfaces------------------------------------------------------------------
# Roots of |p + t d - C|² = R² (d is a unit vector, k = |C|² - R²), smallest first, NaN if the ray
# misses the sphere. The numerically stable form avoids the cancellation in -b ± √disc.
@inline function _sphere_roots(s::Sphere{T}, p, d, R::T, k::T) where T
    b = _pdot(s, p, d)
    c = _power(s, p, R, k)
    disc = b*b - c
    disc < 0 && return T(NaN), T(NaN)
    q = -(b + copysign(sqrt(disc), b))
    q == 0 && return zero(T), zero(T)
    t1, t2 = q, c / q
    return min(t1, t2), max(t1, t2)
end

# Roots of ρ² cos²θc = z² sin²θc (the double cone), NaN if none. Roots on the wrong nappe are
# rejected by the callers. With a direction along a generator (a = 0) the only root is t2.
@inline function _cone_roots(p, d, c::T, sn::T) where T
    c2, s2 = c^2, sn^2
    a = (d[1]^2 + d[2]^2) * c2 - d[3]^2 * s2
    b = (p[1]*d[1] + p[2]*d[2]) * c2 - p[3]*d[3] * s2
    cc = (p[1]^2 + p[2]^2) * c2 - p[3]^2 * s2
    disc = b*b - a*cc
    if disc < 0                                     # rays through the apex give a double root
        disc > -4eps(T) * b*b || return T(NaN), T(NaN)
        disc = zero(T)
    end
    q = -(b + copysign(sqrt(disc), b))
    q == 0 && return T(NaN), T(NaN)
    return q / a, cc / q
end

# Rate of change of the signed distance of a θ region along the direction d, at the point q
@inline function _theta_rate(c::T, sn::T, σ, q, d) where T
    ρ = _rhoxy(q)
    dρ = ρ > 0 ? (q[1]*d[1] + q[2]*d[2]) / ρ : sqrt(d[1]^2 + d[2]^2)
    return σ * (c * dρ - sn * d[3])
end

# A point of the double cone is on the boundary of the θ region if it is on the nappe of θc
@inline _on_nappe(c, q, tol) = c * q[3] >= -tol

# First exit from the θ region (kind, c, sn, σ) at a distance below `dist` (p relative to the centre)
@inline function _theta_exit(dist::T, kind, c::T, sn::T, σ, p, d, tol) where T
    if kind == THETA_PLANE                          # region σ z <= 0, i.e. zside = -σ
        dz = σ * d[3]                               # direction along the outward normal
        dz > 0 && (dist = min(dist, max(zero(T), -σ * p[3]) / dz))
    elseif kind == THETA_CONE
        if abs(_theta_distance(c, sn, σ, p)) < tol  # on the surface: leaving now, or ignore the root at 0
            _theta_rate(c, sn, σ, p, d) < 0 && return zero(T)
        end
        for t in _cone_roots(p, d, c, sn)
            (isnan(t) || t <= tol || t >= dist) && continue
            q = p + t * d
            _on_nappe(c, q, tol) && _theta_rate(c, sn, σ, q, d) < 0 && (dist = t)
        end
    end
    return dist
end

# Closest valid entry into the shape through the boundary of the θ region (kind, c, sn, σ), for the
# point p (pc relative to the centre)
@inline function _theta_entry(s::Sphere{T}, best::T, kind, c::T, sn::T, σ, p, pc, d, tol) where T
    if kind == THETA_PLANE
        if σ * d[3] < 0                             # entering the region σ z <= 0
            t = -pc[3] / d[3]
            _valid_entry(s, p, d, t, best) && (best = t)
        end
    elseif kind == THETA_CONE
        for t in _cone_roots(pc, d, c, sn)
            isnan(t) && continue
            q = pc + t * d
            _on_nappe(c, q, tol) && _theta_rate(c, sn, σ, q, d) > 0 && _valid_entry(s, p, d, t, best) && (best = t)
        end
    end
    return best
end

# Crossing of a ϕ plane (normal `nrm` pointing into the wedge, half-plane along `along`): distance t
# and the component of the direction along the inward normal (> 0: entering the wedge)
@inline function _phi_crossing(p, d, along, nrm, ::Type{T}) where T
    dn = nrm[1]*d[1] + nrm[2]*d[2]
    dn == 0 && return T(NaN), dn
    t = -(nrm[1]*p[1] + nrm[2]*p[2]) / dn
    return t, dn
end
@inline _on_halfplane(along, q, tol) = along[1]*q[1] + along[2]*q[2] >= -tol

function distance_to_out(s::Sphere{T}, point::Point3{T}, dir::Vector3{T})::T where T<:AbstractFloat
    tol = tolerance(T)/2
    _sphere_distance(s, point) < -tol && return T(-1)
    p, d = point, dir
    pc = _rel(s, p)
    # outer ball: the largest root
    _, t = _sphere_roots(s, p, d, s.rmax, s.k₁)
    dist = isnan(t) ? zero(T) : t
    # inner ball: entering it (the smallest root, if ahead)
    if s.rmin > 0
        dmin, _ = _radial(s, p)
        if abs(dmin) < tol
            _pdot(s, p, d) < 0 && (dist = zero(T))
        else
            t1, _ = _sphere_roots(s, p, d, s.rmin, s.k₀)
            !isnan(t1) && t1 > 0 && (dist = min(dist, t1))
        end
    end
    # θ boundaries
    dist = _theta_exit(dist, s.θkind₀, s.cosθ₀, s.sinθ₀, 1, pc, d, tol)
    dist = _theta_exit(dist, s.θkind₁, s.cosθ₁, s.sinθ₁, -1, pc, d, tol)
    # ϕ planes: leaving the wedge through one of its half-planes
    if !s.fullϕ
        w = s.ϕWedge
        for (along, nrm) in ((w.along1, w.normal1), (w.along2, w.normal2))
            t, dn = _phi_crossing(pc, d, along, nrm, T)
            (isnan(t) || dn >= 0 || t < -tol) && continue      # not leaving through this plane (ahead)
            t = max(t, zero(T))
            t < dist && _on_halfplane(along, pc + t * d, tol) && (dist = t)
        end
    end
    return max(dist, zero(T))
end

# A crossing into one region at distance t is an entry if the point is inside (or on) all the regions
@inline _valid_entry(s::Sphere{T}, p, d, t, best) where T = t >= -tolerance(T) && t < best && _sphere_distance(s, p + t * d) >= -tolerance(T)/2

# A ball or a spherical shell (full ϕ and θ, centred at the origin): the entry is the smaller root
# of rmax (or, from the hole, the larger root of rmin), with the rules of the general case below: an
# entry is at t >= -tol, and there is none if the ray leaves within tol of entering (tangent rays).
@inline function _distance_to_in_shell(s::Sphere{T}, p::Point3{T}, d::Vector3{T})::T where T
    htol = tolerance(T)/2
    r = _rho(p)
    b = p[1]*d[1] + p[2]*d[2] + p[3]*d[3]
    hole = s.rmin > 0
    dist = hole ? min(s.rmax - r, r - s.rmin) : s.rmax - r
    dist > htol && return T(-1)                           # inside
    abs(r - s.rmax) <= htol && b >= 0 && return T(Inf)    # on the outer sphere and leaving
    c = (r - s.rmax) * (r + s.rmax)                       # outer sphere
    disc = b*b - c
    disc < 0 && return T(Inf)
    q = -(b + copysign(sqrt(disc), b))
    t1, t2 = q == 0 ? (zero(T), zero(T)) : minmax(q, c / q)
    best, tout = T(Inf), T(Inf)
    t1 >= -2htol && ((best, tout) = (t1, t2))
    if hole                                               # inner sphere
        ci = (r - s.rmin) * (r + s.rmin)
        di = b*b - ci
        if di >= 0
            qi = -(b + copysign(sqrt(di), b))
            u1, u2 = qi == 0 ? (zero(T), zero(T)) : minmax(qi, ci / qi)
            if u2 >= -2htol && u2 < best                  # leaving the hole
                best, tout = u2, t2
            elseif u1 > best                              # after the outer entry, into the hole
                tout = min(tout, u1)
            end
        end
    end
    isinf(best) && return best
    tout - best <= htol && return T(Inf)                  # entering and leaving at once
    return best
end

function distance_to_in(s::Sphere{T}, point::Point3{T}, dir::Vector3{T})::T where T<:AbstractFloat
    !s.shifted && s.fullϕ && s.θkind₀ == THETA_NONE && s.θkind₁ == THETA_NONE && return _distance_to_in_shell(s, point, dir)
    tol = tolerance(T)/2
    _sphere_distance(s, point) > tol && return T(-1)       # inside
    p, d = point, dir
    pc = _rel(s, p)
    best = T(Inf)
    # outer sphere, entering the ball: smallest root
    t1, t2 = _sphere_roots(s, p, d, s.rmax, s.k₁)
    if !isnan(t1)
        _valid_entry(s, p, d, t1, best) && (best = t1)
    else
        return T(Inf)                              # the ray misses the outer sphere
    end
    # inner sphere, leaving the inner ball: largest root
    if s.rmin > 0
        _, u2 = _sphere_roots(s, p, d, s.rmin, s.k₀)
        !isnan(u2) && _valid_entry(s, p, d, u2, best) && (best = u2)
    end
    # θ boundaries, entering the regions
    best = _theta_entry(s, best, s.θkind₀, s.cosθ₀, s.sinθ₀, 1, p, pc, d, tol)
    best = _theta_entry(s, best, s.θkind₁, s.cosθ₁, s.sinθ₁, -1, p, pc, d, tol)
    # ϕ planes, entering the wedge through one of its half-planes
    if !s.fullϕ
        w = s.ϕWedge
        for (along, nrm) in ((w.along1, w.normal1), (w.along2, w.normal2))
            t, dn = _phi_crossing(pc, d, along, nrm, T)
            (isnan(t) || dn <= 0) && continue
            _on_halfplane(along, pc + t * d, tol) && _valid_entry(s, p, d, t, best) && (best = t)
        end
    end
    # entering and immediately leaving (grazing an edge): no entry
    best < Inf && distance_to_out(s, p + best * d, d) <= tol && return T(Inf)
    return best
end

#---Drawing functions-------------------------------------------------------------------------------
#   Grid of nθ × nϕ quads on the outer sphere (rmax) and on the inner sphere (rmin, or collapsed to
#   the origin if rmin = 0, which makes the walls cones or sectors), closed by the walls at the θ
#   boundaries (cones or the plane z = 0) and at the two ϕ planes. All faces are oriented outwards.
function _sphere_grid(s::Sphere{T}, facets) where T
    nϕ = max(4, round(Int, facets * s.Δϕ / 2π))
    nθ = max(2, round(Int, facets / 2 * s.Δθ / π))
    return nθ, nϕ
end

function GeometryBasics.coordinates(s::Sphere{T}, facets=36) where T<:AbstractFloat
    nθ, nϕ = _sphere_grid(s, facets)
    points = Point3{T}[]
    for r in (s.rmax, s.rmin), i in 0:nθ, j in 0:nϕ
        θ, ϕ = s.θ₀ + s.Δθ * i / nθ, s.ϕ₀ + s.Δϕ * j / nϕ
        push!(points, Point3{T}(r * sin(θ) * cos(ϕ), r * sin(θ) * sin(ϕ), r * cos(θ)) + s.center)
    end
    return points
end

function GeometryBasics.faces(s::Sphere{T}, facets=36) where T<:AbstractFloat
    nθ, nϕ = _sphere_grid(s, facets)
    idx(layer, i, j) = layer * (nθ + 1) * (nϕ + 1) + i * (nϕ + 1) + j + 1     # layer 0: rmax, 1: rmin
    quads = QuadFace{Int}[]
    for i in 0:nθ-1, j in 0:nϕ-1                                             # spherical surfaces
        push!(quads, QuadFace{Int}(idx(0, i, j), idx(0, i+1, j), idx(0, i+1, j+1), idx(0, i, j+1)))
        s.rmin > 0 && push!(quads, QuadFace{Int}(idx(1, i, j), idx(1, i, j+1), idx(1, i+1, j+1), idx(1, i+1, j)))
    end
    for j in 0:nϕ-1                                                          # θ boundaries
        s.θkind₀ == THETA_NONE || push!(quads, QuadFace{Int}(idx(0, 0, j), idx(0, 0, j+1), idx(1, 0, j+1), idx(1, 0, j)))
        s.θkind₁ == THETA_NONE || push!(quads, QuadFace{Int}(idx(0, nθ, j), idx(1, nθ, j), idx(1, nθ, j+1), idx(0, nθ, j+1)))
    end
    if !s.fullϕ                                                              # ϕ planes
        for i in 0:nθ-1
            push!(quads, QuadFace{Int}(idx(0, i, 0), idx(1, i, 0), idx(1, i+1, 0), idx(0, i+1, 0)))
            push!(quads, QuadFace{Int}(idx(0, i, nϕ), idx(0, i+1, nϕ), idx(1, i+1, nϕ), idx(1, i, nϕ)))
        end
    end
    return quads
end
