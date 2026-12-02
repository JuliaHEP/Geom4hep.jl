#---Elliptical cone, paraboloid and hyperboloid-----------------------------------------------------
#   Solids bounded by the planes z = ±dz and by one or two quadric surfaces (as G4EllipticalCone,
#   G4Paraboloid and G4Hype). Each quadric is written f(p) <= 0 inside the solid, and along a ray
#   f(p + t v) = A t² + 2B t + C: the ray enters the region of the quadric at a root where the
#   derivative (A t + B) is negative, and leaves it where it is positive. The solid is the
#   intersection of the slab |z| <= dz and the regions of the quadrics, convex or not (the
#   hyperboloid), and the distances are computed in the same way for the three shapes.
#   The volumes, surfaces and safeties are those of Geant4.

"""
    EllipticalCone{T}(xsemi, ysemi, zheight, zcut)

Cone with an elliptical cross section (as G4EllipticalCone):
`(x/xsemi)² + (y/ysemi)² <= (zheight - z)²`, cut by the planes `z = ±zcut`. As in Geant4, the
semi-axes `xsemi` and `ysemi` are dimensionless: the semi-axes of the ellipse at `z` are
`xsemi (zheight - z)` and `ysemi (zheight - z)`, and the apex is at `z = zheight`. `zcut` is limited
to `zheight`.
"""
struct EllipticalCone{T<:AbstractFloat} <: AbstractShape{T}
    a::T        # semi-axes (slopes)
    b::T
    h::T        # height of the apex
    dz::T       # z cut
    # derived
    ia2::T      # 1/a², 1/b²
    ib2::T
    cosamin::T  # the distance to the lateral surface is ≈ (√(x²/a² + y²/b²) + z - h) cosamin
    xmax::T
    ymax::T
    rsph::T     # radius of the bounding sphere
end

function EllipticalCone{T}(xsemi, ysemi, zheight, zcut) where T<:AbstractFloat
    (xsemi > 0 && ysemi > 0 && zheight > 0) ||
        throw(ArgumentError("EllipticalCone: invalid semi-axes or height xsemi=$xsemi, ysemi=$ysemi, zheight=$zheight"))
    zcut > 0 || throw(ArgumentError("EllipticalCone: invalid z cut zcut=$zcut"))
    dz = min(zcut, zheight)
    amin = min(xsemi, ysemi)
    xmax, ymax = xsemi * (zheight + dz), ysemi * (zheight + dz)
    EllipticalCone{T}(xsemi, ysemi, zheight, dz, 1 / xsemi^2, 1 / ysemi^2, amin / sqrt(1 + amin^2),
                      xmax, ymax, sqrt(xmax^2 + ymax^2 + dz^2))
end

"""
    Paraboloid{T}(dz, rlo, rhi)

Paraboloid of revolution (as G4Paraboloid): `x² + y² <= k1 z + k2`, cut by the planes `z = ±dz`, with
the radius `rlo` at `-dz` and `rhi` at `+dz` (`0 <= rlo < rhi`).
"""
struct Paraboloid{T<:AbstractFloat} <: AbstractShape{T}
    dz::T
    rlo::T
    rhi::T
    # derived
    k1::T       # x² + y² = k1 z + k2
    k2::T
    rsph::T     # radius of the bounding sphere
end

function Paraboloid{T}(dz, rlo, rhi) where T<:AbstractFloat
    (dz > 0 && rlo >= 0 && rhi > rlo) ||
        throw(ArgumentError("Paraboloid: invalid dimensions dz=$dz, rlo=$rlo, rhi=$rhi (0 <= rlo < rhi)"))
    Paraboloid{T}(dz, rlo, rhi, (rhi^2 - rlo^2) / (2dz), (rhi^2 + rlo^2) / 2, sqrt(2rhi^2 + dz^2))
end

"""
    Hype{T}(rmin, rmax, inst, outst, dz)

Tube with hyperbolic surfaces (as G4Hype): `rmin² + tan²(inst) z² <= x² + y² <= rmax² + tan²(outst) z²`
and `|z| <= dz` (half length). `rmin` and `rmax` are the radii at `z = 0`, and `inst` and `outst`
the stereo angles of the inner and outer surfaces. With `rmin = 0` and `inst = 0` there is no
inner surface; with `rmin = 0` and `inst > 0` the inner surface is a cone.
"""
struct Hype{T<:AbstractFloat} <: AbstractShape{T}
    rmin::T
    rmax::T
    inst::T
    outst::T
    dz::T
    # derived
    tin::T      # tangents of the stereo angles and their squares
    tout::T
    tin2::T
    tout2::T
    endrmin::T  # radii at z = ±dz
    endrmax::T
    rsph::T     # radius of the bounding sphere
end

function Hype{T}(rmin, rmax, inst, outst, dz) where T<:AbstractFloat
    dz > 0 || throw(ArgumentError("Hype: invalid half length dz=$dz"))
    (rmin >= 0 && rmax > rmin) || throw(ArgumentError("Hype: invalid radii rmin=$rmin, rmax=$rmax"))
    inst, outst = abs(inst), abs(outst)                 # only tan² matters (any angle, as G4Hype)
    tin, tout = abs(tan(inst)), abs(tan(outst))
    (isfinite(tin) && isfinite(tout) && tin < 1e8 && tout < 1e8) ||
        throw(ArgumentError("Hype: invalid stereo angles inst=$inst, outst=$outst"))
    endrmin, endrmax = sqrt(rmin^2 + tin^2 * dz^2), sqrt(rmax^2 + tout^2 * dz^2)
    endrmin <= endrmax ||
        throw(ArgumentError("Hype: the inner surface is outside the outer one at z = ±dz ($endrmin > $endrmax)"))
    Hype{T}(rmin, rmax, inst, outst, dz, tin, tout, tin^2, tout^2, endrmin, endrmax, sqrt(endrmax^2 + dz^2))
end

const _QuadricShape{T} = Union{EllipticalCone{T},Paraboloid{T},Hype{T}}

#---Printing and meshing----------------------------------------------------------------------------
Base.show(io::IO, s::EllipticalCone{T}) where T = print(io, "EllipticalCone{$T}", (xsemi=s.a, ysemi=s.b, zheight=s.h, zcut=s.dz))
Base.show(io::IO, s::Paraboloid{T}) where T = print(io, "Paraboloid{$T}", (dz=s.dz, rlo=s.rlo, rhi=s.rhi))
Base.show(io::IO, s::Hype{T}) where T = print(io, "Hype{$T}", (rmin=s.rmin, rmax=s.rmax, inst=s.inst, outst=s.outst, dz=s.dz))

GeometryBasics.mesh(s::EllipticalCone{T}; facets::Integer=64) where T =
    _scaled_revolution_mesh(T, [(-s.dz, 0.0, s.h + s.dz, s.dz, 0.0, s.h - s.dz)], s.a, s.b, facets)
function GeometryBasics.mesh(s::Paraboloid{T}; facets::Integer=64) where T
    n = max(div(facets, 4), 4)                          # rings at equal steps of the radius
    ρs = range(s.rlo, s.rhi, length=n + 1)
    zs = [clamp((ρ^2 - s.k2) / s.k1, -s.dz, s.dz) for ρ in ρs]
    sections = [(zs[i], 0.0, ρs[i], zs[i+1], 0.0, ρs[i+1]) for i in 1:n]
    _scaled_revolution_mesh(T, sections, 1.0, 1.0, facets)
end
function GeometryBasics.mesh(s::Hype{T}; facets::Integer=64) where T
    n = max(div(facets, 4), 4)
    zs = range(-s.dz, s.dz, length=n + 1)
    rin(z) = sqrt(s.rmin^2 + s.tin2 * z^2)
    rout(z) = sqrt(s.rmax^2 + s.tout2 * z^2)
    sections = [(zs[i], rin(zs[i]), rout(zs[i]), zs[i+1], rin(zs[i+1]), rout(zs[i+1])) for i in 1:n]
    _scaled_revolution_mesh(T, sections, 1.0, 1.0, facets)
end
GeometryBasics.coordinates(s::_QuadricShape, facets=64) = coordinates(GeometryBasics.mesh(s; facets))
GeometryBasics.faces(s::_QuadricShape, facets=64) = faces(GeometryBasics.mesh(s; facets))

#---Volumes, surfaces and extents--------------------------------------------------------------------
function capacity(s::EllipticalCone{T}) where T
    x0, y0 = s.a * s.h, s.b * s.h                     # semi-axes at z = 0
    kmin, kmax = (s.h - s.dz) / s.h, (s.h + s.dz) / s.h
    (kmax^3 - kmin^3) * π * x0 * y0 * s.h / 3
end
function surface(s::EllipticalCone{T}) where T
    x0, y0 = Float64(s.a * s.h), Float64(s.b * s.h)
    kmin, kmax = (s.h - s.dz) / s.h, (s.h + s.dz) / s.h
    T((kmax^2 - kmin^2) * _elliptic_cone_lateral_area(x0, y0, Float64(s.h)) + π * x0 * y0 * (kmax^2 + kmin^2))
end

# Lateral area of an elliptic cone with base semi-axes A and B and height H (as G4GeomTools), with
# the complete elliptic integral of the second kind E(e) = perimeter of the ellipse (1, √(1-e²)) / 4
function _elliptic_cone_lateral_area(A, B, H)
    a, b = max(A, B), min(A, B)
    e = sqrt((1 - b / a) * (1 + b / a)) / hypot(1, b / H)
    2a * hypot(b, H) * _ellipse_perimeter(1.0, sqrt((1 - e) * (1 + e))) / 4
end

capacity(s::Paraboloid{T}) where T = π * (s.rlo^2 + s.rhi^2) * s.dz
function surface(s::Paraboloid{T}) where T
    k1, r1, r2 = Float64(s.k1), Float64(s.rlo), Float64(s.rhi)
    lateral = π * k1^2 / 6 * ((1 + 4r2^2 / k1^2)^1.5 - (1 + 4r1^2 / k1^2)^1.5)
    T(lateral + π * (r1^2 + r2^2))
end

capacity(s::Hype{T}) where T = 2π * s.dz * (2 * (s.rmax^2 - s.rmin^2) + s.endrmax^2 - s.endrmin^2) / 3
# ∫ from 0 to dz of √(a² + k² z²), with k² = t²(1 + t²): the area of the hyperboloid of radius a and
# stereo tangent t, between -dz and dz, is 4π times it
function _hyperboloid_half_area(a, t, dz)
    k = t * sqrt(1 + t^2)
    k == 0 && return a * dz
    a == 0 && return k * dz^2 / 2
    dz / 2 * sqrt(a^2 + k^2 * dz^2) + a^2 / (2k) * asinh(k * dz / a)
end
surface(s::Hype{T}) where T = T(4π * (_hyperboloid_half_area(Float64(s.rmax), Float64(s.tout), Float64(s.dz)) +
                                      _hyperboloid_half_area(Float64(s.rmin), Float64(s.tin), Float64(s.dz))) +
                                 2π * (Float64(s.endrmax)^2 - Float64(s.endrmin)^2))

_xymax(s::EllipticalCone) = s.xmax, s.ymax
_xymax(s::Paraboloid) = s.rhi, s.rhi
_xymax(s::Hype) = s.endrmax, s.endrmax
function extent(s::_QuadricShape{T}) where T
    xmax, ymax = _xymax(s)
    (Point3{T}(-xmax, -ymax, -s.dz), Point3{T}(xmax, ymax, s.dz))
end

#---Quadric surfaces----------------------------------------------------------------------------------
_nquadrics(::EllipticalCone) = 1
_nquadrics(::Paraboloid) = 1
_nquadrics(s::Hype) = s.endrmin > 0 ? 2 : 1          # the inner surface exists

# Coefficients (A, B, C) of f(p + t v) = A t² + 2B t + C, for the quadric i (f <= 0 inside)
@inline function _quadric(s::EllipticalCone{T}, i, p, v) where T
    hz = s.h - p[3]
    (v[1]^2 * s.ia2 + v[2]^2 * s.ib2 - v[3]^2,
     p[1] * v[1] * s.ia2 + p[2] * v[2] * s.ib2 + hz * v[3],
     p[1]^2 * s.ia2 + p[2]^2 * s.ib2 - hz^2)
end
@inline _quadric(s::Paraboloid{T}, i, p, v) where T =
    (v[1]^2 + v[2]^2, p[1] * v[1] + p[2] * v[2] - s.k1 * v[3] / 2, p[1]^2 + p[2]^2 - s.k1 * p[3] - s.k2)
@inline function _quadric(s::Hype{T}, i, p, v) where T
    sg, r2, t2 = i == 1 ? (one(T), s.rmax^2, s.tout2) : (-one(T), s.rmin^2, s.tin2)
    (sg * (v[1]^2 + v[2]^2 - t2 * v[3]^2),
     sg * (p[1] * v[1] + p[2] * v[2] - t2 * p[3] * v[3]),
     sg * (p[1]^2 + p[2]^2 - r2 - t2 * p[3]^2))
end

# Approximate signed distance to the quadric i (positive outside), for the classification of the
# points (the safeties are below)
@inline function _lateral(s::EllipticalCone{T}, p, i) where T
    (sqrt(p[1]^2 * s.ia2 + p[2]^2 * s.ib2) + p[3] - s.h) * s.cosamin
end
@inline function _lateral(s::Paraboloid{T}, p, i) where T
    ρ2 = p[1]^2 + p[2]^2
    (ρ2 - s.k1 * p[3] - s.k2) / sqrt(4ρ2 + s.k1^2)
end
@inline function _lateral(s::Hype{T}, p, i) where T
    ρ2 = p[1]^2 + p[2]^2
    f = i == 1 ? ρ2 - s.rmax^2 - s.tout2 * p[3]^2 : s.rmin^2 + s.tin2 * p[3]^2 - ρ2
    t2 = i == 1 ? s.tout2 : s.tin2
    f / max(2sqrt(ρ2 + t2^2 * p[3]^2), floatmin(T))
end
@inline function _lateral(s::_QuadricShape{T}, p) where T
    d = _lateral(s, p, 1)
    _nquadrics(s) == 2 ? max(d, _lateral(s, p, 2)) : d
end

# Gradient of the quadric i (outwards)
@inline _gradient(s::EllipticalCone{T}, p, i) where T = Vector3{T}(p[1] * s.ia2, p[2] * s.ib2, sqrt(p[1]^2 * s.ia2 + p[2]^2 * s.ib2))
@inline _gradient(s::Paraboloid{T}, p, i) where T = Vector3{T}(2p[1], 2p[2], -s.k1)
@inline _gradient(s::Hype{T}, p, i) where T = i == 1 ? Vector3{T}(p[1], p[2], -s.tout2 * p[3]) : Vector3{T}(-p[1], -p[2], s.tin2 * p[3])

# Roots of A t² + 2B t + C, NaN when there are none or the ray only scratches the surface (the
# discriminant is within the rounding errors)
@inline function _quadric_roots(A::T, B::T, C::T) where T
    D = B * B - A * C
    D <= 16eps(T) * (B * B + abs(A * C)) && return T(NaN), T(NaN)
    q = -(B + copysign(sqrt(D), B))
    q / A, C / q
end

# A Newton step on the root t of the quadric i (for the precision of Float32)
@inline function _newton(s::_QuadricShape{T}, i, p, v, t::T) where T
    _, B, C = _quadric(s, i, p + t * v, v)
    B == 0 && return t
    corr = C / (2B)
    abs(corr) < 10tolerance(T) ? t - corr : t
end

#---Shape functions-----------------------------------------------------------------------------------
function inside(s::_QuadricShape{T}, p::Point3{T})::Int64 where T
    dist = max(abs(p[3]) - s.dz, _lateral(s, p))
    dist > tolerance(T)/2 ? kOutside : dist > -tolerance(T)/2 ? kSurface : kInside
end

function normal(s::_QuadricShape{T}, p::Point3{T}) where T
    halftol = tolerance(T)/2
    n = zero(Vector3{T})
    abs(abs(p[3]) - s.dz) <= halftol && (n += Vector3{T}(0, 0, copysign(1, p[3])))
    for i in 1:_nquadrics(s)
        if abs(_lateral(s, p, i)) <= halftol
            g = _gradient(s, p, i)
            iszero(g) && (g = Vector3{T}(0, 0, s isa EllipticalCone ? 1 : 0))     # apex
            iszero(g) || (n += normalize(g))
        end
    end
    iszero(n) ? n : normalize(n)
end

function distance_to_in(s::_QuadricShape{T}, p::Point3{T}, v::Vector3{T})::T where T
    halftol = tolerance(T)/2
    xmax, ymax = _xymax(s)
    # flying away from the bounding box
    safex, safey, safez = abs(p[1]) - xmax, abs(p[2]) - ymax, abs(p[3]) - s.dz
    (safez >= -halftol && p[3] * v[3] >= 0) && return T(Inf)
    (safey >= -halftol && p[2] * v[2] >= 0) && return T(Inf)
    (safex >= -halftol && p[1] * v[1] >= 0) && return T(Inf)
    max(safez, _lateral(s, p)) < -halftol && return T(-1)                 # inside
    # far points are moved closer, for the precision of the quadratic equations
    offset = zero(T)
    safe = max(safex, safey, safez)
    if safe > 32s.rsph
        offset = T(1 - 1e-8) * safe - 2s.rsph
        p = p + offset * v
    end
    tmin = T(Inf)
    # the plane on the side of the point
    if abs(p[3]) - s.dz >= -halftol && p[3] * v[3] < 0
        t = (abs(p[3]) - s.dz) / abs(v[3])
        q = p + t * v
        _lateral(s, Point3{T}(q[1], q[2], copysign(s.dz, p[3]))) <= halftol && (tmin = t)
    end
    # the quadrics, where the ray enters their region
    nq = _nquadrics(s)
    for i in 1:nq
        A, B, C = _quadric(s, i, p, v)
        for t in _quadric_roots(A, B, C)
            (t >= -halftol && t < tmin && A * t + B < 0) || continue          # false for NaN
            t > tolerance(T) && (t = _newton(s, i, p, v, t))
            q = p + t * v
            abs(q[3]) - s.dz <= halftol || continue
            nq == 2 && _lateral(s, q, 3 - i) > halftol && continue
            tmin = t
        end
    end
    isinf(tmin) && return tmin
    return tmin < halftol ? offset : tmin + offset
end

function distance_to_out(s::_QuadricShape{T}, p::Point3{T}, v::Vector3{T})::T where T
    halftol = tolerance(T)/2
    distZ = abs(p[3]) - s.dz
    max(distZ, _lateral(s, p)) > halftol && return T(-1)                 # outside
    (distZ >= -halftol && p[3] * v[3] > 0) && return zero(T)               # leaving through a plane
    tmin = v[3] == 0 ? T(Inf) : (copysign(s.dz, v[3]) - p[3]) / v[3]
    # the quadrics, where the ray leaves their region
    for i in 1:_nquadrics(s)
        A, B, C = _quadric(s, i, p, v)
        (B > 0 && _lateral(s, p, i) >= -halftol) && return zero(T)          # leaving through the side
        for t in _quadric_roots(A, B, C)
            (t > 0 && t < tmin && A * t + B > 0) || continue                 # false for NaN
            t > tolerance(T) && (t = _newton(s, i, p, v, t))
            tmin = t
        end
    end
    return max(tmin, zero(T))
end

#---Safeties------------------------------------------------------------------------------------------
# Elliptical cone (as G4EllipticalCone): √(x²/a² + y²/b²) + z is Lipschitz with the constant
# 1/cosamin, which makes the estimate of _lateral a lower bound of the distance
safety_to_in(s::EllipticalCone{T}, p::Point3{T}) where T = max(_lateral(s, p, 1), abs(p[3]) - s.dz)
safety_to_out(s::EllipticalCone{T}, p::Point3{T}) where T = min(-_lateral(s, p, 1), s.dz - abs(p[3]))

# Paraboloid: from outside, the distance to the plane tangent to the paraboloid at the height of the
# point (as G4Paraboloid: the paraboloid is convex)
function safety_to_in(s::Paraboloid{T}, p::Point3{T}) where T
    safz = abs(p[3]) - s.dz
    ρ = sqrt(p[1]^2 + p[2]^2)
    g2 = s.k1 * p[3] + s.k2                                  # radius² of the paraboloid at z
    g2 <= 0 && return max(safz, ρ - s.rhi)
    g = sqrt(g2)
    dρ = ρ - g
    dρ <= 0 && return safz > 0 ? safz : -safety_to_out(s, p)
    talf = 2g / s.k1                                         # dz/dρ of the paraboloid
    max(safz, dρ * talf / sqrt(1 + talf^2))
end

# From inside, the best of the lower bounds: the distance to the cone through the edges of the
# paraboloid (as G4Paraboloid), and the radial distance h scaled by the slope of the paraboloid.
# The nearest point is within h, and either below a height zc (then it is farther than z - zc) or
# above it (then the slope is at most the one at zc): a few zc are tried, as the slope is infinite
# at the tip of a paraboloid with rlo = 0.
function safety_to_out(s::Paraboloid{T}, p::Point3{T}) where T
    safz = s.dz - abs(p[3])
    ρ = sqrt(p[1]^2 + p[2]^2)
    g = sqrt(max(s.k1 * p[3] + s.k2, zero(T)))
    h = g - ρ
    h < 0 && return min(safz, h)                             # outside
    tanr = (s.rhi - s.rlo) / (2s.dz)
    safe = (tanr * p[3] + (s.rlo + s.rhi) / 2 - ρ) / sqrt(1 + tanr^2)
    for f in (T(1), T(1/2), T(1/4))
        zc = p[3] - f * h
        below = zc > -s.dz ? f * h : T(Inf)                  # no lateral surface below -dz
        zc = max(zc, -s.dz)
        gc2 = s.k1 * zc + s.k2
        safe = max(safe, min(below, h * 2sqrt(gc2) / sqrt(4gc2 + s.k1^2)))
    end
    min(safz, safe)
end

# Hyperboloid (as G4Hype): lower bounds of the distance to a hyperbola r² = r0² + tan²ϕ z², from
# outside (to the chord between two points of the hyperbola) and from inside (to the tangent)
function _hype_dist_outside(pr::T, pz::T, r0::T, tanϕ::T) where T
    tanϕ < floatmin(T) && return pr - r0
    tan2ϕ = tanϕ^2
    z1, z2 = pz, (pr * tanϕ + pz) / (1 + tan2ϕ)
    r1, r2 = sqrt(r0^2 + z1^2 * tan2ϕ), sqrt(r0^2 + z2^2 * tan2ϕ)
    dr, dz = r2 - r1, z2 - z1
    len = sqrt(dr^2 + dz^2)
    len < floatmin(T) && return sqrt((pr - r1)^2 + (pz - z1)^2)
    abs((pr - r1) * dz - (pz - z1) * dr) / len
end
function _hype_dist_inside(pr::T, pz::T, r0::T, tan2ϕ::T) where T
    tan2ϕ < floatmin(T) && return r0 - pr
    rh = sqrt(r0^2 + pz^2 * tan2ϕ)
    abs((pr - rh) * rh) / sqrt(rh^2 + (pz * tan2ϕ)^2)
end

function safety_to_in(s::Hype{T}, p::Point3{T}) where T
    absz, r = abs(p[3]), sqrt(p[1]^2 + p[2]^2)
    sigz = absz - s.dz
    est = max(sigz, _lateral(s, p))
    est <= 0 && return est                                   # inside
    hasinner = _nquadrics(s) == 2
    # the regions where the nearest point is an edge: beyond the plane and the normal of the
    # hyperboloid at the edge (r_end, dz), which is (r_end, -tan² dz) for the outer surface
    dr = r - s.endrmax
    dr >= 0 && sigz * s.endrmax >= -dr * s.tout2 * s.dz && return sqrt(dr^2 + sigz^2)
    if hasinner
        dr = s.endrmin - r
        dr >= 0 && sigz >= 0 && sigz * s.endrmin >= dr * s.tin2 * s.dz && return sqrt(dr^2 + sigz^2)
    end
    r^2 > s.rmax^2 + s.tout2 * absz^2 && return max(sigz, _hype_dist_outside(r, absz, s.rmax, s.tout))
    hasinner && r^2 < s.rmin^2 + s.tin2 * absz^2 && return max(sigz, _hype_dist_inside(r, absz, s.rmin, s.tin2))
    sigz
end

function safety_to_out(s::Hype{T}, p::Point3{T}) where T
    absz, r = abs(p[3]), sqrt(p[1]^2 + p[2]^2)
    est = max(absz - s.dz, _lateral(s, p))
    est > 0 && return -est                                   # outside
    safe = min(s.dz - absz, _hype_dist_inside(r, absz, s.rmax, s.tout2))
    _nquadrics(s) == 2 && (safe = min(safe, _hype_dist_outside(r, absz, s.rmin, s.tin)))
    safe
end
