#---Elliptical tube and ellipsoid--------------------------------------------------------------------
#   The algorithms are those of G4EllipticalTube and G4Ellipsoid (E. Tcherniaev, Geant4 11): the shape
#   is scaled to a cylinder or a sphere of radius R (the smallest semi-axis), where the lateral
#   surface is a quadric, and the distance to it is approximated by Q1 (x² + y² (+ z²)) - Q2.

"""
    EllipticalTube{T}(dx, dy, dz)

Tube with an elliptical cross section (as G4EllipticalTube): `x²/dx² + y²/dy² <= 1` and `|z| <= dz`
(half length).
"""
struct EllipticalTube{T<:AbstractFloat} <: AbstractShape{T}
    dx::T
    dy::T
    dz::T
    # derived
    rsph::T    # radius of the bounding sphere
    r::T       # radius after the scaling of the ellipse to a circle
    sx::T      # scale factors
    sy::T
    q1::T      # distance to the lateral surface ≈ q1 (x² + y²) - q2 (scaled coordinates)
    q2::T
    scratch::T # discriminant of a scratching ray, within the calculation error
end

function EllipticalTube{T}(dx, dy, dz) where T<:AbstractFloat
    dmin = 2tolerance(T)
    (dx >= dmin && dy >= dmin && dz >= dmin) || throw(ArgumentError("EllipticalTube: invalid dimensions dx=$dx, dy=$dy, dz=$dz"))
    halftol = tolerance(T) / 2
    r = min(dx, dy)
    EllipticalTube{T}(dx, dy, dz, sqrt(dx^2 + dy^2 + dz^2), r, r / dx, r / dy,
                      0.5 / r, 0.5 * (r + halftol^2 / r), 2 * r^2 * eps(T))
end

"""
    Ellipsoid{T}(ax, by, cz, zbottom=0, ztop=0)

Ellipsoid (as G4Ellipsoid) with semi-axes `ax`, `by` and `cz`, cut by the planes `z = zbottom` and
`z = ztop`. As in Geant4, when both cuts are 0 the ellipsoid is not cut, and the cuts beyond the
semi-axis `cz` are ignored.
"""
struct Ellipsoid{T<:AbstractFloat} <: AbstractShape{T}
    dx::T
    dy::T
    dz::T
    zbottom::T
    ztop::T
    # derived
    xmax::T    # extent in x and y (smaller than the semi-axes if the cuts are on the same side)
    ymax::T
    rsph::T    # radius of the bounding sphere
    r::T       # radius after the scaling of the ellipsoid to a sphere
    sx::T      # scale factors
    sy::T
    sz::T
    zmidcut::T # middle and half distance of the cuts (scaled)
    zdimcut::T
    q1::T      # distance to the lateral surface ≈ q1 (x² + y² + z²) - q2 (scaled coordinates)
    q2::T
end

function Ellipsoid{T}(ax, by, cz, zbottom=0, ztop=0) where T<:AbstractFloat
    dmin = 2tolerance(T)
    (ax >= dmin && by >= dmin && cz >= dmin) || throw(ArgumentError("Ellipsoid: invalid semi-axes ax=$ax, by=$by, cz=$cz"))
    zb, zt = Float64(zbottom), Float64(ztop)
    zb == 0 && zt == 0 && ((zb, zt) = (-cz, cz))
    (zb >= cz || zt <= -cz || zb >= zt) && throw(ArgumentError("Ellipsoid: invalid z cuts zbottom=$zbottom, ztop=$ztop"))
    zb, zt = max(zb, -cz), min(zt, cz)
    xmax, ymax = Float64(ax), Float64(by)
    for zc in (zb > 0 ? zb : 0.0, zt < 0 ? zt : 0.0)       # both cuts above or below the centre
        f = sqrt((1 - zc / cz) * (1 + zc / cz))
        xmax *= f; ymax *= f
    end
    r = min(ax, by, cz)
    sx, sy, sz = r / ax, r / by, r / cz
    halftol = tolerance(T) / 2
    Ellipsoid{T}(ax, by, cz, zb, zt, xmax, ymax, max(ax, by, cz), r, sx, sy, sz,
                 (zt + zb) / 2 * sz, (zt - zb) / 2 * sz, 0.5 / r, 0.5 * r + halftol^2 * 0.5 / r)
end

#---Printing and meshing----------------------------------------------------------------------------
Base.show(io::IO, s::EllipticalTube{T}) where T = print(io, "EllipticalTube{$T}", (dx=s.dx, dy=s.dy, dz=s.dz))
Base.show(io::IO, s::Ellipsoid{T}) where T = print(io, "Ellipsoid{$T}", (ax=s.dx, ay=s.dy, cz=s.dz, zbottom=s.zbottom, ztop=s.ztop))

# Surface of revolution of a profile of radius 1, scaled in x and y (closed and oriented outwards)
function _scaled_revolution_mesh(::Type{T}, sections, sx, sy, facets) where T
    nseg = max(div(facets, 2), 8)
    ϕs = [2π * k / nseg for k in 0:nseg-1]
    points, quads = _revolution_mesh(T, sections, ϕs, true)
    points = [GeometryBasics.Point3{T}(p[1] * sx, p[2] * sy, p[3]) for p in points]
    Mesh(points, quads)
end
GeometryBasics.mesh(s::EllipticalTube{T}; facets::Integer=64) where T =
    _scaled_revolution_mesh(T, [(-s.dz, 0.0, 1.0, s.dz, 0.0, 1.0)], s.dx, s.dy, facets)
function GeometryBasics.mesh(s::Ellipsoid{T}; facets::Integer=64) where T
    # rings at equal steps of the polar angle (z = cz cos θ), between the cuts
    θt, θb = acos(clamp(s.ztop / s.dz, -1, 1)), acos(clamp(s.zbottom / s.dz, -1, 1))
    n = max(div(facets, 4), 4)
    θs = range(θb, θt, length=n + 1)                       # increasing z
    zr = [(s.dz * cos(θ), sin(θ)) for θ in θs]
    sections = [(zr[i][1], 0.0, zr[i][2], zr[i+1][1], 0.0, zr[i+1][2]) for i in 1:n]
    _scaled_revolution_mesh(T, sections, s.dx, s.dy, facets)
end
GeometryBasics.coordinates(s::Union{EllipticalTube,Ellipsoid}, facets=64) = coordinates(GeometryBasics.mesh(s; facets))
GeometryBasics.faces(s::Union{EllipticalTube,Ellipsoid}, facets=64) = faces(GeometryBasics.mesh(s; facets))

#---Basic functions: EllipticalTube-----------------------------------------------------------------
capacity(s::EllipticalTube{T}) where T = 2π * s.dx * s.dy * s.dz
surface(s::EllipticalTube{T}) where T = T(2 * (π * s.dx * s.dy + _ellipse_perimeter(s.dx, s.dy) * s.dz))
extent(s::EllipticalTube{T}) where T = (Point3{T}(-s.dx, -s.dy, -s.dz), Point3{T}(s.dx, s.dy, s.dz))

# Perimeter of an ellipse: 4a E(e), with the complete elliptic integral of the second kind computed
# with the arithmetic-geometric mean
function _ellipse_perimeter(a, b)
    a, b = Float64(max(abs(a), abs(b))), Float64(min(abs(a), abs(b)))
    b == a && return 2π * a
    x, y = 1.0, b / a                       # AGM of 1 and sqrt(1 - e²)
    s, p = (1 - y^2) / 2, 0.5               # sum of 2^(n-1) c_n², with c_0 = e
    while abs(x - y) > 1e-15 * x
        x, y, c = (x + y) / 2, sqrt(x * y), (x - y) / 2
        p *= 2
        s += p * c^2
    end
    K = π / (2x)
    4a * K * (1 - s)
end

@inline function _eltube_dists(s::EllipticalTube{T}, p::Point3{T}) where T
    x, y = p[1] * s.sx, p[2] * s.sy
    s.q1 * (x * x + y * y) - s.q2, abs(p[3]) - s.dz
end

function inside(s::EllipticalTube{T}, p::Point3{T})::Int64 where T
    distR, distZ = _eltube_dists(s, p)
    dist = max(distR, distZ)
    dist > tolerance(T)/2 ? kOutside : dist > -tolerance(T)/2 ? kSurface : kInside
end

function normal(s::EllipticalTube{T}, p::Point3{T}) where T
    distR, distZ = _eltube_dists(s, p)
    n = zero(Vector3{T})
    abs(distR) <= tolerance(T)/2 && (n += normalize(Vector3{T}(p[1] * s.dy^2, p[2] * s.dx^2, 0)))
    abs(distZ) <= tolerance(T)/2 && (n += Vector3{T}(0, 0, copysign(1, p[3])))
    iszero(n) ? n : normalize(n)
end

function safety_to_in(s::EllipticalTube{T}, p::Point3{T}) where T
    distB = max(abs(p[1]) - s.dx, abs(p[2]) - s.dy, abs(p[3]) - s.dz)
    x, y = p[1] * s.sx, p[2] * s.sy
    max(distB, sqrt(x * x + y * y) - s.r)
end

function safety_to_out(s::EllipticalTube{T}, p::Point3{T}) where T
    x, y = p[1] * s.sx, p[2] * s.sy
    min(s.dz - abs(p[3]), s.r - sqrt(x * x + y * y))
end

function distance_to_in(s::EllipticalTube{T}, p::Point3{T}, v::Vector3{T})::T where T
    halftol = tolerance(T)/2
    # flying away from the bounding box
    safex, safey, safez = abs(p[1]) - s.dx, abs(p[2]) - s.dy, abs(p[3]) - s.dz
    (safez >= -halftol && p[3] * v[3] >= 0) && return T(Inf)
    (safey >= -halftol && p[2] * v[2] >= 0) && return T(Inf)
    (safex >= -halftol && p[1] * v[1] >= 0) && return T(Inf)
    distR, distZ = _eltube_dists(s, p)
    max(distR, distZ) < -halftol && return T(-1)                      # inside
    # far points are moved closer, for the precision of the quadratic equation
    offset = zero(T)
    if max(safex, safey, safez) > 32s.rsph
        offset = T(1 - 1e-8) * norm(p) - 2s.rsph
        p = p + offset * v
    end
    # scaled to a cylinder: A t² + 2B t + C = 0
    px, py, pz = p[1] * s.sx, p[2] * s.sy, p[3]
    vx, vy, vz = v[1] * s.sx, v[2] * s.sy, v[3]
    rr = px * px + py * py
    A = vx * vx + vy * vy
    B = px * vx + py * vy
    C = rr - s.r^2
    D = B * B - A * C
    distR = s.q1 * rr - s.q2
    parallel = A < eps(T) || abs(vz) >= 1
    (distR >= -halftol && (B >= 0 || parallel)) && return T(Inf)
    invz = vz == 0 ? floatmax(T) : -1 / vz
    dz = copysign(s.dz, invz)
    tzmin, tzmax = (pz - dz) * invz, (pz + dz) * invz
    parallel && return tzmin < halftol ? offset : tzmin + offset
    D <= A * A * s.scratch && return T(Inf)                           # touch or miss
    tmp = -B - copysign(sqrt(D), B)
    t1, t2 = tmp / A, C / tmp
    tin, tout = max(tzmin, min(t1, t2)), min(tzmax, max(t1, t2))
    tout <= tin + halftol && return T(Inf)
    return tin < halftol ? offset : tin + offset
end

function distance_to_out(s::EllipticalTube{T}, p::Point3{T}, v::Vector3{T})::T where T
    halftol = tolerance(T)/2
    pz, vz = p[3], v[3]
    px, py = p[1] * s.sx, p[2] * s.sy
    vx, vy = v[1] * s.sx, v[2] * s.sy
    rr = px * px + py * py
    distZ = abs(pz) - s.dz
    distR = s.q1 * rr - s.q2
    max(distZ, distR) > halftol && return T(-1)                       # outside
    (distZ >= -halftol && pz * vz > 0) && return zero(T)               # leaving through a base
    tzmax = vz == 0 ? floatmax(T) : (copysign(s.dz, vz) - pz) / vz
    B = px * vx + py * vy
    (distR >= -halftol && B > 0) && return zero(T)                     # leaving through the side
    A = vx * vx + vy * vy
    C = rr - s.r^2
    D = B * B - A * C
    (A < eps(T) || abs(vz) >= 1) && return tzmax                      # parallel to z
    D <= A * A * s.scratch && return zero(T)
    tmp = -B - copysign(sqrt(D), B)
    return min(tzmax, max(tmp / A, C / tmp))
end

#---Basic functions: Ellipsoid----------------------------------------------------------------------
function capacity(s::Ellipsoid{T}) where T
    (; dx, dy, dz, zbottom, ztop) = s
    piab3 = π * dx * dy / 3
    v = 4piab3 * dz
    zbottom > -dz && (h = 1 + zbottom / dz; v -= piab3 * h^2 * (2dz - zbottom))
    ztop < dz && (h = 1 - ztop / dz; v -= piab3 * h^2 * (2dz + ztop))
    v
end

function surface(s::Ellipsoid{T}) where T
    (; dx, dy, dz, zbottom, ztop) = s
    a = _ellipsoid_lateral_area(Float64(dx), Float64(dy), Float64(dz), Float64(zbottom), Float64(ztop))
    zbottom > -dz && (h = 1 + zbottom / dz; a += π * dx * dy * h * (2 - h))
    ztop < dz && (h = 1 - ztop / dz; a += π * dx * dy * h * (2 - h))
    T(a)
end

# Area of the lateral surface between the cuts (as G4Ellipsoid::LateralSurfaceArea: analytical for
# a spheroid, otherwise integrated along ϕ)
function _ellipsoid_lateral_area(A, B, C, zmin, zmax)
    zmax_c, zmin_c = min(zmax, C) / C, max(zmin, -C) / C
    ϵ = 4eps(Float64)
    function strip(kk)              # area per unit of A*B*ϕ, for kk = c²/r(ϕ)², 2 × ∫ over z
        if kk < 1 - ϵ
            root = sqrt(1 - kk); tmax, tmin = zmax_c * root, zmin_c * root; invk = 1 / sqrt(kk)
            (zmax_c * sqrt(kk + tmax^2) - zmin_c * sqrt(kk + tmin^2)) + (asinh(tmax * invk) - asinh(tmin * invk)) * kk / root
        elseif kk > 1 + ϵ
            root = sqrt(kk - 1); tmax, tmin = zmax_c * root, zmin_c * root; invk = 1 / sqrt(kk)
            (zmax_c * sqrt(kk - tmax^2) - zmin_c * sqrt(kk - tmin^2)) + (asin(tmax * invk) - asin(tmin * invk)) * kk / root
        else
            2 * (zmax_c - zmin_c)
        end
    end
    A == B && return π * A * B * strip((C / A)^2)
    nϕ = 1000
    dϕ = (π / 2) / nϕ
    sum(1:nϕ) do i
        sinϕ = sin(dϕ * (i - 0.5))
        2 * A * B * dϕ * strip(C^2 / A^2 + (C^2 / B^2 - C^2 / A^2) * sinϕ^2)
    end
end

extent(s::Ellipsoid{T}) where T = (Point3{T}(-s.xmax, -s.ymax, s.zbottom), Point3{T}(s.xmax, s.ymax, s.ztop))

@inline function _ellipsoid_dists(s::Ellipsoid{T}, p::Point3{T}) where T
    x, y, z = p[1] * s.sx, p[2] * s.sy, p[3] * s.sz
    s.q1 * (x * x + y * y + z * z) - s.q2, abs(z - s.zmidcut) - s.zdimcut
end

function inside(s::Ellipsoid{T}, p::Point3{T})::Int64 where T
    distR, distZ = _ellipsoid_dists(s, p)
    dist = max(distR, distZ)
    dist > tolerance(T)/2 ? kOutside : dist > -tolerance(T)/2 ? kSurface : kInside
end

function normal(s::Ellipsoid{T}, p::Point3{T}) where T
    distR, distZ = _ellipsoid_dists(s, p)
    n = zero(Vector3{T})
    abs(distZ) <= tolerance(T)/2 && (n += Vector3{T}(0, 0, copysign(1, p[3] * s.sz - s.zmidcut)))
    abs(distR) <= tolerance(T)/2 && (n += normalize(Vector3{T}(p[1] * s.sx^2, p[2] * s.sy^2, p[3] * s.sz^2)))
    iszero(n) ? n : normalize(n)
end

function safety_to_in(s::Ellipsoid{T}, p::Point3{T}) where T
    distB = max(abs(p[1]) - s.xmax, abs(p[2]) - s.ymax, p[3] - s.ztop, s.zbottom - p[3])
    x, y, z = p[1] * s.sx, p[2] * s.sy, p[3] * s.sz
    max(distB, sqrt(x * x + y * y + z * z) - s.r)
end

function safety_to_out(s::Ellipsoid{T}, p::Point3{T}) where T
    x, y, z = p[1] * s.sx, p[2] * s.sy, p[3] * s.sz
    min(s.ztop - p[3], p[3] - s.zbottom, s.r - sqrt(x * x + y * y + z * z))
end

function distance_to_in(s::Ellipsoid{T}, p::Point3{T}, v::Vector3{T})::T where T
    halftol = tolerance(T)/2
    # flying away from the bounding box
    safex, safey = abs(p[1]) - s.xmax, abs(p[2]) - s.ymax
    safet, safeb = p[3] - s.ztop, s.zbottom - p[3]
    (safex >= -halftol && p[1] * v[1] >= 0) && return T(Inf)
    (safey >= -halftol && p[2] * v[2] >= 0) && return T(Inf)
    (safet >= -halftol && v[3] >= 0) && return T(Inf)
    (safeb >= -halftol && v[3] <= 0) && return T(Inf)
    distR, distZ = _ellipsoid_dists(s, p)
    max(distR, distZ) < -halftol && return T(-1)                      # inside
    # far points are moved closer, for the precision of the quadratic equation
    offset = zero(T)
    safe = max(safex, safey, safet, safeb)
    if safe > 32s.rsph
        offset = T(1 - 1e-8) * safe - 2s.rsph
        p = p + offset * v
    end
    # scaled to a sphere: A t² + 2B t + C = 0
    px, py, pz = p[1] * s.sx, p[2] * s.sy, p[3] * s.sz
    vx, vy, vz = v[1] * s.sx, v[2] * s.sy, v[3] * s.sz
    pzcut = pz - s.zmidcut
    (abs(pzcut) - s.zdimcut >= -halftol && pzcut * vz >= 0) && return T(Inf)
    rr = px * px + py * py + pz * pz
    pv = px * vx + py * vy + pz * vz
    (s.q1 * rr - s.q2 >= -halftol && pv >= 0) && return T(Inf)
    A = vx * vx + vy * vy + vz * vz
    C = rr - s.r^2
    D = pv * pv - A * C
    D <= A * A * s.r * tolerance(T) && return T(Inf)                  # miss or scratch
    invz = vz == 0 ? floatmax(T) : -1 / vz
    dz = copysign(s.zdimcut, invz)
    tzmin, tzmax = (pzcut - dz) * invz, (pzcut + dz) * invz
    tmp = -pv - copysign(sqrt(D), pv)
    t1, t2 = tmp / A, C / tmp
    tmin, tmax = max(tzmin, min(t1, t2)), min(tzmax, max(t1, t2))
    tmax - tmin <= halftol && return T(Inf)                           # touch or miss
    return tmin < halftol ? offset : tmin + offset
end

function distance_to_out(s::Ellipsoid{T}, p::Point3{T}, v::Vector3{T})::T where T
    halftol = tolerance(T)/2
    pz, vz = p[3] * s.sz, v[3] * s.sz
    pzcut = pz - s.zmidcut
    px, py = p[1] * s.sx, p[2] * s.sy
    vx, vy = v[1] * s.sx, v[2] * s.sy
    rr = px * px + py * py + pz * pz
    distZ = abs(pzcut) - s.zdimcut
    distR = s.q1 * rr - s.q2
    max(distZ, distR) > halftol && return T(-1)                       # outside
    (distZ >= -halftol && pzcut * vz > 0) && return zero(T)            # leaving through a cut
    pv = px * vx + py * vy + pz * vz
    (distR >= -halftol && pv > 0) && return zero(T)                    # leaving through the side
    A = vx * vx + vy * vy + vz * vz
    C = rr - s.r^2
    D = pv * pv - A * C
    D <= 4 * A * s.r^2 * eps(T) && return zero(T)                     # no intersection (calculation error)
    tzmax = vz == 0 ? floatmax(T) : (copysign(s.zdimcut, vz) - pzcut) / vz
    tmp = -pv - copysign(sqrt(D), pv)
    trmax = tmp < 0 ? C / tmp : tmp / A
    return min(tzmax, trmax)
end
