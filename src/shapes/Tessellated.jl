#---Tessellated (closed surface of planar triangular facets)-----------------------------------------
"Triangular facet of a [`Tessellated`](@ref) shape: vertices `a`, `b`, `c` and the outward unit normal `n`."
struct TessFacet{T<:AbstractFloat}
    a::Point3{T}
    b::Point3{T}
    c::Point3{T}
    n::Vector3{T}
end

"""
    Tessellated{T}(vertices, faces)

Solid bounded by a closed surface of planar facets (as G4TessellatedSolid). `vertices` are points
(anything with 3 coordinates) and `faces` are triangles or quadrilaterals (planar), given by the
indices of their vertices. The faces are oriented outwards when the shape is built, whatever the
order of their vertices, and the faces with no area are dropped. The surface can be non-convex.

It is also the shape built by [`ExtrudedSolid`](@ref), [`GenericTrap`](@ref) and [`Tet`](@ref).
"""
struct Tessellated{T<:AbstractFloat, V<:AbstractVector{TessFacet{T}}} <: AbstractShape{T}
    facets::V
    lo::Point3{T}     # extent
    hi::Point3{T}
end

#---Constructors------------------------------------------------------------------------------------
function Tessellated{T}(vertices::AbstractVector, faces::AbstractVector) where T<:AbstractFloat
    pts = [Point3{Float64}(v[1], v[2], v[3]) for v in vertices]
    isempty(pts) && throw(ArgumentError("Tessellated: no vertices"))
    lo = reduce((a, b) -> min.(a, b), pts)
    hi = reduce((a, b) -> max.(a, b), pts)
    size = maximum(hi - lo)
    # the vertices at the same position are the same vertex (to find the neighbours of the facets)
    first = Dict{Point3{Float64},Int}()
    canon = [get!(first, p, i) for (i, p) in enumerate(pts)]
    tris = NTuple{3,Int}[]
    for f in faces
        idx = Tuple(canon[Int(i)] for i in f)
        length(idx) == 3 ? push!(tris, idx) :
        length(idx) == 4 ? push!(tris, (idx[1], idx[2], idx[3]), (idx[1], idx[3], idx[4])) :
        throw(ArgumentError("Tessellated: faces must be triangles or quadrilaterals"))
    end
    # drop the triangles with no area (e.g. at the collapsed vertices of a generic trapezoid)
    area2(t) = norm((pts[t[2]] - pts[t[1]]) × (pts[t[3]] - pts[t[1]]))
    filter!(t -> area2(t) > 1e-12 * size^2, tris)
    isempty(tris) && throw(ArgumentError("Tessellated: the faces have no area"))
    tris = _orient_outwards(tris, pts)
    vol = sum(t -> pts[t[1]] ⋅ (pts[t[2]] × pts[t[3]]), tris) / 6
    vol > 1e-9 * size^3 || throw(ArgumentError("Tessellated: the faces do not enclose a volume"))
    facets = map(tris) do t
        a, b, c = pts[t[1]], pts[t[2]], pts[t[3]]
        TessFacet{T}(a, b, c, normalize((b - a) × (c - a)))
    end
    Tessellated{T,Vector{TessFacet{T}}}(facets, lo, hi)
end

#---Shapes of Geant4 built as Tessellated shapes----------------------------------------------------
#   Their names are types (as the other shapes) whose constructors return the Tessellated shape.
"""
    ExtrudedSolid{T}(polygon, sections)
    ExtrudedSolid{T}(polygon, z, off1=(0, 0), scale1=1, off2=(0, 0), scale2=1)

Extruded solid (as G4ExtrudedSolid): the polygon `polygon` (a vector of (x, y) vertices, convex or
not, in any order), placed at the z planes of `sections`, a vector of `(z, (x0, y0), scale)` with
non-decreasing `z`: the vertices of a section are `(x0, y0) .+ scale .* (x, y)`. The second form has
two sections, at `-z` and `z` (half length), with the offsets and scales of G4ExtrudedSolid.

The constructor returns a [`Tessellated`](@ref) shape, exact (the faces are planar).
"""
struct ExtrudedSolid{T<:AbstractFloat} end

function ExtrudedSolid{T}(polygon::AbstractVector, sections::AbstractVector) where T<:AbstractFloat
    poly = [(Float64(v[1]), Float64(v[2])) for v in polygon]
    n = length(poly)
    n >= 3 || throw(ArgumentError("ExtrudedSolid: the polygon must have at least 3 vertices"))
    length(sections) >= 2 || throw(ArgumentError("ExtrudedSolid: at least 2 sections are needed"))
    zs = [Float64(s[1]) for s in sections]
    issorted(zs) || throw(ArgumentError("ExtrudedSolid: the z of the sections must not decrease"))
    # counterclockwise polygon, so that the side faces below are oriented outwards
    area = sum(poly[i][1] * poly[mod1(i + 1, n)][2] - poly[mod1(i + 1, n)][1] * poly[i][2] for i in 1:n) / 2
    area < 0 && reverse!(poly)
    vertices = Point3{Float64}[]
    for (z, off, scale) in sections
        for (x, y) in poly
            push!(vertices, Point3{Float64}(off[1] + scale * x, off[2] + scale * y, z))
        end
    end
    idx(s, j) = (s - 1) * n + mod1(j, n)
    faces = NTuple{3,Int}[]
    for s in 1:length(sections)-1, j in 1:n              # side faces (planar quads)
        a, b, c, d = idx(s, j), idx(s, j + 1), idx(s + 1, j + 1), idx(s + 1, j)
        push!(faces, (a, b, c), (a, c, d))
    end
    ns = length(sections)
    for t in _triangulate_polygon(poly)                  # caps: the bottom one seen from -z
        push!(faces, (idx(1, t[1]), idx(1, t[3]), idx(1, t[2])), (idx(ns, t[1]), idx(ns, t[2]), idx(ns, t[3])))
    end
    Tessellated{T}(vertices, faces)
end
ExtrudedSolid{T}(polygon::AbstractVector, z::Real, off1=(0, 0), scale1::Real=1, off2=(0, 0), scale2::Real=1) where T<:AbstractFloat =
    ExtrudedSolid{T}(polygon, [(-z, off1, scale1), (z, off2, scale2)])

"""
    GenericTrap{T}(z, vertices; nslices=0)

Generic trapezoid (as G4GenericTrap): the solid between the quadrilaterals at `-z` and `z` (half
length) given by the 8 (x, y) `vertices`, the 4 at `-z` followed by the 4 at `z`, in the same order
(clockwise or anticlockwise). Vertices can coincide (e.g. a triangle or a segment at one end). The
side faces are planar or twisted (bilinear surfaces). The twisted faces are approximated by
`nslices` slices along z, each made of 4 triangles around the centre of the slice: the volume is
exact, and the surface deviates from the exact one by less than `twist / (16 nslices)`, where
`twist` is the difference of the vectors of the edges of the face at `-z` and `z`. By default,
enough slices for a deviation below 1e-3 of the size of the solid (at most 64).

The constructor returns a [`Tessellated`](@ref) shape.
"""
struct GenericTrap{T<:AbstractFloat} end

function GenericTrap{T}(z::Real, vertices::AbstractVector; nslices::Integer=0) where T<:AbstractFloat
    length(vertices) == 8 || throw(ArgumentError("GenericTrap: 8 vertices are needed"))
    z > 0 || throw(ArgumentError("GenericTrap: the half length must be positive"))
    v = [(Float64(p[1]), Float64(p[2])) for p in vertices]
    bot, top = v[1:4], v[5:8]
    # twist of the side faces: difference of the vectors of their edges at -z and z
    twist = maximum(1:4) do k
        k1 = mod1(k + 1, 4)
        hypot((bot[k1][1] - bot[k][1]) - (top[k1][1] - top[k][1]), (bot[k1][2] - bot[k][2]) - (top[k1][2] - top[k][2]))
    end
    planar = all(1:4) do k
        k1 = mod1(k + 1, 4)
        e1 = (bot[k1][1] - bot[k][1], bot[k1][2] - bot[k][2])
        e2 = (top[k1][1] - top[k][1], top[k1][2] - top[k][2])
        abs(e1[1] * e2[2] - e1[2] * e2[1]) <= 1e-12 * max(1.0, hypot(e1...) * hypot(e2...))
    end
    size = max(2z, maximum(p -> max(abs(p[1]), abs(p[2])), v))
    # the triangles of a twisted face deviate from it by less than twist / (16 nslices) (measured)
    ns = nslices > 0 ? Int(nslices) : planar ? 1 : clamp(ceil(Int, twist / (16e-3 * size)), 1, 64)
    vertices3 = Point3{Float64}[]
    for s in 0:ns
        f = s / ns
        for k in 1:4
            push!(vertices3, Point3{Float64}((1 - f) * bot[k][1] + f * top[k][1], (1 - f) * bot[k][2] + f * top[k][2], -z + 2z * f))
        end
    end
    idx(s, k) = s * 4 + mod1(k, 4)
    faces = NTuple{3,Int}[]
    for s in 0:ns-1, k in 1:4
        a, b, c, d = idx(s, k), idx(s, k + 1), idx(s + 1, k + 1), idx(s + 1, k)
        P = vertices3
        if abs(((P[b] - P[a]) × (P[d] - P[a])) ⋅ (P[c] - P[a])) <= 1e-12 * size^3
            push!(faces, (a, b, c), (a, c, d))             # planar quad
        else
            # twisted: 4 triangles around the centre of the bilinear patch (on the surface), so
            # that the deviations of the triangles from the surface do not all have the same sign
            push!(P, (P[a] + P[b] + P[c] + P[d]) / 4)
            m = length(P)
            push!(faces, (a, b, m), (b, c, m), (c, d, m), (d, a, m))
        end
    end
    for (s, quad) in ((0, bot), (ns, top))            # caps (dropped if degenerate)
        for t in _triangulate_polygon(quad)
            push!(faces, (idx(s, t[1]), idx(s, t[2]), idx(s, t[3])))
        end
    end
    Tessellated{T}(vertices3, faces)
end

"""
    Tet{T}(a, b, c, d)

Tetrahedron (as G4Tet) with the vertices `a`, `b`, `c` and `d` (anything with 3 coordinates), in any
order. The constructor returns a [`Tessellated`](@ref) shape.
"""
struct Tet{T<:AbstractFloat} end

Tet{T}(a, b, c, d) where T<:AbstractFloat = Tessellated{T}([a, b, c, d], [(1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)])

# Orient the triangles consistently (the triangles sharing an edge go through it in opposite
# directions), by propagation from a triangle to its neighbours, and then each connected part
# outwards (positive volume, from the divergence theorem)
function _orient_outwards(tris::Vector{NTuple{3,Int}}, pts)
    edges = Dict{Tuple{Int,Int},Vector{Int}}()
    for (i, t) in enumerate(tris), k in 1:3
        a, b = t[k], t[mod1(k + 1, 3)]
        push!(get!(edges, minmax(a, b), Int[]), i)
    end
    flip = falses(length(tris))
    seen = falses(length(tris))
    oriented(i) = flip[i] ? (tris[i][1], tris[i][3], tris[i][2]) : tris[i]
    has_edge(t, a, b) = any(k -> t[k] == a && t[mod1(k + 1, 3)] == b, 1:3)
    for start in eachindex(tris)
        seen[start] && continue
        part = [start]
        seen[start] = true
        queue = [start]
        while !isempty(queue)
            i = popfirst!(queue)
            t = oriented(i)
            for k in 1:3
                a, b = t[k], t[mod1(k + 1, 3)]
                for j in edges[minmax(a, b)]
                    seen[j] && continue
                    # the neighbour must go through the edge from b to a
                    flip[j] = has_edge(tris[j], a, b)
                    seen[j] = true
                    push!(part, j)
                    push!(queue, j)
                end
            end
        end
        vol = sum(i -> (t = oriented(i); pts[t[1]] ⋅ (pts[t[2]] × pts[t[3]])), part)
        if vol < 0
            foreach(i -> flip[i] = !flip[i], part)
        end
    end
    [oriented(i) for i in eachindex(tris)]
end

# Triangles of a simple polygon (vertices (x, y), any orientation, collinear or repeated vertices
# allowed), as triples of indices
function _triangulate_polygon(poly::AbstractVector)
    keep = [i for i in eachindex(poly) if poly[i] != poly[mod1(i + 1, length(poly))]]
    length(keep) < 3 && return NTuple{3,Int}[]
    pts = [GeometryBasics.Point{2,Float64}(poly[i]...) for i in keep]
    [(keep[convert(Int, t[1])], keep[convert(Int, t[2])], keep[convert(Int, t[3])]) for t in GeometryBasics.earcut_triangulate([pts])]
end

#---Printing and meshing----------------------------------------------------------------------------
Base.show(io::IO, t::Tessellated{T}) where T = print(io, "Tessellated{$T}(facets=", length(t.facets), ")")

# Vertices (shared by the facets) and triangles
function _tess_mesh(t::Tessellated{T}) where T
    index = Dict{Point3{T},Int}()
    pts = Point3{T}[]
    vid(p) = get!(() -> (push!(pts, p); length(pts)), index, p)
    tris = [TriangleFace{Int}(vid(f.a), vid(f.b), vid(f.c)) for f in t.facets]
    pts, tris
end
GeometryBasics.coordinates(t::Tessellated{T}, facets=0) where T = _tess_mesh(t)[1]
GeometryBasics.faces(t::Tessellated{T}, facets=0) where T = _tess_mesh(t)[2]

#---Basic functions---------------------------------------------------------------------------------
capacity(t::Tessellated{T}) where T = sum(f -> f.a ⋅ (f.b × f.c), t.facets) / 6
surface(t::Tessellated{T}) where T = sum(f -> norm((f.b - f.a) × (f.c - f.a)), t.facets) / 2
extent(t::Tessellated{T}) where T = (t.lo, t.hi)

# Squared distance from the point `p` to the facet `f` (closest point on a triangle, from
# "Real-Time Collision Detection", C. Ericson)
@inline function _distance2(f::TessFacet{T}, p::Point3{T}) where T
    a, b, c = f.a, f.b, f.c
    ab, ac, ap = b - a, c - a, p - a
    d1, d2 = ab ⋅ ap, ac ⋅ ap
    (d1 <= 0 && d2 <= 0) && return ap ⋅ ap                                  # vertex a
    bp = p - b
    d3, d4 = ab ⋅ bp, ac ⋅ bp
    (d3 >= 0 && d4 <= d3) && return bp ⋅ bp                                 # vertex b
    vc = d1 * d4 - d3 * d2
    if vc <= 0 && d1 >= 0 && d3 <= 0                                        # edge ab
        q = ap - (d1 / (d1 - d3)) * ab
        return q ⋅ q
    end
    cp = p - c
    d5, d6 = ab ⋅ cp, ac ⋅ cp
    (d6 >= 0 && d5 <= d6) && return cp ⋅ cp                                 # vertex c
    vb = d5 * d2 - d1 * d6
    if vb <= 0 && d2 >= 0 && d6 <= 0                                        # edge ac
        q = ap - (d2 / (d2 - d6)) * ac
        return q ⋅ q
    end
    va = d3 * d6 - d5 * d4
    if va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0                          # edge bc
        q = bp - ((d4 - d3) / ((d4 - d3) + (d5 - d6))) * (c - b)
        return q ⋅ q
    end
    s = f.n ⋅ ap                                                            # interior
    return s * s
end

# Solid angle of the facet seen from `p` (A. Van Oosterom and J. Strackee): the sum over a closed
# surface is ±4π inside and 0 outside (generalized winding number)
@inline function _solid_angle(f::TessFacet{T}, p::Point3{T}) where T
    a, b, c = f.a - p, f.b - p, f.c - p
    la, lb, lc = norm(a), norm(b), norm(c)
    num = a ⋅ (b × c)
    den = la * lb * lc + (a ⋅ b) * lc + (a ⋅ c) * lb + (b ⋅ c) * la
    2 * atan(num, den)
end

# Distance along the ray (p, d) to the plane of the facet, if the ray crosses the facet (Möller-Trumbore
# test, with a small tolerance on the edges so that a ray through an edge is seen by the two facets),
# else Inf
@inline function _ray_facet(f::TessFacet{T}, p::Point3{T}, d::Vector3{T}) where T
    e1, e2 = f.b - f.a, f.c - f.a
    h = d × e2
    det = e1 ⋅ h
    det == 0 && return T(Inf)
    inv = 1 / det
    s = p - f.a
    u = (s ⋅ h) * inv
    q = s × e1
    v = (d ⋅ q) * inv
    ε = 16 * eps(T)
    ((u < -ε) | (v < -ε) | (u + v > 1 + ε)) && return T(Inf)
    # distance to the plane of the facet: more precise than (e2 ⋅ q) / det in single precision
    return (f.n ⋅ (f.a - p)) / (f.n ⋅ d)
end

# Distance to the surface and winding (sum of the solid angles), in one pass over the facets
@inline function _distance_winding(t::Tessellated{T}, p::Point3{T}) where T
    d2 = T(Inf)
    ω = zero(T)
    for f in t.facets
        d2 = min(d2, _distance2(f, p))
        ω += _solid_angle(f, p)
    end
    sqrt(d2), abs(ω) > T(2π)
end

@inline _outside_extent(t::Tessellated{T}, p::Point3{T}, tol) where T = any(p .< t.lo .- tol) | any(p .> t.hi .+ tol)

function inside(t::Tessellated{T}, p::Point3{T})::Int64 where T
    _outside_extent(t, p, tolerance(T)) && return kOutside
    dist, isin = _distance_winding(t, p)
    dist <= tolerance(T)/2 ? kSurface : isin ? kInside : kOutside
end

function normal(t::Tessellated{T}, p::Point3{T}) where T
    n = zero(Vector3{T})
    for f in t.facets
        _distance2(f, p) <= tolerance(T)^2 && (n += f.n)
    end
    iszero(n) ? n : normalize(n)
end

function safety_to_in(t::Tessellated{T}, p::Point3{T}) where T
    dist, isin = _distance_winding(t, p)
    isin ? -dist : dist
end

function safety_to_out(t::Tessellated{T}, p::Point3{T}) where T
    dist, isin = _distance_winding(t, p)
    isin ? dist : -dist
end

# Nearest crossing of the surface along the ray, entering (the ray against the normal of the facet)
# and leaving. The crossings within the tolerance behind the point are kept for the given kind and
# discarded for the other one (the point on the surface leaving it does not cross it again).
@inline function _crossings(t::Tessellated{T}, p::Point3{T}, d::Vector3{T}, entering::Bool) where T
    tin, tout = T(Inf), T(Inf)
    for f in t.facets
        dn = d ⋅ f.n
        dn == 0 && continue
        s = _ray_facet(f, p, d)
        if dn < 0
            s >= (entering ? -tolerance(T)/2 : tolerance(T)/2) && (tin = min(tin, s))
        else
            s >= (entering ? tolerance(T)/2 : -tolerance(T)/2) && (tout = min(tout, s))
        end
    end
    tin, tout
end

function distance_to_in(t::Tessellated{T}, p::Point3{T}, d::Vector3{T})::T where T
    tin, tout = _crossings(t, p, d, true)
    tout < tin && return T(-1)            # the ray leaves the solid first: the point is inside
    tin == T(Inf) ? tin : max(tin, zero(T))
end

function distance_to_out(t::Tessellated{T}, p::Point3{T}, d::Vector3{T})::T where T
    tin, tout = _crossings(t, p, d, false)
    (tin < tout || tout == T(Inf)) && return T(-1)    # the ray enters the solid first: outside
    max(tout, zero(T))
end
