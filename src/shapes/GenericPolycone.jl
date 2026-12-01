#---Polycones and polyhedra given by the corners of their (r, z) profile------------------------------
#   The profile is cut in slabs at the z of its corners. When each slab has a single interval of r
#   (no two separate pieces at the same z), the solid is a Polycone or a Polyhedra with z planes at
#   the boundaries of the slabs (with steps where the radii change at the same z).

# z planes (z, rmin, rmax) of the closed (r, z) polygon given by the vectors `r` and `z`
function _zplanes_of_profile(r::AbstractVector, z::AbstractVector, what::AbstractString)
    length(r) == length(z) || throw(ArgumentError("$what: vectors r and z have different sizes"))
    pts = Tuple{Float64,Float64}[]
    for (ri, zi) in zip(r, z)
        p = (Float64(ri), Float64(zi))
        (isempty(pts) || pts[end] != p) && push!(pts, p)
    end
    length(pts) > 1 && pts[end] == pts[1] && pop!(pts)
    length(pts) >= 3 || throw(ArgumentError("$what: at least 3 distinct (r, z) corners are needed"))
    all(p -> p[1] >= 0, pts) || throw(ArgumentError("$what: the radii must not be negative"))
    n = length(pts)
    edges = [(pts[i], pts[mod1(i + 1, n)]) for i in 1:n]
    zs = sort(unique(p[2] for p in pts))
    length(zs) >= 2 || throw(ArgumentError("$what: the profile has no extent in z"))
    redge(e, zz) = e[1][1] + (zz - e[1][2]) * (e[2][1] - e[1][1]) / (e[2][2] - e[1][2])
    planes = NTuple{3,Float64}[]
    for k in 1:length(zs)-1
        z1, z2 = zs[k], zs[k+1]
        # the edges crossing the slab (not horizontal)
        crossing = [e for e in edges if min(e[1][2], e[2][2]) <= z1 && max(e[1][2], e[2][2]) >= z2]
        length(crossing) == 2 || throw(ArgumentError("$what: the profile has $(length(crossing) ÷ 2) separate pieces between z = $z1 and z = $z2 (not supported)"))
        a, b = crossing
        zm = (z1 + z2) / 2
        redge(a, zm) > redge(b, zm) && ((a, b) = (b, a))       # a: inner edge, b: outer edge
        for zz in (z1, z2)
            plane = (zz, redge(a, zz), redge(b, zz))
            (isempty(planes) || planes[end] != plane) && push!(planes, plane)
        end
    end
    [p[1] for p in planes], [p[2] for p in planes], [p[3] for p in planes]
end

"""
    GenericPolycone{T}(ϕ₀, Δϕ, r, z)

Polycone given by the corners `(r[i], z[i])` of its profile (as G4GenericPolycone, or G4Polycone
with (r, z) corners): the closed polygon of the corners, in any order, is rotated around the z axis
from `ϕ₀` to `ϕ₀ + Δϕ`. The constructor returns the equivalent [`Polycone`](@ref). The profile
must have a single interval of r at each z (not, e.g., a profile in the shape of a C).
"""
struct GenericPolycone{T<:AbstractFloat} end

function GenericPolycone{T}(ϕ₀, Δϕ, r::AbstractVector, z::AbstractVector) where T<:AbstractFloat
    zp, rmin, rmax = _zplanes_of_profile(r, z, "GenericPolycone")
    Polycone{T}(rmin, rmax, zp, ϕ₀, Δϕ)
end

"""
    GenericPolyhedra{T}(ϕ₀, Δϕ, nsides, r, z)

Polyhedra given by the corners `(r[i], z[i])` of its profile (as G4Polyhedra with (r, z) corners,
GDML `genericPolyhedra`): `r` is the distance from the z axis to the corners of the polygonal
sections (not to their sides). The constructor returns the equivalent [`Polyhedra`](@ref). The
profile must have a single interval of r at each z.
"""
struct GenericPolyhedra{T<:AbstractFloat} end

function GenericPolyhedra{T}(ϕ₀, Δϕ, nsides::Integer, r::AbstractVector, z::AbstractVector) where T<:AbstractFloat
    zp, rmin, rmax = _zplanes_of_profile(r, z, "GenericPolyhedra")
    Δϕ = min(Δϕ, 2π)
    c = cos(Δϕ / (2nsides))                  # corner radius -> distance to the sides
    Polyhedra{T}(nsides, rmin .* c, rmax .* c, zp, ϕ₀, Δϕ)
end
