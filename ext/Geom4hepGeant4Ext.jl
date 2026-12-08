module Geom4hepGeant4Ext

# Conversion of a Geant4 geometry (Geant4.jl) into a Geom4hep one: see `from_geant4`.

using Geom4hep
using Geom4hep: NoShape, Units
using LinearAlgebra: I, det
using StaticArrays: SMatrix
import Geom4hep: from_geant4
using Geant4
using Geant4: CxxPtr, CxxRef, ConstCxxPtr, ConstCxxRef
import Geant4.SystemOfUnits as G4Units

#---Conversion state: the objects already converted, by the address of the C++ object--------------
struct Converter{T<:AbstractFloat}
    solids::Dict{Ptr{Cvoid},Any}
    materials::Dict{Ptr{Cvoid},Any}
    volumes::Dict{Ptr{Cvoid},Volume{T}}
    reflections::Dict{Ptr{Cvoid},Transformation3D{T}}   # volumes with a G4ReflectedSolid: see _reflection
    tessellate::Bool
    approximated::Dict{String,Int}           # solids approximated by Tessellated, by type
    unsupported::Dict{String,Int}            # solids replaced by NoShape, by type
end
Converter{T}(tessellate::Bool) where T = Converter{T}(Dict{Ptr{Cvoid},Any}(), Dict{Ptr{Cvoid},Any}(),
                                                     Dict{Ptr{Cvoid},Volume{T}}(), Dict{Ptr{Cvoid},Transformation3D{T}}(), tessellate,
                                                     Dict{String,Int}(), Dict{String,Int}())

_addr(p) = Ptr{Cvoid}(p.cpp_object)
_ptr(x::Union{CxxPtr,ConstCxxPtr}) = x
_ptr(x) = CxxPtr(x)                          # an object or a reference
_name(x) = String(GetName(x))
_vec(v::Union{CxxRef,ConstCxxRef}) = v[]        # a std::vector returned by reference (not iterable in Julia 1.10)
_vec(v) = v
_count!(d, k) = (d[k] = get(d, k, 0) + 1)
_doubles(p, n) = copy(unsafe_wrap(Array, Ptr{Float64}(p.cpp_object), n))   # a C++ array of doubles

#---Units: Geant4 (CLHEP, masses in MeV ns²/mm²) to Geom4hep (masses in mg)-----------------------
_density(d) = d / (G4Units.g / G4Units.cm3) * (Units.g / Units.cm3)
_molar_mass(a) = a / (G4Units.g / G4Units.mole) * (Units.g / Units.mole)
_pressure(p) = p / G4Units.pascal * Units.pascal

#---Transformations--------------------------------------------------------------------------------
# Matrix of a G4RotationMatrix (or HepGeom::Transform3D): element (i, j) is r_ij
_matrix(::Type{T}, r) where T = RotMatrix3{T}(xx(r), yx(r), zx(r), xy(r), yy(r), zy(r), xz(r), yz(r), zz(r))
_vector(::Type{T}, v) where T = Vector3{T}(x(v), y(v), z(v))

# Placement of a daughter: Geom4hep transforms from the mother to the daughter, p' = R (p - t), with
# R the frame rotation (the inverse of the rotation of the object) and t the translation
function _placement(::Type{T}, pv) where T
    r = GetRotation(pv)
    R = r == C_NULL ? one(RotMatrix3{T}) : _matrix(T, r[])
    Transformation3D{T}(R, _vector(T, GetTranslation(pv)))
end
# A displaced solid (the second solid of a boolean, or a solid moved by itself)
_displacement(::Type{T}, d) where T = Transformation3D{T}(_matrix(T, GetFrameRotation(d)), _vector(T, GetObjectTranslation(d)))
# HepGeom::Transform3D of a G4MultiUnion node: the direct transformation (rotation of the object)
_direct(::Type{T}, t) where T = Transformation3D{T}(_matrix(T, t)', Vector3{T}(dx(t), dy(t), dz(t)))

#---Materials--------------------------------------------------------------------------------------
function convert_isotope(c::Converter{T}, iso) where T
    get!(c.materials, _addr(iso)) do
        Isotope{T}(_name(iso[]), GetZ(iso[]), GetN(iso[]), _molar_mass(GetA(iso[])); m=Getm(iso[]))
    end
end

function convert_element(c::Converter{T}, el) where T
    get!(c.materials, _addr(el)) do
        e = el[]
        n = Int(GetNumberOfIsotopes(e))
        if n > 0
            abundances = _doubles(GetRelativeAbundanceVector(e), n)
            Element{T}(_name(e), String(GetSymbol(e)), [convert_isotope(c, GetIsotope(e, i)) for i in 0:n-1], abundances)
        else
            Element{T}(_name(e), String(GetSymbol(e)), GetZ(e), _molar_mass(GetA(e)))
        end
    end
end

const _states = (:undefined, :solid, :liquid, :gas)       # G4State

function convert_material(c::Converter{T}, mat) where T
    get!(c.materials, _addr(mat)) do
        m = mat[]
        kw = (state=_states[Int(GetState(m)) + 1], temperature=GetTemperature(m), pressure=_pressure(GetPressure(m)))
        density = _density(GetDensity(m))
        n = Int(GetNumberOfElements(m))
        if n == 0
            Material{T}(_name(m); density, kw...)
        else
            w = _doubles(GetFractionVector(m), n)
            fractions = [convert_element(c, GetElement(m, i)) => w[i+1] for i in 0:n-1]
            Material{T}(_name(m), density; fractions, I=GetMeanExcitationEnergy(GetIonisation(m)[]), kw...)
        end
    end
end

#---Solids-----------------------------------------------------------------------------------------
# The parameters of G4Polycone and G4Polyhedra (G4PolyconeHistorical and G4PolyhedraHistorical, plain
# C++ classes whose data members are not wrapped)
struct PolyconeHistorical
    start_angle::Float64
    opening_angle::Float64
    num_z_planes::Int32
    z_values::Ptr{Float64}
    rmin::Ptr{Float64}
    rmax::Ptr{Float64}
end
struct PolyhedraHistorical
    start_angle::Float64
    opening_angle::Float64
    num_side::Int32
    num_z_planes::Int32
    z_values::Ptr{Float64}
    rmin::Ptr{Float64}
    rmax::Ptr{Float64}
end
_load(::Type{H}, p) where H = p == C_NULL ? nothing : unsafe_load(Ptr{H}(p.cpp_object))
_array(p, n) = copy(unsafe_wrap(Array, p, n))

# (r, z) corners of a G4Polycone, G4GenericPolycone or G4Polyhedra (G4PolyconeSideRZ: two doubles)
function _corners(s)
    n = Int(GetNumRZCorner(s))
    rz = [unsafe_load(Ptr{NTuple{2,Float64}}(GetPolyCorner(s, i).cpp_object)) for i in 0:n-1]
    first.(rz), last.(rz)
end

# A solid of a concrete type
_as(::Type{S}, s) where S = CxxRef{S}(s)

"""
    convert_solid(c, solid; cache=true)

Geom4hep shape of a `G4VSolid` (a pointer). With `cache=false` the solid is converted again even if
it was before (the solids of parameterised volumes change from one copy to the next).
"""
function convert_solid(c::Converter{T}, solid; cache::Bool=true) where T
    cache || return _convert_solid(c, solid)
    key = _addr(solid)
    haskey(c.solids, key) && return c.solids[key]
    c.solids[key] = _convert_solid(c, solid)
end

function _convert_solid(c::Converter{T}, solid) where T
    type = String(GetEntityType(solid[]))
    if type == "G4Box"
        s = _as(G4Box, solid)
        Box{T}(GetXHalfLength(s), GetYHalfLength(s), GetZHalfLength(s))
    elseif type == "G4Tubs"
        s = _as(G4Tubs, solid)
        Tube{T}(GetInnerRadius(s), GetOuterRadius(s), GetZHalfLength(s), GetStartPhiAngle(s), GetDeltaPhiAngle(s))
    elseif type == "G4CutTubs"
        s = _as(G4CutTubs, solid)
        CutTube{T}(GetInnerRadius(s), GetOuterRadius(s), GetZHalfLength(s), GetStartPhiAngle(s), GetDeltaPhiAngle(s),
                   _vector(T, GetLowNorm(s)), _vector(T, GetHighNorm(s)))
    elseif type == "G4Cons"
        s = _as(G4Cons, solid)
        Cone{T}(GetInnerRadiusMinusZ(s), GetOuterRadiusMinusZ(s), GetInnerRadiusPlusZ(s), GetOuterRadiusPlusZ(s),
                GetZHalfLength(s), GetStartPhiAngle(s), GetDeltaPhiAngle(s))
    elseif type == "G4Sphere"
        s = _as(G4Sphere, solid)
        Sphere{T}(GetInnerRadius(s), GetOuterRadius(s), GetStartPhiAngle(s), GetDeltaPhiAngle(s),
                  GetStartThetaAngle(s), GetDeltaThetaAngle(s))
    elseif type == "G4Orb"
        Sphere{T}(0, GetRadius(_as(G4Orb, solid)))
    elseif type == "G4Torus"
        s = _as(G4Torus, solid)
        Torus{T}(GetRmin(s), GetRmax(s), GetRtor(s), GetSPhi(s), GetDPhi(s))
    elseif type == "G4Trd"
        s = _as(G4Trd, solid)
        Trd{T}(GetXHalfLength1(s), GetXHalfLength2(s), GetYHalfLength1(s), GetYHalfLength2(s), GetZHalfLength(s))
    elseif type == "G4Trap"
        s = _as(G4Trap, solid)
        Trap{T}(GetZHalfLength(s), GetTheta(s), GetPhi(s), GetYHalfLength1(s), GetXHalfLength1(s), GetXHalfLength2(s),
                GetAlpha1(s), GetYHalfLength2(s), GetXHalfLength3(s), GetXHalfLength4(s), GetAlpha2(s))
    elseif type == "G4Para"
        s = _as(G4Para, solid)
        Para{T}(GetXHalfLength(s), GetYHalfLength(s), GetZHalfLength(s), GetAlpha(s), GetTheta(s), GetPhi(s))
    elseif type == "G4Polycone"
        s = _as(G4Polycone, solid)
        h = _load(PolyconeHistorical, GetOriginalParameters(s))
        if h === nothing || h.num_z_planes < 2                # built from (r, z) corners
            rv, zv = _corners(s)
            GenericPolycone{T}(GetStartPhi(s), GetEndPhi(s) - GetStartPhi(s), rv, zv)
        else
            n = h.num_z_planes
            Polycone{T}(_array(h.rmin, n), _array(h.rmax, n), _array(h.z_values, n), h.start_angle, h.opening_angle)
        end
    elseif type == "G4GenericPolycone"
        s = _as(G4GenericPolycone, solid)
        rv, zv = _corners(s)
        GenericPolycone{T}(GetStartPhi(s), GetEndPhi(s) - GetStartPhi(s), rv, zv)
    elseif type == "G4Polyhedra"
        s = _as(G4Polyhedra, solid)
        h = _load(PolyhedraHistorical, GetOriginalParameters(s))
        if h === nothing || h.num_z_planes < 2                # built from (r, z) corners
            rv, zv = _corners(s)
            GenericPolyhedra{T}(GetStartPhi(s), GetEndPhi(s) - GetStartPhi(s), GetNumSide(s), rv, zv)
        else
            # the historical radii are the ones given divided by cos(Δϕ/2n) (as in G4GDMLWriteSolids)
            n, f = h.num_z_planes, cos(h.opening_angle / 2h.num_side)
            Polyhedra{T}(h.num_side, _array(h.rmin, n) .* f, _array(h.rmax, n) .* f, _array(h.z_values, n),
                         h.start_angle, h.opening_angle)
        end
    elseif type == "G4EllipticalTube"
        s = _as(G4EllipticalTube, solid)
        EllipticalTube{T}(GetDx(s), GetDy(s), GetDz(s))
    elseif type == "G4Ellipsoid"
        s = _as(G4Ellipsoid, solid)
        Ellipsoid{T}(GetDx(s), GetDy(s), GetDz(s), GetZBottomCut(s), GetZTopCut(s))
    elseif type == "G4EllipticalCone"
        s = _as(G4EllipticalCone, solid)
        EllipticalCone{T}(GetSemiAxisX(s), GetSemiAxisY(s), GetZMax(s), GetZTopCut(s))
    elseif type == "G4Paraboloid"
        s = _as(G4Paraboloid, solid)
        Paraboloid{T}(GetZHalfLength(s), GetRadiusMinusZ(s), GetRadiusPlusZ(s))
    elseif type == "G4Hype"
        s = _as(G4Hype, solid)
        Hype{T}(GetInnerRadius(s), GetOuterRadius(s), GetInnerStereo(s), GetOuterStereo(s), GetZHalfLength(s))
    elseif type == "G4Tet"
        vs = _vec(GetVertices(_as(G4Tet, solid)))
        Tet{T}((Point3{Float64}(x(v), y(v), z(v)) for v in vs)...)
    elseif type == "G4GenericTrap"
        s = _as(G4GenericTrap, solid)
        GenericTrap{T}(GetZHalfLength(s), [(x(v), y(v)) for v in _vec(GetVertices(s))])
    elseif type == "G4ExtrudedSolid"
        s = _as(G4ExtrudedSolid, solid)
        polygon = [(x(v), y(v)) for v in _vec(GetPolygon(s))]
        sections = [(fZ(zs), (x(fOffset(zs)), y(fOffset(zs))), fScale(zs)) for zs in _vec(GetZSections(s))]
        ExtrudedSolid{T}(polygon, sections)
    elseif type == "G4TessellatedSolid"                      # its facets are those of its polyhedron
        _mesh(T, solid)
    elseif type in ("G4UnionSolid", "G4SubtractionSolid", "G4IntersectionSolid")
        _boolean(c, solid, type)
    elseif type == "G4MultiUnion"
        s = _as(G4MultiUnion, solid)
        shapes, transformations = Any[], Transformation3D{T}[]
        for i in 0:Int(GetNumberOfSolids(s))-1
            shape = convert_solid(c, GetSolid(s, i))
            shape isa NoShape && continue
            push!(shapes, shape)
            push!(transformations, _direct(T, GetTransformation(s, i)))
        end
        isempty(shapes) ? NoShape{T}() : MultiUnion{T}(shapes, transformations)
    elseif type == "G4DisplacedSolid"                        # a moved solid: a MultiUnion of one
        s = _as(G4DisplacedSolid, solid)
        shape = convert_solid(c, GetConstituentMovedSolid(s))
        shape isa NoShape ? shape : MultiUnion{T}([shape], [_displacement(T, s)])
    elseif c.tessellate
        shape = _mesh(T, solid)
        _count!(shape isa NoShape ? c.unsupported : c.approximated, type)
        shape
    else
        _count!(c.unsupported, type)
        NoShape{T}()
    end
end

# Boolean solid: the second solid is a G4DisplacedSolid when it has a transformation
function _boolean(c::Converter{T}, solid, type) where T
    s = _as(G4BooleanSolid, solid)
    left = convert_solid(c, GetConstituentSolid(s, 0))
    second = GetConstituentSolid(s, 1)
    if String(GetEntityType(second[])) == "G4DisplacedSolid"
        d = _as(G4DisplacedSolid, second)
        right, transformation = convert_solid(c, GetConstituentMovedSolid(d)), _displacement(T, d)
    else
        right, transformation = convert_solid(c, second), one(Transformation3D{T})
    end
    # an operand not supported: keep the valid operand of a union or the first of a subtraction (as read_gdml)
    if left isa NoShape || right isa NoShape
        return !(left isa NoShape) && type != "G4IntersectionSolid" ? left :
               !(right isa NoShape) && type == "G4UnionSolid" ? MultiUnion{T}([right], [transformation]) : NoShape{T}()
    end
    type == "G4UnionSolid" ? BooleanUnion(left, right, transformation) :
    type == "G4SubtractionSolid" ? BooleanSubtraction(left, right, transformation) :
                                   BooleanIntersection(left, right, transformation)
end

# Tessellated shape from the polyhedron of a solid (as drawn by Geant4): exact for a
# G4TessellatedSolid, an approximation for the curved surfaces of the other solids
function _mesh(::Type{T}, solid) where T
    ph = GetPolyhedron(solid[])
    ph == C_NULL && return NoShape{T}()
    vertices = [(v = GetVertex(ph[], i); Point3{Float64}(v[1], v[2], v[3])) for i in 1:Int(GetNoVertices(ph[]))]
    nodes, n = Vector{Int32}(undef, 4), Ref{Int32}(0)
    facets = Vector{Int}[]
    for i in 1:Int(GetNoFacets(ph[]))
        GetFacet(ph[], i, n, nodes)
        push!(facets, Int.(nodes[1:n[]]))
    end
    Tessellated{T}(vertices, facets)
end

#---Reflections------------------------------------------------------------------------------------
# A reflected volume (made by G4ReflectionFactory, e.g. for a GDML physvol with a <scale> -1) has a
# G4ReflectedSolid: its constituent solid transformed by a reflection F (x_r = F x_o, with
# HepGeom::ReflectZ3D from the factory), and its daughters are placed in the reflected frame. It is
# converted exactly as a volume in the frame of the constituent solid (x_o), with the placements of
# its daughters composed with F, and its own placements composed with F⁻¹: the placements then have
# a reflection (a rotation matrix with determinant -1).
#
# G4ReflectedSolid is not wrapped by Geant4.jl: its members are read from the C++ object. As in
# G4DisplacedSolid, its first member is the pointer to the constituent solid (read with the accessor
# of G4DisplacedSolid), which is followed by the pointer to the HepGeom::Transform3D F (12 doubles,
# xx, xy, xz, dx, yx, ...). The transformation is checked by comparing Inside of the reflected and
# constituent solids at points of the extent of the constituent: when this fails, the solid is
# approximated (see `_convert_solid`).

# (constituent solid, frame transformation from the constituent frame to the reflected one) or nothing
function _reflection(c::Converter{T}, solid) where T
    cons = GetConstituentMovedSolid(CxxRef{G4DisplacedSolid}(solid))
    cons == C_NULL && return nothing
    base = Ptr{Ptr{Cvoid}}(solid.cpp_object)
    k = findfirst(i -> unsafe_load(base, i) == _addr(cons), 2:8)        # after the vtable pointer
    k === nothing && return nothing
    p = unsafe_load(base, (2:8)[k] + 1)                                    # the next member
    p == C_NULL && return nothing
    m = unsafe_load(Ptr{NTuple{12,Float64}}(p))
    F = SMatrix{3,3,Float64}(m[1], m[5], m[9], m[2], m[6], m[10], m[3], m[7], m[11])  # column-major
    d = Vector3{Float64}(m[4], m[8], m[12])
    (isapprox(F' * F, I; atol=1e-9) && isapprox(det(F), -1; atol=1e-9)) || return nothing
    # x_r = F x_o + d, i.e. x_r = F (x_o - t) with t = -F⁻¹ d
    frame = Transformation3D{T}(RotMatrix3{T}(F), Vector3{T}(-(F' * d)))
    shape = convert_solid(c, cons)
    _check_reflection(solid, cons, shape, F, d) || return nothing
    shape, frame
end

function _check_reflection(solid, cons, shape, F, d; n=200)
    lo, hi = extent(shape)
    lo, hi = lo - (hi - lo) / 10, hi + (hi - lo) / 10
    for _ in 1:n
        po = lo + rand(3) .* (hi - lo)
        pr = F * po + d
        Inside(solid[], G4ThreeVector(pr...)) == Inside(cons[], G4ThreeVector(po...)) || return false
    end
    true
end

#---Volumes----------------------------------------------------------------------------------------
"""
    convert_volume(c, lv)

Geom4hep volume of a `G4LogicalVolume` (a pointer), with its daughters, converted once.
"""
function convert_volume(c::Converter{T}, lv) where T
    key = _addr(lv)
    haskey(c.volumes, key) && return c.volumes[key]
    solid = GetSolid(lv[])
    refl = String(GetEntityType(solid[])) == "G4ReflectedSolid" ? _reflection(c, solid) : nothing
    shape = refl === nothing ? convert_solid(c, solid) : refl[1]
    vol = Volume{T}(_name(lv[]), shape, convert_material(c, GetMaterial(lv[])))
    c.volumes[key] = vol
    if refl === nothing
        _add_daughters!(c, vol, lv)
    else
        frame = refl[2]
        c.reflections[key] = inv(frame)
        reflected = _add_daughters!(c, Volume{T}(vol.label, shape, vol.material), lv)
        for d in reflected.daughters
            place_daughter!(vol, d.transformation * frame, d.volume)
        end
    end
    vol
end

# Placement of the volume converted from `lv` (in the frame of its constituent solid if reflected)
_frame(c::Converter{T}, lv, t::Transformation3D{T}) where T =
    haskey(c.reflections, _addr(lv)) ? c.reflections[_addr(lv)] * t : t

function _add_daughters!(c::Converter{T}, vol::Volume{T}, lv) where T
    for i in 0:Int(GetNoDaughters(lv[]))-1
        pv = GetDaughter(lv[], i)
        if IsParameterised(pv[])
            _add_parameterised!(c, vol, pv)
        elseif IsReplicated(pv[])
            _add_replicas!(c, vol, pv)
        else
            lv_d = GetLogicalVolume(pv[])
            daughter = convert_volume(c, lv_d)
            place_daughter!(vol, _frame(c, lv_d, _placement(T, pv[])), daughter)
        end
    end
    vol
end

function _replication(pv)
    axis, n, width, offset, consuming = Ref{EAxis}(kXAxis), Ref{Int32}(0), Ref{Float64}(0), Ref{Float64}(0), Ref{UInt8}(0)
    GetReplicationData(pv[], axis, n, width, offset, consuming)
    axis[], Int(n[]), width[], offset[]
end

# Replicas (as G4ReplicaNavigation::ComputeTransformation): slices along x, y or z, centred in the
# mother; sectors in phi, rotated by -(offset + width (i + 1/2)); or shells in rho (the daughter is a
# G4Tubs whose radii are given by the replication)
function _add_replicas!(c::Converter{T}, vol::Volume{T}, pv) where T
    axis, n, width, offset = _replication(pv)
    lv = GetLogicalVolume(pv[])
    if axis in (kXAxis, kYAxis, kZAxis)
        daughter = convert_volume(c, lv)
        u = axis == kXAxis ? Vector3{T}(1,0,0) : axis == kYAxis ? Vector3{T}(0,1,0) : Vector3{T}(0,0,1)
        for i in 0:n-1
            place_daughter!(vol, _frame(c, lv, Transformation3D{T}(one(RotMatrix3{T}), u * T(-width * (n - 1) / 2 + width * i))), daughter)
        end
    elseif axis == kPhi
        daughter = convert_volume(c, lv)
        for i in 0:n-1
            sϕ, cϕ = sincos(-(offset + width * (i + 0.5)))       # frame rotation: rotateZ(ϕ)
            place_daughter!(vol, _frame(c, lv, Transformation3D{T}(RotMatrix3{T}(cϕ, sϕ, 0, -sϕ, cϕ, 0, 0, 0, 1), Vector3{T}(0,0,0))), daughter)
        end
    elseif axis == kRho && String(GetEntityType(GetSolid(lv[])[])) == "G4Tubs"
        s = _as(G4Tubs, GetSolid(lv[]))
        material = convert_material(c, GetMaterial(lv[]))
        for i in 0:n-1
            shell = Volume{T}(_name(lv[]), Tube{T}(offset + width * i, offset + width * (i + 1), GetZHalfLength(s),
                                                   GetStartPhiAngle(s), GetDeltaPhiAngle(s)), material)
            place_daughter!(vol, one(Transformation3D{T}), _add_daughters!(c, shell, lv))
        end
    else
        @warn "Geant4: replicas of $(_name(pv[])) along $axis are not supported; ignored"
    end
end

# The parameterisation computes the dimensions of the solid of a copy (G4VSolid::ComputeDimensions)
const _parameterised_solids = (G4Box, G4Tubs, G4Trd, G4Trap, G4Cons, G4Sphere, G4Orb, G4Ellipsoid, G4Torus,
                               G4Para, G4Polycone, G4Polyhedra, G4Hype)

function _compute_dimensions(param, solid, icopy, pv)
    type = String(GetEntityType(solid[]))
    for S in _parameterised_solids
        if type == string(nameof(S))
            ComputeDimensions(param[], _as(S, solid), icopy, pv)
            return
        end
    end
end

# Parameterised volumes: each copy has its transformation, and maybe its solid and material; the
# copies with the same shape and material share the volume
function _add_parameterised!(c::Converter{T}, vol::Volume{T}, pv) where T
    param = GetParameterisation(pv[])
    lv = GetLogicalVolume(pv[])
    _, n, _, _ = _replication(pv)
    copies = Dict{Tuple{Any,Any},Volume{T}}()
    for i in 0:n-1
        ComputeTransformation(param[], i, pv)
        solid = ComputeSolid(param[], i, pv)
        _compute_dimensions(param, solid, i, pv)
        shape = convert_solid(c, solid; cache=false)
        material = convert_material(c, ComputeMaterial(param[], i, pv))
        daughter = get!(copies, (shape, material)) do
            _add_daughters!(c, Volume{T}(_name(lv[]), shape, material), lv)
        end
        place_daughter!(vol, _placement(T, pv[]), daughter)
    end
end

#---Entry points-----------------------------------------------------------------------------------
function from_geant4(lv::Union{CxxPtr{<:G4LogicalVolume},ConstCxxPtr{<:G4LogicalVolume}}, ::Type{T}=Float64;
                     tessellate::Bool=true) where T<:AbstractFloat
    lv == C_NULL && throw(ArgumentError("from_geant4: null logical volume"))
    c = Converter{T}(tessellate)
    vol = convert_volume(c, CxxPtr{G4LogicalVolume}(lv.cpp_object))
    isempty(c.approximated) || @warn "Geant4: solids not supported, approximated by Tessellated" c.approximated
    isempty(c.unsupported) || @warn "Geant4: solids not supported, replaced by NoShape" c.unsupported
    vol
end
from_geant4(lv::Union{G4LogicalVolume,CxxRef{<:G4LogicalVolume},ConstCxxRef{<:G4LogicalVolume}}, ::Type{T}=Float64; kw...) where T<:AbstractFloat =
    from_geant4(_ptr(lv), T; kw...)

function from_geant4(pv::Union{CxxPtr{<:G4VPhysicalVolume},ConstCxxPtr{<:G4VPhysicalVolume}}, ::Type{T}=Float64; kw...) where T<:AbstractFloat
    pv == C_NULL && throw(ArgumentError("from_geant4: null physical volume"))
    from_geant4(GetLogicalVolume(pv[]), T; kw...)
end
from_geant4(pv::Union{G4VPhysicalVolume,CxxRef{<:G4VPhysicalVolume},ConstCxxRef{<:G4VPhysicalVolume}}, ::Type{T}=Float64; kw...) where T<:AbstractFloat =
    from_geant4(_ptr(pv), T; kw...)

function from_geant4(name::AbstractString, ::Type{T}=Float64; kw...) where T<:AbstractFloat
    lv = GetVolume(G4LogicalVolumeStore!GetInstance(), String(name), false)
    lv == C_NULL && throw(ArgumentError("from_geant4: no logical volume named \"$name\""))
    from_geant4(lv, T; kw...)
end

end # module
