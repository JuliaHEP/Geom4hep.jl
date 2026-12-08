using LightXML, Printf
const name = LightXML.name

#--- Unit lookup used when reading GDML (avoids eval of attribute strings)
using .Units: mm, cm, m, km, um, nm, rad, radian, mrad, deg, degree
const _length_units = Dict{String,Float64}("mm" => mm, "cm" => cm, "m" => m, "km" => km,
                                           "um" => um, "micrometer" => um, "nm" => nm)
const _angle_units  = Dict{String,Float64}("rad" => rad, "radian" => radian, "mrad" => mrad,
                                           "deg" => deg, "degree" => degree)

function _parse_unit(table::Dict{String,Float64}, unit::AbstractString)
    haskey(table, unit) || throw(ArgumentError("Unknown or unsupported unit \"$unit\""))
    table[unit]
end

"""
    _unit(attrs, key, default)

Unit factor for the GDML attribute `key` (e.g. "lunit", "aunit", "unit"). Missing attributes take
the GDML defaults (mm for lengths, rad for angles).
"""
function _unit(attrs::AbstractDict, key::AbstractString, default::AbstractString)
    u = get(attrs, key, default)
    haskey(_length_units, u) && return _length_units[u]
    _parse_unit(_angle_units, u)
end
_lunit(attrs) = _unit(attrs, "lunit", "mm")
_aunit(attrs) = _unit(attrs, "aunit", "rad")

# Units of the quantities of the materials (densities, molar masses, energies, temperatures, pressures)
using .Units: g, mg, kg, mole, cm3, m3, eV, keV, MeV, GeV, kelvin, pascal, bar, atmosphere
const _material_units = Dict{String,Float64}(
    "g/cm3" => g/cm3, "mg/cm3" => mg/cm3, "kg/m3" => kg/m3, "g/cm^3" => g/cm3, "kg/m^3" => kg/m3,
    "g/mole" => g/mole, "g/mol" => g/mole, "kg/mole" => kg/mole, "mg/mole" => mg/mole,
    "eV" => eV, "keV" => keV, "MeV" => MeV, "GeV" => GeV,
    "K" => kelvin, "kelvin" => kelvin,
    "pascal" => pascal, "hep_pascal" => pascal, "Pa" => pascal, "bar" => bar, "atmosphere" => atmosphere, "atm" => atmosphere)

# Value of a quantity of a material: an element <X value= unit=/> (with the default unit of the
# GDML schema), or a reference <Xref ref=/> to a <quantity> of the <define> section
function _material_quantity(dicts, e::XMLElement, default::AbstractString)
    attrs = attributes_dict(e)
    if haskey(attrs, "ref")
        haskey(dicts.quantities, attrs["ref"]) || throw(ArgumentError("GDML: quantity $(attrs["ref"]) is not defined"))
        return dicts.quantities[attrs["ref"]]
    end
    _num(dicts, Float64, attrs["value"]) * _parse_unit(_material_units, get(attrs, "unit", default))
end

#--- Evaluation of the GDML expressions (as G4GDMLEvaluator): numbers, the names defined in <define>
#    (constants, variables, quantities and expressions), the units, pi and e, the arithmetic
#    operators and the functions of the CLHEP evaluator. Plain numbers take a fast path, parsed
#    directly in the floating point type of the geometry.
const _gdml_names = let d = Dict{Symbol,Float64}(:pi => π, :e => ℯ, :twopi => 2π, :halfpi => π/2, :pi2 => π^2)
    for n in names(Units)
        v = getfield(Units, n)
        v isa Real && (d[n] = Float64(v))
    end
    d
end
const _gdml_functions = Dict{Symbol,Function}(
    :+ => +, :- => -, :* => *, :/ => /, :^ => ^, :pow => ^,
    :sin => sin, :cos => cos, :tan => tan, :asin => asin, :acos => acos, :atan => atan, :atan2 => atan,
    :sinh => sinh, :cosh => cosh, :tanh => tanh, :sqrt => sqrt, :exp => exp, :log => log,
    :log10 => log10, :abs => abs, :fabs => abs, :min => min, :max => max)

function _gdml_eval(names::AbstractDict{String,Float64}, str::AbstractString)
    ex = try
        # "**" is the power operator of CLHEP, and "1." is "1.0" ("1.*pi" is not valid Julia)
        Meta.parse(replace(strip(str), "**" => "^", r"(\d)\.(?!\d)" => s"\1.0"); raise=true)
    catch
        throw(ArgumentError("GDML: cannot evaluate the expression \"$str\""))
    end
    _gdml_eval(names, ex, str)
end
_gdml_eval(names, x::Real, str) = Float64(x)
function _gdml_eval(names, x::Symbol, str)
    k = String(x)
    haskey(names, k) && return names[k]
    haskey(_gdml_names, x) && return _gdml_names[x]
    throw(ArgumentError("GDML: \"$k\" in the expression \"$str\" is not defined"))
end
function _gdml_eval(names, x::Expr, str)
    if x.head == :call && x.args[1] isa Symbol && haskey(_gdml_functions, x.args[1])
        return Float64(_gdml_functions[x.args[1]]((_gdml_eval(names, a, str) for a in x.args[2:end])...))
    end
    throw(ArgumentError("GDML: cannot evaluate the expression \"$str\""))
end
_gdml_eval(names, x, str) = throw(ArgumentError("GDML: cannot evaluate the expression \"$str\""))

"""
    _num(dicts, T, str)

Value of a numeric GDML attribute: a number, or an expression with the names defined in <define>.
"""
function _num(dicts, ::Type{T}, str::AbstractString) where T
    v = tryparse(T, str)
    v === nothing ? T(_gdml_eval(dicts.constants, str)) : v
end
# Value of the attribute `key`, or `default` when it is missing (0, as in G4GDMLReadSolids)
function _num(dicts, ::Type{T}, attrs::AbstractDict, key::AbstractString, default=0) where T
    str = get(attrs, key, nothing)
    str === nothing ? T(default) : _num(dicts, T, str)
end

struct GDMLDicts{T<:AbstractFloat}
    materials::Dict{String,AbstractMaterial{T}}
    solids::Dict{String,AbstractShape{T}}
    volumes::Dict{String,Volume{T}}
    positions::Dict{String, Vector3{T}}
    rotations::Dict{String, RotXYZ{T}}
    scales::Dict{String, Vector3{T}}
    quantities::Dict{String, Float64}
    constants::Dict{String, Float64}        # names usable in the expressions
    function GDMLDicts{T}() where T<:AbstractFloat
        new(Dict{String,AbstractMaterial{T}}(),
            Dict{String,AbstractShape{T}}(),
            Dict{String,Volume{T}}(),
            Dict{String, Vector3{T}}(),
            Dict{String, RotXYZ{T}}(),
            Dict{String, Vector3{T}}(),
            Dict{String, Float64}(),
            Dict{String, Float64}()
        )
    end
end

# process <define/>
function fill_define!(dicts::GDMLDicts{T}, element::XMLElement) where T<:AbstractFloat
    (; positions, rotations) = dicts
    for c in child_nodes(element)
        if is_elementnode(c)
            e = XMLElement(c)
            elemname = name(e)
            attrs = attributes_dict(e)
            if elemname == "position"
                positions[attrs["name"]] = _read_position(dicts, attrs)
            elseif elemname == "rotation"
                rotations[attrs["name"]] = _read_rotation(dicts, attrs)
            elseif elemname == "scale"
                dicts.scales[attrs["name"]] = _read_scale(dicts, attrs)
            elseif elemname == "quantity"
                u = get(attrs, "unit", "")
                f = haskey(_material_units, u) ? _material_units[u] : haskey(_length_units, u) ? _length_units[u] :
                    haskey(_angle_units, u) ? _angle_units[u] : 1.0
                dicts.quantities[attrs["name"]] = dicts.constants[attrs["name"]] = _num(dicts, Float64, attrs["value"]) * f
            elseif elemname in ("constant", "variable")
                dicts.constants[attrs["name"]] = _num(dicts, Float64, attrs["value"])
            elseif elemname == "expression"
                dicts.constants[attrs["name"]] = _num(dicts, Float64, content(e))
            elseif elemname == "matrix"
                continue                         # e.g. tables of optical properties: not used
            else
                @warn "GDML: define $elemname not yet supported" maxlog=1
            end
        end
    end
end

# process <materials/> (as G4GDMLReadMaterials)
function fill_materials!(dicts::GDMLDicts{T}, element::XMLElement) where T<:AbstractFloat
    (; materials) = dicts
    children(e) = (XMLElement(c) for c in child_nodes(e) if is_elementnode(c))
    for e in children(element)
        elemname = name(e)
        attrs = attributes_dict(e)
        matname = attrs["name"]
        if elemname == "isotope"
            A = 0.0
            for c in children(e)
                name(c) in ("atom", "atomref") && (A = _material_quantity(dicts, c, "g/mole"))
            end
            materials[matname] = Isotope{T}(matname, round(Int, _num(dicts, Float64, attrs["Z"])), round(Int, _num(dicts, Float64, attrs["N"])), A)
        elseif elemname == "element"
            symbol = get(attrs, "formula", "")
            A = 0.0
            isotopes, abundances = Isotope{T}[], Float64[]
            for c in children(e)
                if name(c) in ("atom", "atomref")
                    A = _material_quantity(dicts, c, "g/mole")
                elseif name(c) == "fraction"
                    aa = attributes_dict(c)
                    push!(isotopes, materials[aa["ref"]])
                    push!(abundances, _num(dicts, Float64, aa["n"]))
                end
            end
            if !isempty(isotopes)
                materials[matname] = Element{T}(matname, symbol, isotopes, abundances)
            else
                Z = _num(dicts, Float64, attrs["Z"])
                A > 0 || (A = nist_element(T, round(Int, Z)).A)       # natural element of the NIST data
                materials[matname] = Element{T}(matname, symbol, Z, A)
            end
        elseif elemname == "material"
            kw = Dict{Symbol,Any}(:state => Symbol(get(attrs, "state", "undefined")),
                                  :formula => get(attrs, "formula", ""))
            density, A = 0.0, 0.0
            fractions, atoms = Pair[], Pair[]
            for c in children(e)
                cname = name(c)
                if cname in ("D", "Dref")
                    density = _material_quantity(dicts, c, "g/cm3")
                elseif cname in ("T", "Tref")
                    kw[:temperature] = _material_quantity(dicts, c, "K")
                elseif cname in ("P", "Pref")
                    kw[:pressure] = _material_quantity(dicts, c, "pascal")
                elseif cname in ("MEE", "MEEref")
                    kw[:I] = _material_quantity(dicts, c, "eV")
                elseif cname in ("atom", "atomref")
                    A = _material_quantity(dicts, c, "g/mole")
                elseif cname == "fraction"
                    aa = attributes_dict(c)
                    push!(fractions, _gdml_component(dicts, aa["ref"]) => _num(dicts, Float64, aa["n"]))
                elseif cname == "composite"
                    aa = attributes_dict(c)
                    push!(atoms, _gdml_component(dicts, aa["ref"]) => round(Int, _num(dicts, Float64, aa["n"])))
                end
            end
            Z = _num(dicts, Float64, attrs, "Z")
            materials[matname] = if !isempty(atoms) && !isempty(fractions)
                throw(ArgumentError("GDML: material $matname has both <composite> and <fraction>"))
            elseif !isempty(atoms)
                Material{T}(matname, density; atoms, kw...)
            elseif !isempty(fractions)
                Material{T}(matname, density; fractions, kw...)
            elseif Z >= 1
                Material{T}(matname, Z, A, density; kw...)
            else                                       # e.g. a dummy material with Z=0 (DD4hep)
                Material{T}(matname; density, kw...)
            end
        end
    end
end

# Element or material referenced by a GDML material: defined in the file, or from the NIST data
# (e.g. "G4_AIR" or "Fe", as G4GDMLReadMaterials)
function _gdml_component(dicts::GDMLDicts{T}, ref::AbstractString) where T
    haskey(dicts.materials, ref) && return dicts.materials[ref]
    haskey(_NIST_MATERIALS, ref) && return (dicts.materials[ref] = nist_material(T, ref))
    any(e -> e.symbol == ref, _NIST_ELEMENTS) && return (dicts.materials[ref] = nist_element(T, ref))
    throw(ArgumentError("GDML: material or element $ref is not defined"))
end

function _gdml_material(dicts::GDMLDicts{T}, ref::AbstractString) where T
    m = _gdml_component(dicts, ref)
    m isa Material || throw(ArgumentError("GDML: $ref is not a material"))
    return m
end

# process <solids/>
function fill_solids!(dicts::GDMLDicts{T}, element::XMLElement) where T<:AbstractFloat
    (; solids) = dicts
    unsupported = Dict{String,Int}()
    nbroken = nfirst = 0           # booleans with operands missing or not supported, or <firstposition>
    for c in child_nodes(element)
        if is_elementnode(c)
            e = XMLElement(c)
            elemname = name(e)
            attrs = attributes_dict(e)
            num(key, default=0) = _num(dicts, T, attrs, key, default)
            if elemname == "box"
                lunit = _lunit(attrs)
                solids[attrs["name"]] = Box{T}(num("x") * lunit / 2, 
                                               num("y") * lunit / 2, 
                                               num("z") * lunit / 2)
            elseif elemname == "trd"
                lunit = _lunit(attrs)
                solids[attrs["name"]] = Trd{T}(num("x1") * lunit / 2, 
                                               num("x2") * lunit / 2, 
                                               num("y1") * lunit / 2,
                                               num("y2") * lunit / 2,
                                               num("z")  * lunit / 2)
            elseif elemname == "trap"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = Trap{T}(num("z") * lunit / 2, 
                                                num("theta") * aunit, 
                                                num("phi") * aunit,
                                                num("y1") * lunit / 2,
                                                num("x1")  * lunit / 2,
                                                num("x2")  * lunit / 2,
                                                num("alpha1")  * aunit,
                                                num("y2")  * lunit / 2,
                                                num("x3")  * lunit / 2,
                                                num("x4")  * lunit / 2,
                                                num("alpha2")  * aunit)
            elseif elemname == "tube"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = Tube{T}(num("rmin") * lunit, 
                                                num("rmax") * lunit, 
                                                num("z") * lunit / 2,
                                                num("startphi") * aunit,
                                                num("deltaphi") * aunit)
            elseif elemname == "sphere"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = Sphere{T}(num("rmin") * lunit, num("rmax") * lunit,
                                                  num("startphi") * aunit, num("deltaphi", 2π/aunit) * aunit,
                                                  num("starttheta") * aunit, num("deltatheta", π/aunit) * aunit)
            elseif elemname == "orb"
                solids[attrs["name"]] = Sphere{T}(0, num("r") * _lunit(attrs))
            elseif elemname == "opticalsurface"
                continue                         # optical surfaces are not part of the geometry
            elseif elemname == "cone"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = Cone{T}(num("rmin1") * lunit, 
                                                num("rmax1") * lunit,
                                                num("rmin2") * lunit,
                                                num("rmax2") * lunit, 
                                                num("z") * lunit / 2,
                                                num("startphi") * aunit,
                                                num("deltaphi") * aunit)
            elseif elemname == "polycone"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                rmax, rmin, z = Vector{T}(), Vector{T}(), Vector{T}()
                for cc in child_nodes(e)
                    if name(cc) == "zplane"
                        aa = attributes_dict(XMLElement(cc))
                        push!(rmax, _num(dicts, T, aa, "rmax") * lunit)
                        push!(rmin, _num(dicts, T, aa, "rmin") * lunit)
                        push!(z, _num(dicts, T, aa, "z") * lunit)
                    end
                end
                N = length(rmax)
                solids[attrs["name"]] = Polycone{T}(rmin, rmax, z,
                                                    num("startphi") * aunit,
                                                    num("deltaphi") * aunit)
            elseif elemname == "torus"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = Torus{T}(num("rmin", 0) * lunit,
                                                 num("rmax") * lunit,
                                                 num("rtor") * lunit,
                                                 num("startphi", 0) * aunit,
                                                 num("deltaphi", 2π/aunit) * aunit)
            elseif elemname == "polyhedra"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                rmax, rmin, z = Vector{T}(), Vector{T}(), Vector{T}()
                for cc in child_nodes(e)
                    if name(cc) == "zplane"
                        aa = attributes_dict(XMLElement(cc))
                        push!(rmax, _num(dicts, T, aa, "rmax") * lunit)
                        push!(rmin, _num(dicts, T, aa, "rmin", 0) * lunit)
                        push!(z, _num(dicts, T, aa, "z") * lunit)
                    end
                end
                solids[attrs["name"]] = Polyhedra{T}(round(Int, num("numsides")), rmin, rmax, z,
                                                     num("startphi") * aunit,
                                                     num("deltaphi") * aunit)
            elseif elemname == "cutTube"
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = CutTube{T}(num("rmin") * lunit,
                                                   num("rmax") * lunit,
                                                   num("z") * lunit / 2,   # GDML gives the full length
                                                   num("startphi") * aunit,
                                                   num("deltaphi") * aunit,
                                                   Vector3{T}(num("lowX"), num("lowY"), num("lowZ")),
                                                   Vector3{T}(num("highX"), num("highY"), num("highZ")))
            elseif elemname in ("genericPolycone", "genericPolyhedra")   # (r, z) corners
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                r, z = Float64[], Float64[]
                for cc in child_nodes(e)
                    is_elementnode(cc) && name(cc) == "rzpoint" || continue
                    aa = attributes_dict(XMLElement(cc))
                    push!(r, _num(dicts, Float64, aa, "r") * lunit)
                    push!(z, _num(dicts, Float64, aa, "z") * lunit)
                end
                ϕ₀, Δϕ = num("startphi") * aunit, num("deltaphi") * aunit
                solids[attrs["name"]] = elemname == "genericPolycone" ? GenericPolycone{T}(ϕ₀, Δϕ, r, z) :
                                        GenericPolyhedra{T}(ϕ₀, Δϕ, round(Int, num("numsides")), r, z)
            elseif elemname == "eltube"
                lunit = _lunit(attrs)
                solids[attrs["name"]] = EllipticalTube{T}(num("dx") * lunit, num("dy") * lunit, num("dz") * lunit)
            elseif elemname == "ellipsoid"           # zcut1 = zcut2 = 0: not cut (as G4Ellipsoid)
                lunit = _lunit(attrs)
                solids[attrs["name"]] = Ellipsoid{T}(num("ax") * lunit, num("by") * lunit, num("cz") * lunit,
                                                     num("zcut1") * lunit, num("zcut2") * lunit)
            elseif elemname == "elcone"              # dx and dy are dimensionless (as in Geant4)
                lunit = _lunit(attrs)
                solids[attrs["name"]] = EllipticalCone{T}(num("dx"), num("dy"), num("zmax") * lunit, num("zcut") * lunit)
            elseif elemname == "paraboloid"
                lunit = _lunit(attrs)
                solids[attrs["name"]] = Paraboloid{T}(num("dz") * lunit, num("rlo") * lunit, num("rhi") * lunit)
            elseif elemname == "hype"                # z is the full length
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = Hype{T}(num("rmin") * lunit, num("rmax") * lunit, num("inst") * aunit,
                                                num("outst") * aunit, num("z") * lunit / 2)
            elseif elemname == "para"                # G4Para: a Trap
                lunit = _lunit(attrs)
                aunit = _aunit(attrs)
                solids[attrs["name"]] = Para{T}(num("x") * lunit / 2, num("y") * lunit / 2, num("z") * lunit / 2,
                                                num("alpha") * aunit, num("theta") * aunit, num("phi") * aunit)
            elseif elemname == "xtru"
                lunit = _lunit(attrs)
                polygon = Tuple{Float64,Float64}[]
                sections = Tuple{Int,Float64,Tuple{Float64,Float64},Float64}[]
                for cc in child_nodes(e)
                    is_elementnode(cc) || continue
                    aa = attributes_dict(XMLElement(cc))
                    v(k) = _num(dicts, Float64, aa, k)
                    if name(cc) == "twoDimVertex"
                        push!(polygon, (v("x") * lunit, v("y") * lunit))
                    elseif name(cc) == "section"
                        push!(sections, (round(Int, v("zOrder")), v("zPosition") * lunit,
                                         (v("xOffset") * lunit, v("yOffset") * lunit), _num(dicts, Float64, aa, "scalingFactor", 1)))
                    end
                end
                sort!(sections, by = s -> s[1])          # by zOrder
                solids[attrs["name"]] = ExtrudedSolid{T}(polygon, [s[2:4] for s in sections])
            elseif elemname == "arb8"
                lunit = _lunit(attrs)
                vertices = [(num("v$(i)x") * lunit, num("v$(i)y") * lunit) for i in 1:8]
                solids[attrs["name"]] = GenericTrap{T}(num("dz") * lunit, vertices)
            elseif elemname == "tessellated"         # facets with vertices referencing <position>s
                vertices, facets = Point3{Float64}[], Vector{Int}[]
                for cc in child_nodes(e)
                    is_elementnode(cc) || continue
                    fname = name(cc)
                    fname in ("triangular", "quadrangular") || continue
                    aa = attributes_dict(XMLElement(cc))
                    lu = _lunit(aa)                   # as G4GDMLReadSolids: on the facets
                    vs = [Point3{Float64}(_ref(dicts.positions, aa["vertex$k"], "position")) * lu for k in 1:(fname == "triangular" ? 3 : 4)]
                    get(aa, "type", "ABSOLUTE") == "RELATIVE" && (vs = [k == 1 ? v : vs[1] + v for (k, v) in enumerate(vs)])
                    append!(vertices, vs)
                    push!(facets, collect(length(vertices)-length(vs)+1:length(vertices)))
                end
                solids[attrs["name"]] = Tessellated{T}(vertices, facets)
            elseif elemname == "tet"
                lu = _lunit(attrs)
                vs = [Point3{Float64}(_ref(dicts.positions, attrs["vertex$k"], "position")) * lu for k in 1:4]
                solids[attrs["name"]] = Tet{T}(vs...)
            elseif elemname in ("union", "subtraction", "intersection") 
                first = nothing
                second = nothing
                transformation = read_transformation(dicts, e; boolean=true)
                isone(read_transformation(dicts, e, "first")) || (nfirst += 1)
                for cc in child_nodes(e)
                    if is_elementnode(cc)
                        aa = attributes_dict(XMLElement(cc))
                        if name(cc) == "first"
                            first = _get_solid(solids, aa["ref"], attrs["name"])
                        elseif name(cc) == "second"
                            second = _get_solid(solids, aa["ref"], attrs["name"])
                        end
                    end
                end
                valid(s) = !isnothing(s) && !(s isa NoShape)
                if !valid(first) || !valid(second)
                    # Operand missing (broken GDML) or not supported: keep the valid operand of a
                    # union or the first of a subtraction, or nothing at all
                    solids[attrs["name"]] = if elemname != "intersection" && valid(first)
                        first
                    elseif elemname == "union" && valid(second) && isone(transformation)
                        second
                    else
                        NoShape{T}()
                    end
                    nbroken += 1
                elseif elemname == "union"
                    solids[attrs["name"]] = BooleanUnion(first, second, transformation)
                elseif elemname == "subtraction"
                    solids[attrs["name"]] = BooleanSubtraction(first, second, transformation)
                elseif elemname == "intersection"
                    solids[attrs["name"]] = BooleanIntersection(first, second, transformation)
                end
            elseif elemname == "multiUnion"          # as G4MultiUnion: nodes with a solid and its placement
                shapes, transformations = Any[], Transformation3D{T}[]
                for cc in child_nodes(e)
                    (is_elementnode(cc) && name(cc) == "multiUnionNode") || continue
                    node = XMLElement(cc)
                    solid = nothing
                    for ccc in child_nodes(node)
                        is_elementnode(ccc) && name(ccc) == "solid" &&
                            (solid = _get_solid(solids, attributes_dict(XMLElement(ccc))["ref"], attrs["name"]))
                    end
                    # the transformation of a node is G4Transform3D(R, position), as for the second
                    # solid of a boolean (see read_transformation)
                    if solid === nothing || solid isa NoShape
                        nbroken += 1
                    else
                        push!(shapes, solid)
                        push!(transformations, read_transformation(dicts, node; boolean=true))
                    end
                end
                solids[attrs["name"]] = isempty(shapes) ? NoShape{T}() : MultiUnion{T}(shapes, transformations)
            elseif elemname == "loop"
                @warn "GDML: <loop> is not supported; ignored" maxlog=1
            else
                unsupported[elemname] = get(unsupported, elemname, 0) + 1
                solids[attrs["name"]] = NoShape{T}()
            end
        end
    end
    isempty(unsupported) || @warn "GDML: unsupported shapes replaced by NoShape" unsupported
    nbroken > 0 && @warn "GDML: $nbroken boolean solids with operands missing or not supported, reduced to their valid operands"
    nfirst > 0 && @warn "GDML: the transformation of the first solid of $nfirst boolean solids (<firstposition>, <firstrotation>) is not supported; ignored"
end

function _get_solid(solids::Dict, ref::AbstractString, owner::AbstractString)
    haskey(solids, ref) && return solids[ref]
    @warn "GDML: solid \"$ref\" referenced by boolean or multiUnion \"$owner\" is not defined; ignoring this operand"
    return nothing
end

# process <structure/>
function fill_volumes!(dicts::GDMLDicts{T}, element::XMLElement) where T<:AbstractFloat
    (; materials, solids, volumes, positions, rotations) = dicts
    for c in child_nodes(element) #--- loop over volumes
        if is_elementnode(c)
            e = XMLElement(c)
            elemname = name(e)
            attrs = attributes_dict(e)
            if elemname in ("volume", "assembly")
                volname = attrs["name"]
                shape = nothing
                material = nothing
                pvols = PlacedVolume{T}[]
                for cc in child_nodes(e)  #--- loop over ref to solid, material and daughters
                    if is_elementnode(cc)
                        aa = attributes_dict(XMLElement(cc))
                        if  name(cc) == "solidref"
                            shape = _ref(solids, aa["ref"], "solid")
                        elseif name(cc) == "materialref"
                            material = _gdml_material(dicts, aa["ref"])
                        elseif name(cc) == "physvol"
                            daughter = nothing
                            transformation = read_transformation(dicts, XMLElement(cc))
                            for ccc in child_nodes(XMLElement(cc))
                                if is_elementnode(ccc)
                                    aa = attributes_dict(XMLElement(ccc))
                                    if name(ccc) == "volumeref"
                                        daughter = _ref(volumes, aa["ref"], "volume")
                                    end
                                end
                            end
                            push!(pvols, PlacedVolume{T}(-1, transformation, daughter))
                        end
                    end
                end
                volume = elemname == "volume" ? Volume{T}(volname, shape, material) : Assembly{T}(volname)
                for pvol in pvols
                    place_daughter!(volume, pvol.transformation, pvol.volume)
                end
                volumes[volname] = volume
            elseif elemname == "loop"
                @warn "GDML: <loop> is not supported; ignored" maxlog=1
            end
        end
    end
end

# <position> and <rotation>: the missing components are 0
function _read_position(dicts::GDMLDicts{T}, attrs::AbstractDict) where T
    unit = _unit(attrs, "unit", "mm")
    Vector3{T}(_num(dicts, T, attrs, "x") * unit, _num(dicts, T, attrs, "y") * unit, _num(dicts, T, attrs, "z") * unit)
end
function _read_rotation(dicts::GDMLDicts{T}, attrs::AbstractDict) where T
    unit = _unit(attrs, "unit", "rad")
    RotZYX{T}(_num(dicts, T, attrs, "z") * unit, _num(dicts, T, attrs, "y") * unit, _num(dicts, T, attrs, "x") * unit)
end
# <scale>: the missing components are 1 (as in G4GDMLRead::GetScale)
_read_scale(dicts::GDMLDicts{T}, attrs::AbstractDict) where T =
    Vector3{T}(_num(dicts, T, attrs, "x", 1), _num(dicts, T, attrs, "y", 1), _num(dicts, T, attrs, "z", 1))
function _ref(dict::AbstractDict, ref::AbstractString, what::AbstractString)
    haskey(dict, ref) || throw(ArgumentError("GDML: $what \"$ref\" is not defined"))
    dict[ref]
end

# fill Transformation3D: the children <position>, <rotation>, <positionref> and <rotationref>, or
# with `prefix="first"` the <firstposition>, ... of the first solid of a boolean.
# As in Geant4, the rotation of a <physvol> is the inverse of the rotation of the volume
# (G4Transform3D(R.inverse(), position)), but the one of the second solid of a boolean is not
# (G4Transform3D(R, position)): the transformation from the frame of the boolean to the one of the
# solid has the rotation R for a physvol, and its inverse for a boolean (`boolean=true`).
# The <scale> (or <scaleref>) of a physvol is a reflection: as in Geant4, the transformation from
# the frame of the daughter to the one of the mother is G4Transform3D(R.inverse(), position) *
# G4Scale3D(sx, sy, sz), and its inverse has the rotation S * R (S = diag(sx, sy, sz), S⁻¹ = S),
# a matrix with determinant -1 for a reflection. Only the signs of the components are used: a
# scaling (other than by ±1) of the daughter is not supported.
function read_transformation(dicts::GDMLDicts{T}, element::XMLElement, prefix::AbstractString="";
                             boolean::Bool=false) where T
    (; positions, rotations, scales) = dicts
    position = Vector3{T}(0,0,0)
    rotation = RotZYX{T}(0,0,0)
    scale = Vector3{T}(1,1,1)
    pos, rot, posref, rotref = isempty(prefix) ? ("position", "rotation", "positionref", "rotationref") :
                               (prefix * "position", prefix * "rotation", prefix * "positionref", prefix * "rotationref")
    for c in child_nodes(element)
        if is_elementnode(c)
            cname = name(c)
            if cname == pos
                position = _read_position(dicts, attributes_dict(XMLElement(c)))
            elseif cname == rot
                rotation = _read_rotation(dicts, attributes_dict(XMLElement(c)))
            elseif cname == posref
                position = _ref(positions, attributes_dict(XMLElement(c))["ref"], "position")
            elseif cname == rotref
                rotation = _ref(rotations, attributes_dict(XMLElement(c))["ref"], "rotation")
            elseif isempty(prefix) && !boolean && cname == "scale"
                scale = _read_scale(dicts, attributes_dict(XMLElement(c)))
            elseif isempty(prefix) && !boolean && cname == "scaleref"
                scale = _ref(scales, attributes_dict(XMLElement(c))["ref"], "scale")
            end
        end
    end
    R = RotMatrix3{T}(rotation)
    all(s -> isapprox(abs(s), 1; atol=1e-9), scale) ||
        @warn "GDML: scale $scale of a physvol: only reflections (±1) are supported, scaling ignored" maxlog=1
    any(<(0), scale) && (R = RotMatrix3{T}(SDiagonal(sign.(scale)...) * R.mat))
    Transformation3D{T}(boolean ? R' : R, position)
end


# process the full file
"""
    read_gdml(filename, T=Float64) -> Volume{T}

Read a GDML file and return its world volume, with the shapes, materials and volume hierarchy it
defines, with floating point type `T`. Lengths are converted to mm and angles to radians. Solids
that are not supported are replaced by [`NoShape`](@ref) with a warning (and the booleans with such
an operand are reduced to their valid operand). The numeric attributes can be expressions with the
constants, variables, quantities and expressions of `<define>`, the units and the math functions.
"""
function read_gdml(fname::String, ::Type{T}=Float64) where T
    dicts = GDMLDicts{T}()
    world = nothing
    xdoc = parse_file(fname)
    xroot = root(xdoc) 
    if !startswith(name(xroot), "gdml")          # also e.g. <gdml_simple_extension>
        throw(ArgumentError("File $fname is not a GDML file"))
    end
    for c in child_nodes(xroot)  # c is an instance of XMLNode
        if is_elementnode(c)
            e = XMLElement(c)    # this makes an XMLElement instance
            if name(e) == "materials"
                fill_materials!(dicts, e)
            elseif name(e) == "solids"
                fill_solids!(dicts, e)
            elseif name(e) == "structure"
                fill_volumes!(dicts, e)
            elseif name(e) == "define"
                fill_define!(dicts, e)
            elseif name(e) == "setup"
                for cc in child_nodes(e)
                    if is_elementnode(cc)
                        ee = XMLElement(cc)
                        attrs = attributes_dict(ee)
                        if name(ee) == "world"
                           world = _ref(dicts.volumes, attrs["ref"], "world volume")
                        end
                    end
                end
            end
        end
    end
    free(xdoc)
    return world
end

