# User Guide

This guide describes how to build a geometry with Geom4hep.jl and how to navigate it. The concepts
are those of the Geant4 geometry (solids, logical volumes and placements); the
[Geometry](https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/Detector/Geometry/geometry.html)
chapter of the Geant4 Application Developer Guide describes them in more detail. The
[Examples](@ref Running-the-examples) show all of this running, with their output.

## Floating point type and units

All the types are parametric on the floating point type `T`, `Float64` or `Float32`, which is given
explicitly when creating objects: `Box{Float32}(1, 2, 3)`. The parameters are converted to `T`. A
geometry must use a single type; [`read_gdml`](@ref) takes it as an argument.

`Float32` is needed on most GPUs (Apple GPUs do not support `Float64`). With `Float32`, the surfaces
are thicker ([`tolerance`](@ref) is 1 µm instead of 1 nm), so that rounding errors do not let a ray
cross a surface without seeing it.

Lengths are in mm and angles in radians. The module `Geom4hep.Units` defines units with the Geant4
conventions:

```julia
using Geom4hep, Geom4hep.Units
box  = Box{Float64}(1cm, 2cm, 3cm)          # half lengths 10, 20 and 30 mm
tube = Tube{Float64}(0, 5cm, 1m, 0, 90deg)  # a quarter of a cylinder
```

For the materials, energies are in MeV (`eV`, `keV`, `MeV`, `GeV`), temperatures in kelvin and
pressures in `pascal`, `bar` or `atmosphere`, as in Geant4. Masses are in mg, so that densities are
in g/cm³ (`7.874g/cm3 == 7.874`) and molar masses in mg/mole (`55.845g/mole`). The module also has
the physical constants used for the materials (`Avogadro`, `amu`, `fine_structure_const`,
`classic_electr_radius`, `STP_Pressure`, `NTP_Temperature`, ...), with the values of CLHEP.

## Points, vectors and transformations

[`Point3`](@ref) is a position and [`Vector3`](@ref) a displacement or a direction. Both are static
vectors (from StaticArrays.jl), so they support indexing, broadcasting, `dot`, `cross`, `norm`, ...
The difference of two points is a vector, and a point plus a vector is a point. Directions given to
the shape functions must be unit vectors.

```julia
p = Point3{Float64}(1, 2, 3)
d = normalize(Vector3{Float64}(1, 1, 0))     # using LinearAlgebra
q = p + 10 * d                               # a Point3
```

A [`Transformation3D`](@ref) places a daughter volume in its mother (or the right operand of a boolean
shape in the frame of the left one). Applied to a point of the mother frame, it gives the point in
the frame of the daughter: `t * p` is `R * (p - t)` for a translation `t` and rotation `R`.
`Transformation3D{T}(x, y, z)` therefore places the daughter at (x, y, z). Rotations come from
[Rotations.jl](https://github.com/JuliaGeometry/Rotations.jl):

```julia
t1 = Transformation3D{Float64}(10, 0, 0)                          # translation
t2 = Transformation3D{Float64}(0, 0, 50, RotXYZ{Float64}(0, 0, π/4)) # rotation and translation
t3 = Transformation3D{Float64}(0, 0, 0, π/2, 0, 0)               # RotXYZ angles
p * t1      # inverse transformation: from the daughter frame to the mother frame
t1 * t2     # composition
```

Note the convention, the same as Geant4 and VecGeom use internally: the rotation `R` rotates points of
the mother frame into the daughter frame, so the daughter appears rotated by the inverse of `R`.
`R` can also be a reflection, an orthogonal matrix with determinant -1 (e.g.
`RotMatrix3{T}(1, 0, 0, 0, 1, 0, 0, 0, -1)` for z → -z): the daughter, and its whole hierarchy, is
then placed as its mirror image, as a GDML `<physvol>` with a `<scale>` of -1.

## Shapes

A shape (solid) is defined in its own frame, usually centred at the origin. The parameters are the
same as those of the corresponding Geant4 solid (half lengths, radii, and ϕ and θ ranges with a
start angle and an extent).

### Supported shapes

The Geant4 solids and their status in Geom4hep (✅ supported, ❌ not yet supported):

| Geant4 solid | Geom4hep | GDML element | Notes |
|:-------------|:---------|:-------------|:------|
| `G4Box` | ✅ [`Box`](@ref) | `box` | |
| `G4Tubs` | ✅ [`Tube`](@ref) | `tube` | |
| `G4CutTubs` | ✅ [`CutTube`](@ref) | `cutTube` | |
| `G4Cons` | ✅ [`Cone`](@ref) | `cone` | |
| `G4Trd` | ✅ [`Trd`](@ref) | `trd` | |
| `G4Trap` | ✅ [`Trap`](@ref) | `trap` | |
| `G4Sphere` | ✅ [`Sphere`](@ref) | `sphere` | with ϕ and θ segments |
| `G4Orb` | ✅ [`Sphere`](@ref) | `orb` | as a full `Sphere` |
| `G4Torus` | ✅ [`Torus`](@ref) | `torus` | |
| `G4Polycone` | ✅ [`Polycone`](@ref), [`GenericPolycone`](@ref) | `polycone`, `genericPolycone` | the (r, z) corners form is converted to z planes: a single interval of r at each z |
| `G4Polyhedra` | ✅ [`Polyhedra`](@ref), [`GenericPolyhedra`](@ref) | `polyhedra`, `genericPolyhedra` | the same for the (r, z) corners form |
| `G4UnionSolid`, `G4SubtractionSolid`, `G4IntersectionSolid` | ✅ [`BooleanUnion`](@ref), [`BooleanSubtraction`](@ref), [`BooleanIntersection`](@ref) | `union`, `subtraction`, `intersection` | safeties are conservative (0) in the flat model |
| `G4MultiUnion` | ✅ [`MultiUnion`](@ref) | `multiUnion` | a BVH over the components (also in the flat model) |
| `G4Para` | ✅ [`Para`](@ref) | `para` | built as a `Trap` |
| `G4GenericTrap` | ✅ [`GenericTrap`](@ref) | `arb8` | built as a [`Tessellated`](@ref) shape; twisted faces approximated by slices (exact volume) |
| `G4ExtrudedSolid` | ✅ [`ExtrudedSolid`](@ref) | `xtru` | built as a [`Tessellated`](@ref) shape (exact) |
| `G4TessellatedSolid` | ✅ [`Tessellated`](@ref) | `tessellated` | closed surface of planar facets, convex or not; no acceleration structure over the facets |
| `G4Tet` | ✅ [`Tet`](@ref) | `tet` | built as a [`Tessellated`](@ref) shape |
| `G4GenericPolycone` | ✅ [`GenericPolycone`](@ref) | `genericPolycone` | built as a `Polycone` |
| `G4EllipticalTube` | ✅ [`EllipticalTube`](@ref) | `eltube` | |
| `G4EllipticalCone` | ✅ [`EllipticalCone`](@ref) | `elcone` | |
| `G4Ellipsoid` | ✅ [`Ellipsoid`](@ref) | `ellipsoid` | with z cuts |
| `G4Paraboloid` | ✅ [`Paraboloid`](@ref) | `paraboloid` | |
| `G4Hype` | ✅ [`Hype`](@ref) | `hype` | |
| `G4TwistedBox`, `G4TwistedTrd`, `G4TwistedTrap`, `G4TwistedTubs` | ❌ | `twistedbox`, ... | |
| `G4ScaledSolid` | ❌ | `scaledSolid` | |
| `G4ReflectedSolid` | ❌ | `reflectedSolid` | the reflected volumes (GDML `<physvol>` with a `<scale>`, `G4ReflectionFactory`) are placed with a reflection |

The constructors:

```julia
T = Float64
Box{T}(x, y, z)                                   # half lengths
Tube{T}(rmin, rmax, z, ϕ₀, Δϕ)                    # z is the half length
Cone{T}(rmin1, rmax1, rmin2, rmax2, z, ϕ₀, Δϕ)    # radii at -z and +z
CutTube{T}(rmin, rmax, z, ϕ₀, Δϕ, bottom_normal, top_normal)
Trd{T}(x1, x2, y1, y2, z)                         # half lengths at -z and +z
Trap{T}(z, θ, ϕ, y1, x1, x2, α1, y2, x3, x4, α2)  # as G4Trap
Sphere{T}(rmin, rmax, ϕ₀, Δϕ, θ₀, Δθ)
EllipticalTube{T}(dx, dy, dz)                     # semi-axes and half length
Ellipsoid{T}(ax, by, cz, zbottom, ztop)           # semi-axes and z cuts (0 and 0: no cut)
EllipticalCone{T}(xsemi, ysemi, zheight, zcut)    # semi-axes (dimensionless), apex height, z cut
Paraboloid{T}(dz, rlo, rhi)                       # half length, radii at -dz and +dz
Hype{T}(rmin, rmax, inst, outst, dz)              # radii and stereo angles at z = 0, half length
Torus{T}(rmin, rmax, rtor, ϕ₀, Δϕ)
Polycone{T}(rmin, rmax, z, ϕ₀, Δϕ)                # vectors of radii at the z planes
Polyhedra{T}(nsides, rmin, rmax, z, ϕ₀, Δϕ)       # radii to the sides (apothems)
GenericPolycone{T}(ϕ₀, Δϕ, r, z)                  # (r, z) corners of the profile (a Polycone)
GenericPolyhedra{T}(ϕ₀, Δϕ, nsides, r, z)         # (r, z) corners, r to the corners (a Polyhedra)
Para{T}(x, y, z, α, θ, ϕ)                         # as G4Para (a Trap)
Tessellated{T}(vertices, faces)                   # closed surface of triangles or quadrilaterals
ExtrudedSolid{T}(polygon, sections)               # polygon [(x, y), ...], sections [(z, (x0, y0), scale), ...]
ExtrudedSolid{T}(polygon, z, off1, scale1, off2, scale2)
GenericTrap{T}(z, vertices)                       # 8 (x, y) vertices, 4 at -z and 4 at +z
Tet{T}(a, b, c, d)                                # the 4 vertices
```

`Para`, `ExtrudedSolid`, `GenericTrap` and `Tet` have the names of the Geant4 solids, but their
constructors return a `Trap` or a `Tessellated` shape.

### Shape functions

Every shape implements the functions that a particle transport needs. The points and directions are
in the frame of the shape:

| Function | Result |
|:---------|:-------|
| [`inside(shape, p)`](@ref inside) | `kInside`, `kSurface` or `kOutside` |
| [`distance_to_in(shape, p, d)`](@ref distance_to_in) | distance along `d` from an outside point to the shape (`Inf` if it misses it) |
| [`distance_to_out(shape, p, d)`](@ref distance_to_out) | distance along `d` from an inside point to the surface |
| [`safety_to_in(shape, p)`](@ref safety_to_in) | lower bound of the distance from an outside point to the shape |
| [`safety_to_out(shape, p)`](@ref safety_to_out) | lower bound of the distance from an inside point to the surface |
| [`normal(shape, p)`](@ref normal) | outward unit normal at a point of the surface |
| [`extent(shape)`](@ref extent) | `(lower, upper)` corners of a bounding box |
| [`capacity(shape)`](@ref capacity), [`surface(shape)`](@ref surface) | volume and surface area |

The surfaces have a thickness: a point closer than `tolerance(T)/2` to a surface is on it. A point on
the surface moving into the shape gets `distance_to_in == 0`, and moving out of it
`distance_to_out == 0`, so that a navigator that stops on a surface does not get stuck there. The
safeties are cheaper than the exact distances: they are used to take steps in all directions (e.g.
for multiple scattering) without computing intersections.

### Boolean shapes

[`BooleanUnion`](@ref), [`BooleanSubtraction`](@ref) and [`BooleanIntersection`](@ref) combine two
shapes; the right one is placed in the frame of the left one. They can be nested:

```julia
box  = Box{T}(10, 10, 10)
hole = Tube{T}(0, 5, 20, 0, 2π)
s1 = BooleanSubtraction(box, hole)                                        # a box with a hole along z
s2 = BooleanUnion(s1, Sphere{T}(0, 5), Transformation3D{T}(0, 0, 10))     # and a dome on top
```

A [`MultiUnion`](@ref) is the union of any number of placed shapes (as G4MultiUnion, GDML
`multiUnion`), with a bounding volume hierarchy over the components:

```julia
mu = MultiUnion{T}()
for i in 1:10
    add_component!(mu, Box{T}(1, 1, 1), Transformation3D{T}(3i, 0, 0))
end
```

## Materials

Materials follow the Geant4 model: an [`Isotope`](@ref) (G4Isotope) has an atomic number, a number
of nucleons and a molar mass; an [`Element`](@ref) (G4Element) is a mixture of isotopes; a
[`Material`](@ref) (G4Material) is made of elements, with a density, a state, a temperature and a
pressure. The NIST data of Geant4 give the elements with their natural isotopic composition
([`nist_element`](@ref)), and the materials `G4_<symbol>` of all the elements and a selection of
compounds and HEP materials ([`nist_material`](@ref), [`nist_material_names`](@ref)):

```julia
using Geom4hep.Units
water = nist_material(T, "G4_WATER")
lead  = nist_material(T, "G4_Pb")
Fe    = nist_element(T, "Fe")
```

New materials are made as in Geant4: of a single element, of elements given by their number of
atoms in a molecule (a compound), or of elements and materials given by mass fractions (a mixture):

```julia
H, O, N, Ar = (nist_element(T, s) for s in ("H", "O", "N", "Ar"))
silicon = Material{T}("Silicon", 14, 28.0855g/mole, 2.33g/cm3)
water   = Material{T}("Water", 1.0g/cm3; atoms=[H => 2, O => 1], state=:liquid, I=78eV)
air     = Material{T}("Air", 1.205mg/cm3; fractions=[N => 0.7553, O => 0.2318, Ar => 0.0129], state=:gas)
mixture = Material{T}("WaterLead", 6.0g/cm3; fractions=[water => 0.5, lead => 0.5])
iron    = Element{T}("Iron", "Fe", 26, 55.845g/mole)             # with the natural isotopes
```

The derived quantities are computed as in Geant4: [`radiation_length`](@ref) (Tsai's formula),
[`nuclear_interaction_length`](@ref), [`electron_density`](@ref),
[`mean_excitation_energy`](@ref) (from the NIST data, from GDML, or from the elements),
[`mass_fractions`](@ref) and [`atoms_per_volume`](@ref):

```julia
radiation_length(lead) / cm                # 0.5613
nuclear_interaction_length(water) / cm     # 75.37
mean_excitation_energy(water) / eV         # 78.0
```

A material can also be given by its density only, `Material{T}("iron"; density=7.874)`, which is
enough for the navigation and the mass thickness of [`xray`](@ref); its radiation and interaction
lengths are then unknown (`NaN`).

## Volumes and placements

A [`Volume`](@ref) (Geant4's logical volume) is a shape filled with a material. Daughter volumes are
placed in it with [`place_daughter!`](@ref) (Geant4's physical volume placement), which records a
[`PlacedVolume`](@ref) with the transformation. The same volume can be placed many times, in the same
or in different mothers. The daughters must be inside the mother and must not overlap each other;
this is not checked.

```julia
world  = Volume{T}("world", Box{T}(1000, 1000, 1000), Material{T}("air"; density=0.0012))
layer = Volume{T}("module", Box{T}(100, 100, 10), Material{T}("iron"; density=7.87))
for i in -2:2
    place_daughter!(world, Transformation3D{T}(0, 0, 100i), layer)
end
world[3]          # the volume of the 3rd daughter
```

An [`Assembly`](@ref) groups volumes without a mother shape: placing an assembly places each of its
volumes. [`world_volume`](@ref) returns a world volume that contains a given volume.

## GDML

[`read_gdml(file, T)`](@ref read_gdml) reads a [GDML](https://gdml.web.cern.ch) file, the geometry
exchange format of Geant4 and ROOT, and returns its world volume:

```julia
world = read_gdml("cms2018.gdml", Float32)
```

The materials, the shapes in the table of [supported shapes](@ref Supported-shapes), the booleans,
the volumes, the physical volumes and the assemblies are read, with the units of the file converted to
mm and radians. A `<physvol>` with a `<scale>` (or `<scaleref>`) of -1 along some axes is a
reflection, placed as in Geant4 (`G4Transform3D(R.inverse(), position) * G4Scale3D(sx, sy, sz)`) with
a rotation matrix of determinant -1; other scalings are not supported (ignored, with a warning). Solids that are not supported are replaced by [`NoShape`](@ref) with a warning, and
the booleans with such an operand are reduced to their valid operand (the first of a subtraction, or
either one of a union), or are empty.

The numeric attributes can be expressions, as in Geant4: numbers, the `<constant>`, `<variable>`,
`<quantity>` and `<expression>` of the `<define>` section, the units (`2*cm`), `pi`, the arithmetic
operators and the usual math functions (e.g. `deltaphi="2*(HALFPI+0.2*pi)"`). The attributes that
are missing are 0, as in Geant4 (e.g. a `<position>` with only `x`). The `<loop>` and `<matrix>`
elements are not supported.

The materials are read as by Geant4: isotopes, elements (by `Z` and molar mass, or by isotopes),
materials of a single element, compounds (`<composite>`), mixtures of elements and materials
(`<fraction>`), with their density, state, temperature, pressure and mean excitation energy
(`<MEE>`), in the units of the file. Elements and materials that are referenced but not defined in
the file are taken from the NIST data (e.g. `G4_AIR` or `Fe`).

## From Geant4

With [Geant4.jl](https://github.com/JuliaHEP/Geant4.jl) loaded, [`from_geant4(volume, T)`](@ref
from_geant4) converts a Geant4 geometry in memory, the whole world or a part of it, into a Geom4hep
volume hierarchy:

```julia
using Geant4, Geom4hep
app = G4JLApplication(; detector=MyDetector(), ...)
configure(app); initialize(app)
world = from_geant4(Geant4.GetWorldVolume())      # the world of the application
calo = from_geant4("Calorimeter", Float32)         # a logical volume, by name
```

The argument is a physical volume (its own placement is ignored), a logical volume, or the name of a
logical volume. Each solid, material and logical volume is converted once, and shared as in Geant4.
The solids of the table of [supported shapes](@ref Supported-shapes) are converted with their
parameters, `G4Polycone` and `G4Polyhedra` with their z planes when they were given by them (by
their (r, z) corners otherwise), the booleans with the placement of their second solid, and
`G4MultiUnion` and `G4DisplacedSolid` as a [`MultiUnion`](@ref). `G4TessellatedSolid` is converted
from its facets. A logical volume with a `G4ReflectedSolid`, as made by `G4ReflectionFactory` for a
reflected placement (e.g. a GDML `<physvol>` with a `<scale>` of -1), is converted exactly: as the
volume of the constituent solid, placed with a reflection (a rotation matrix of determinant -1), so
that the geometry is the one [`read_gdml`](@ref) reads from the same file. Its local frame is then
the one of the constituent solid, not the reflected frame Geant4 uses. The other solids without an
equivalent (the twisted and scaled solids, and the reflected solids used elsewhere, e.g. in a
boolean) are approximated by a [`Tessellated`](@ref) made from the polyhedron Geant4 uses to draw
them, with a warning, or replaced by [`NoShape`](@ref) with `tessellate=false`.

The materials keep their elements, isotopes, density, state, temperature, pressure and mean
excitation energy, so their radiation and interaction lengths are those of Geant4. The physical
volumes are expanded into placed daughters: `G4PVPlacement`; replicas along x, y and z, in phi and
in rho (of a `G4Tubs`); and parameterised volumes, with the transformation, solid and material that
the parameterisation computes for each copy (the copies with the same shape and material share
their volume).

Use [`world_volume`](@ref) to place a converted sub-volume in a world, and
[`close_geometry`](@ref) to navigate it.

## Geometry model and navigation

### Closing the geometry

The hierarchy of volumes is convenient to build a geometry, but not to navigate it: its objects have
different types, are referenced by pointers and cannot be moved to a GPU.
[`close_geometry`](@ref) converts it to a [`GeometryModel`](@ref):

- all the data is in arrays of plain (isbits) structures, referenced by indices: the model can be
  moved to a GPU with `Adapt.adapt`;
- the shapes are stored by type, and a shape function is called with [`shape_call`](@ref) through a
  generated `if` chain over the types instead of dynamic dispatch;
- boolean shapes, of any nesting, become flat CSG programs over primitive shapes, and long chains of
  unions become multi-unions;
- the daughters of volumes with many daughters are organized in a bounding volume hierarchy (BVH).

```julia
model = close_geometry(world)
model, index = close_geometry(world; with_index=true)   # index.volumes[i] is the Volume of volume i
```

### Navigating

A [`NavState`](@ref) is the position of a point in the hierarchy: the path of placements from the
world to the current volume, and the transformation from the global frame to the frame of the current
volume. It is immutable, so it can be kept in registers on a GPU.

- [`locate(model, point)`](@ref locate) gives the state of a global point (the deepest volume that
  contains it).
- [`compute_step(model, state, point, dir, step_limit)`](@ref compute_step) gives the distance to the
  next boundary along `dir` (or `step_limit`) and the state after crossing it.
- [`in_world(state)`](@ref in_world) is `false` once the point has left the world, and
  [`material_index(model, state)`](@ref material_index) gives the material of the current volume.

```julia
function track_length(model, point, dir)
    state = locate(model, point)
    length = zero(eltype(point))
    while in_world(state)
        step, state = compute_step(model, state, point, dir, typemax(eltype(point)))
        point += step * dir
        length += step
    end
    return length
end
```

After crossing a boundary, the new state is computed for the point pushed by
[`push_tolerance`](@ref) beyond it. Like Geant4, the navigator remembers the daughter that a step has
just left ("blocked" volume), to avoid re-entering it immediately because of rounding errors.

### GPUs

The navigator functions are plain Julia functions on isbits data, so they can be called from GPU
kernels. [KernelAbstractions.jl](https://github.com/JuliaGPU/KernelAbstractions.jl) gives kernels
that run on any GPU. [`xray`](@ref) is an example: it computes an X-ray image of a geometry (the mass
thickness along parallel rays, or the material budget in radiation or interaction lengths with
`quantity=:radlen` or `:nuclen`) on the CPU (with Julia threads) or on a GPU:

```julia
world = read_gdml("cms2018.gdml", Float32)
model = close_geometry(world)
u, v, image, nsteps = xray(model, 3, 1000)                                  # CPU
using Metal
u, v, image, nsteps = xray(model, 3, 1000; backend=MetalBackend())          # Apple GPU
```

Some GPU compilers (Apple's in particular) inline all the function calls of a kernel: the size of a
kernel grows with the number of shape types of the model and with the number of call sites of the
shape functions. This is why the model dispatches without recursion and the CSG programs are flat.

## Visualization

The drawing functions need a Makie backend (`GLMakie` for interactive windows, `CairoMakie` for
images). [`draw`](@ref) creates a figure with a shape or a volume hierarchy, and [`draw!`](@ref) adds it
to an existing `LScene`:

```julia
using GLMakie: GLMakie, Figure, LScene
draw(Torus{Float64}(1, 2, 10, 0, 3π/2))
fig = Figure(); scene = LScene(fig[1, 1])
draw!(scene, world; wireframe=true, maxlevel=3)
```

The volumes are colored by the mean atomic number of their material (the number of electrons per
atom, rounded, as in Geant4.jl: iron in red, copper in blue, silicon in yellow, water in silver,
...), and the volumes of gases and
vacuum (below 0.25 g/cm³) are not drawn; `colorby=:level` draws all the volumes with grey levels
by depth instead. The world volume itself is not drawn. Before drawing, the meshes of all the
volumes are merged into a single mesh with the colors at the vertices (each volume is meshed once,
whatever its number of placements): Makie draws large geometries, such as CMS, with a single plot,
and CairoMakie, which has no depth buffer, sorts all their triangles by depth. Other keyword
arguments go to Makie, e.g. `color=(:steelblue, 0.4)` for a single transparent color.

`clip=:xy` (or `:x`, `:y`, `:z`, `:xz`, `:yz`, `:xyz`) cuts away the region with positive
coordinates along these axes, to see the inside of a geometry: the volumes that cross the region
are drawn as their subtraction with a large box, computed with [`csg_mesh`](@ref).

Makie exports some names that are also Geom4hep shapes (`Box`, `Sphere`, ...): import only the Makie
names you need, as above, or qualify the shapes (`Geom4hep.Box`).

[`mesh(shape)`](@ref mesh) returns a `GeometryBasics.Mesh` of the surface of a shape, for other
visualization or export tools. [`shape_to_mesh(shape)`](@ref shape_to_mesh) returns a mesh of
triangles oriented outwards with normals at the vertices, smooth on the curved surfaces and sharp at
the edges, which is the one that `draw` uses.

## Benchmarks

[`benchmark_shape`](@ref) times the shape functions of a shape with the methodology of the VecGeom
shape benchmarks: the shape in a world box, points sampled in the box (half of them inside the shape)
and rays of which 80% hit the shape. [`vecgeom_suite`](@ref) has the setups of the VecGeom benchmark
programs for the shapes of Geom4hep. The script `examples/Benchmarks.jl` runs the suite and, given a
VecGeom build, runs the VecGeom programs with the same setups and compares the times:

```
julia --project=examples examples/Benchmarks.jl --vecgeom <vecgeom-build>/test/benchmark Polycone
```

With `--geant4` it also times the Geant4 solids of the same cases, made with Geant4.jl with the
Geant4 class of each case (`G4Orb`, `G4Para`, `G4Tet`, `G4GenericTrap`, `G4ExtrudedSolid`...). The
timing loops are in C++ (`examples/G4SolidBench.cc`, built at the first run with the headers and
libraries of `Geant4_jll`), with a virtual call of the solid per point, and get the same points and
directions as Geom4hep ([`benchmark_samples`](@ref)). The script also reports the cases where Geant4
and Geom4hep give different results at these points. Note that the safeties of some Geant4 solids
(`G4TessellatedSolid`, `G4MultiUnion`, `G4Tet`) are fast underestimates, so their times are not
comparable with the exact safeties of Geom4hep.
