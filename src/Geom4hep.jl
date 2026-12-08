module Geom4hep

export Point3, Point2, Vector3, Vector2, nonzero
export AbstractShape, AbstractMaterial
export Shape, NoShape, Box, Trd, Tube, Wedge, is_inside, is_outside, Cone, Polycone, Polyhedra, Torus, nz, nsections, section_index
export CutTube, Plane, Trap, Sphere, Para, GenericPolycone, GenericPolyhedra, EllipticalTube, Ellipsoid, EllipticalCone, Paraboloid, Hype, Tessellated, TessFacet, ExtrudedSolid, GenericTrap, Tet, BooleanUnion, BooleanIntersection, BooleanSubtraction, MultiUnion, add_component!, ncomponents
export getindex, capacity, surface, estimate_capacity, estimate_surface, extent, normal, distance_to_out,  distance_to_in, inside, safety_to_out, safety_to_in
export Material, Isotope, Element, nist_element, nist_material, nist_material_names
export radiation_length, nuclear_interaction_length, electron_density, mean_excitation_energy, mass_fractions, atoms_per_volume
export Transformation3D, RotMatrix3, RotXYZ, one, isone, transform, hasrotation, hastranslation, inv, lmul!
export PlacedVolume, Volume, Assembly, place_daughter!, draw, draw!, draw_distance_to_in, draw_distance_to_out, world_volume, children
export AABB, area, volume, BVHParam, build_bvh, BVH, pvolindices
export tolerance, push_tolerance
export read_gdml, from_geant4
export GeometryModel, ShapeRef, close_geometry, shape_call
export NavState, locate, compute_step, in_world, material_index, xray
export coordinates, faces, normals, mesh, shape_to_mesh, csg_mesh

using StaticArrays, LinearAlgebra, Rotations, AbstractTrees, DataStructures
using Adapt
using KernelAbstractions
using GeometryBasics: GeometryBasics, Mesh, mesh, coordinates, faces, normals, TriangleFace, QuadFace
include("Units.jl")
include("Vectors.jl")
include("BasicTypes.jl")
include("Transformation3D.jl")
include("BoundingBox.jl")
include("FlatBVH.jl")
#---Shapes (order matters: helpers first, Boolean last)
include("shapes/Wedge.jl")
include("shapes/Plane.jl")
include("shapes/Trd.jl")
include("shapes/Box.jl")
include("shapes/Tube.jl")
include("shapes/Cone.jl")
include("shapes/Polycone.jl")
include("shapes/Polyhedra.jl")
include("shapes/GenericPolycone.jl")
include("shapes/Torus.jl")
include("shapes/CutTube.jl")
include("shapes/Trap.jl")
include("shapes/Sphere.jl")
include("shapes/Tessellated.jl")
include("shapes/Ellipsoid.jl")
include("shapes/Quadrics.jl")
include("shapes/NoShape.jl")
include("shapes/Boolean.jl")
include("shapes/MultiUnion.jl")
include("ShapeMesh.jl")
include("MeshCSG.jl")
include("Materials.jl")
include("Volume.jl")
include("BVH.jl")
include("model/GeometryModel.jl")
include("model/CSG.jl")
include("model/CloseGeometry.jl")
include("navigation/Navigator.jl")
include("navigation/XRay.jl")
include("GDML.jl")
include("Benchmark.jl")

#---Functions implemented in package extensions (see ext/)------------------------------------------
"""
    draw(object; kwargs...)

Draw a shape, volume hierarchy or BVH in a new figure. Requires a Makie backend (e.g.
`using GLMakie`). The keyword arguments are:
- `wireframe=false`: draw the edges of the faces instead of the surfaces (shapes and volumes);
- `bvh=false` and `maxlevel=999`: draw the bounding boxes of the daughters, and the depth of the
  volume hierarchy to draw (volumes);
- `daughters=:` (volumes): the daughters of the volume that are drawn, given by their indices in
  `vol.daughters` (a range, a vector or a single index), e.g. `draw(lhcb; daughters=1:10)` draws
  the first 10 daughters of a world with hundreds of them, and their hierarchies;
- `colorby=:material` (volumes, `:level` with `wireframe=true`): the color of the volumes is given
  by the mean atomic number of their material (electrons per atom, rounded), as in Geant4.jl
  (e.g. iron in red, copper in blue, silicon in yellow, water in silver), and the volumes of
  materials lighter than 0.25 g/cm³ (gases, vacuum) are not drawn; materials with only a density
  are grey. With `colorby=:level`, all the volumes are drawn with grey levels by depth;
- `clip=:none` (volumes): `:x`, `:y`, `:z`, `:xy`, `:xz`, `:yz` or `:xyz` cuts away the region of
  the world with positive coordinates along these axes (e.g. the quadrant x > 0, y > 0 for `:xy`),
  to see the inside of the geometry: the volumes that cross it are drawn as their subtraction with
  a box (with [`csg_mesh`](@ref)), and the ones inside it are not drawn;
- any other keyword argument is passed to the Makie plotting function (`mesh!`, `wireframe!` or
  `linesegments!`), and overrides the defaults, e.g. `draw(shape; color=:blue)`,
  `draw(shape; color=(:red, 0.5))` or `draw(shape; wireframe=true, linewidth=2)`.

The world volume itself is not drawn. The meshes of all the volumes are merged into a single mesh
with the colors at the vertices (each volume is meshed once, whatever its number of placements),
so that Makie draws large hierarchies with a single plot.
"""
function draw end
"""
    draw!(scene, object; kwargs...)

Draw a shape, volume hierarchy, AABB or BVH into an existing `LScene`. Requires a Makie backend.
The keyword arguments are as for [`draw`](@ref).
"""
function draw! end
"""
    draw_distance_to_in(shape, npoints)

Figure with the points where random rays from outside `shape` enter it (a test of
[`distance_to_in`](@ref)). Requires a Makie backend.
"""
function draw_distance_to_in end
"""
    draw_distance_to_out(shape, npoints)

Figure with the points where random rays from inside `shape` leave it (a test of
[`distance_to_out`](@ref)). Requires a Makie backend.
"""
function draw_distance_to_out end

"""
    from_geant4(volume, T=Float64; tessellate=true) -> Volume{T}

Convert a Geant4 geometry into a Geom4hep one, with floating point type `T`. Requires Geant4.jl
(`using Geant4`). `volume` is the top volume of the hierarchy to convert:
- a physical volume (`G4VPhysicalVolume` or a pointer to it), e.g. the world volume
  `Geant4.GetWorldVolume()` of an initialized application, or a volume deeper in the hierarchy;
  its own placement is ignored;
- a logical volume (`G4LogicalVolume` or a pointer to it);
- the name of a logical volume, looked up in the `G4LogicalVolumeStore`.

The solids, materials (with their elements and isotopes) and logical volumes are converted once
and shared as in Geant4. Placements, replicas (along x, y, z and phi, and in rho for a `G4Tubs`)
and parameterised volumes are expanded into placed daughters. The reflected volumes (with a
`G4ReflectedSolid`, from `G4ReflectionFactory`) are converted as the volume of the constituent solid
placed with a reflection (a rotation matrix with determinant -1), as [`read_gdml`](@ref) reads a
GDML `<physvol>` with a `<scale>`. The other Geant4 solids without a Geom4hep equivalent (e.g. the
twisted and scaled solids) are replaced, with a warning, by a [`Tessellated`](@ref) approximation
built from the polyhedron Geant4 uses to draw them, or by a [`NoShape`](@ref) with
`tessellate=false`. Use [`world_volume`](@ref) to place a sub-volume in a world for the
navigation.
"""
function from_geant4 end

end # module
