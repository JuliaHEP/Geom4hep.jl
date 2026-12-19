# Public API

Documentation of the public interface of `Geom4hep.jl`.

## Index
```@index
Pages = ["api.md"]
```

## Points, vectors and transformations
```@docs
Point3
Vector3
Point2
Transformation3D
```

## Shapes
```@docs
AbstractShape
Box
Trd
Trap
Tube
Cone
CutTube
Sphere
EllipticalTube
Ellipsoid
EllipticalCone
Paraboloid
Hype
Torus
Polycone
Polyhedra
GenericPolycone
GenericPolyhedra
Para
Tessellated
TessFacet
ExtrudedSolid
GenericTrap
Tet
BooleanUnion
BooleanSubtraction
BooleanIntersection
MultiUnion
add_component!
NoShape
```

## Shape functions
```@docs
inside
distance_to_in
distance_to_out
safety_to_in
safety_to_out
normal
extent
capacity
surface
estimate_capacity
estimate_surface
tolerance
push_tolerance
```

## Materials
```@docs
AbstractMaterial
Isotope
Element
Material
nist_element
nist_material
nist_material_names
radiation_length
nuclear_interaction_length
electron_density
mean_excitation_energy
mass_fractions
atoms_per_volume
```

## Volumes
```@docs
Volume
PlacedVolume
place_daughter!
Assembly
world_volume
read_gdml
from_geant4
```

## Geometry model and navigation
```@docs
close_geometry
Geom4hep.recenter
GeometryModel
ShapeRef
shape_call
NavState
locate
compute_step
in_world
material_index
xray
```

## Visualization
```@docs
draw
draw!
draw_distance_to_in
draw_distance_to_out
mesh
shape_to_mesh
csg_mesh
```

## Benchmarks
```@docs
ShapeBenchmark
benchmark_shape
benchmark_samples
vecgeom_suite
```

## Units
```@docs
Geom4hep.Units
```
