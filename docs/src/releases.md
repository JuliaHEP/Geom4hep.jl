# Release Notes

## Unreleased
- New features:
    - `examples/Benchmarks.jl --geant4`: comparison of the shape benchmarks with the Geant4 solids
      (the Geant4 class of each case of `vecgeom_suite`, made with Geant4.jl), timed by C++ loops
      (`examples/G4SolidBench.cc`, built with `Geant4_jll`) with the same points and directions,
      and check of the agreement of the results. `benchmark_samples` returns the points and
      directions of the benchmarks of a shape.
- Fixes:
    - `Polycone`: a point on the plane between two sections could be in no section
      (`section_index` returned -2): the ends of the sections, recomputed from their centres and
      half-lengths, may differ by an ulp. Its `safety_to_in` could then be too large and its
      `distance_to_in` wrong. `section_index` now returns the first section whose top is not
      below the point.

## 0.3.2 - 14-12-2026
- Improvements:
    - Smaller stack per thread on GPUs. For the LHCb RICH1 optical photons of G4Examples.jl on a
      Tesla T4, together with changes in the tracer of the example, the stack goes from 6.9 to
      4.9 KB per thread, and the kernel takes 1.7–2.1 µs per photon instead of 3.1–4.0 µs:
        - `NavState{T,N}`: the path has the length of the depth of the volume hierarchy of the
          model (9 for the LHCb RICH1) instead of `MAX_NAV_DEPTH` (24). `close_geometry` computes
          the depth and stores it as `Val(N)` in the new `navdepth` field of `GeometryModel`
          (`nav_depth(model)`). `MAX_NAV_DEPTH` remains the largest depth supported.
        - The boolean shape functions that are not inlined take the model and the `FlatCSG`
          record separately, behind inlined wrappers with the same API, so they no longer copy
          the model (about 600 bytes on GPUs) at each call.
    - `NavState` and `GeometryModel` have a new type parameter (the depth of the navigation path).
      Only code that names these types with all their parameters needs to change.

## 0.3.1 - 09-12-2026
- New features:
    - `from_geant4` (extension `Geom4hepGeant4Ext`, with `using Geant4`): converts a Geant4
      geometry in memory, the world or a sub-volume (a physical or logical volume, or the name of a
      logical volume), into a Geom4hep volume hierarchy, with its solids, materials, placements,
      replicas and parameterised volumes. The reflected volumes (`G4ReflectedSolid`) are placed with
      a reflection; the other solids without an equivalent are approximated by a `Tessellated` from
      their Geant4 polyhedron.
    - `read_gdml` reads the `<scale>` (and `<scaleref>`) of a `<physvol>`: a reflection, placed with a
      rotation matrix of determinant -1 (it was ignored).
    - `Sphere` has an optional centre (keyword `center`), and `recenter(s)` moves the frame of a
      small segment of a large sphere onto the segment. `close_geometry` recenters such segments,
      and the boolean shapes far from their origin, adjusting the placements, daughters, CSG
      components, bounding boxes and BVHs. The `extent` of a sphere segment is tight in ϕ and θ.
    - `examples/GPUCheck.jl`: check of the CUDA path on NVIDIA GPUs, with X-ray images of CMS 2018,
      LHCb and a world with all the shapes, on the CPU and with CUDA, in Float32 and Float64
      (compile time, PTX size, times, differing pixels, and the registers, stack frame and spills of
      the kernel reported by ptxas).
- Fixes:
    - Float32 precision of segments of very large spheres: the flat mirrors of LHCb RICH1 (6 mm
      thick segments of spheres with radii of 0.6–2.7 km, whose frame origin is the centre) had
      their local coordinates rounded to 0.25 mm, and 7% of the optical photons were lost.
    - `Tube` `distance_to_out`: a direction along z with |dz| one ulp above 1 (from the rotations of
      placements) returned 0 from inside the tube; rays along z were stuck in the CMS endcaps until
      the step limit.
    - Metal: the `Torus` `distance_to_in` shortcut no longer adds an exit to the loop (Apple's Metal
      compiler ran out of memory on the X-ray kernel of the full CMS geometry), and `Tessellated`
      (and `Tet`, `GenericTrap`, `ExtrudedSolid`) compares the winding with `T(2π)`: the kernels
      did not compile on Metal (Float64 constant).
    - The composition of two `Transformation3D` multiplies the rotation matrices: the product of
      `RotMatrix` of Rotations.jl, which computes the third column as a cross product, lost the
      reflections.
    - `examples/cms2018.gdml`: fixed the union `MBSLPhiGas`, the overlaps of `MBWheel` and `MB`,
      and the world polycone.

## 0.3.0 - 02-12-2026
- Breaking changes:
    - The tree-based navigators are removed (`TrivialNavigator`, `BVHNavigator`, `NavigatorState`,
      `compute_step!`, `locate_global_point!`, `is_in_volume`, `current_volume`, ...): they could
      miss the boundaries of non-convex mother volumes. The navigator is the one of the flat model:
      `model = close_geometry(world)`, `locate(model, point)` and `compute_step(model, state, point,
      dir, step_limit)`, on CPUs and GPUs.
- New features:
    - GDML `multiUnion` (G4MultiUnion) is read as a `MultiUnion`: the nodes are placed as the second
      solid of a boolean (`G4Transform3D(R, position)`).
    - `vecgeom_suite`: the setups of the VecGeom benchmark programs for the new shapes: Para
      (Parallelepiped), EllipticalTube, Ellipsoid, EllipticalCone, Paraboloid, Hype, Tet, GenTrap
      (types 0, 1 and 2), Extruded and Tessellated (the tessellated sphere with 10 × 10 cells,
      `-ngrid 10`), 36 cases in all.
    - `draw` of volumes: the color of a volume is given by the mean atomic number of its material
      (electrons per atom, rounded), as in Geant4.jl, instead of its element with the largest mass
      fraction. The pure elements keep their colors; e.g. water is now silver (Z ≈ 3.3) and PbWO₄
      grey (Z ≈ 31).
    - `draw` and `draw!` of a volume: the keyword `daughters` selects the daughters that are drawn
      (a range, a vector or a single index), e.g. `draw(lhcb; daughters=1:10)` for a world with
      hundreds of daughters.
    - `EllipticalCone` (G4EllipticalCone, GDML `elcone`), `Paraboloid` (G4Paraboloid, GDML
      `paraboloid`) and `Hype` (G4Hype, GDML `hype`): solids bounded by quadric surfaces and z
      planes, also in the flat model (GPU). The distances are computed in the same way for the
      three, from the crossings of the quadrics (with the direction of the crossing, which handles
      the apex of the cone and the inner cone of a hyperboloid); the volumes, surfaces and safeties
      are those of Geant4, with the edge regions of the safety of `Hype` corrected, and a better
      `safety_to_out` for the paraboloid with a tip. As in Geant4, the stereo angles of `Hype` can
      be any angle (only their tangent squared matters). All the `elcone`, `paraboloid` and `hype`
      solids of the GDML files of Geant4 and VecGeom are read.
    - `GenericPolycone` (G4GenericPolycone, GDML `genericPolycone`) and `GenericPolyhedra` (G4Polyhedra
      with (r, z) corners, GDML `genericPolyhedra`): polycones and polyhedra given by the corners of
      their (r, z) profile, converted to z planes (with steps): `Polycone` and `Polyhedra` shapes. The
      profiles must have a single interval of r at each z.
    - `EllipticalTube` (G4EllipticalTube, GDML `eltube`) and `Ellipsoid` (G4Ellipsoid, GDML
      `ellipsoid`, with z cuts), with the algorithms of Geant4 11 (scaling to a cylinder or a
      sphere), also in the flat model (GPU). The human phantom of the Geant4 examples is read
      without unsupported shapes.
    - `Tessellated` shape (as G4TessellatedSolid): a closed surface of planar triangular facets,
      convex or not, oriented outwards when it is built, also in the flat model (GPU). `inside`
      uses the generalized winding number, the distances the crossings of the facets along the
      ray, and the safeties the exact distance to the facets.
    - `ExtrudedSolid` (G4ExtrudedSolid, GDML `xtru`), `GenericTrap` (G4GenericTrap, GDML `arb8`)
      and `Tet` (G4Tet, GDML `tet`), whose constructors build `Tessellated` shapes: exact for the
      extruded solids, the tetrahedra and the generic trapezoids with planar faces; the twisted
      faces are approximated by slices, with the exact volume. `Para` (G4Para, GDML `para`) builds a
      `Trap`. GDML `tessellated` is read as a `Tessellated` shape. Of the GDML files of Geant4, VecGeom and Geant4.jl, all the `xtru`, `arb8`, `para`,
      `tessellated` and `tet` solids are read (except a degenerate `arb8` with no volume, which is
      rejected).
    - GDML: the numeric attributes can be expressions, evaluated as in Geant4 with the
      `<constant>`, `<variable>`, `<quantity>` and `<expression>` of `<define>`, the units, `pi`,
      the arithmetic operators and the math functions (e.g. `deltaphi="2*(HALFPI+0.2*pi)"`).
- Performance:
    - Navigator (`compute_step`): the daughters are visited only if their bounding box is entered
      before the current step (first the distance to leave the current volume), in the BVH and in
      the linear scans, with the same results; the transformations of the hierarchy are composed
      without multiplying their identity parts; a branchless test of a point in a box. Tracks from
      the interaction point: LHCb 2.2× faster (Float64 8.96 → 4.0 s, Float32 9.5 → 4.3 s for 10000
      tracks), CMS 1.35× (4.19 → 3.1 s).
    - `MultiUnion`: a bounding volume hierarchy (BVH) over the components, used by all the
      functions (`distance_to_in` visits the nearer boxes first), as in VecGeom: in the VecGeom
      benchmark (100 boxes) `inside` 148 → 60 ns, `distance_to_in` 695 → 392 ns, `distance_to_out`
      993 → 302 ns, `safety_to_in` 382 → 249 ns, `safety_to_out` 380 → 156 ns. In the flat model the
      unions of components (MultiUnions and chains of unions) have their own BVH and fast paths:
      `inside` 422 → 47 ns, `distance_to_in` 2110 → 627 ns, `distance_to_out` 6371 → 316 ns. The flat
      BVH (FlatBVH.jl) is shared with the daughters of the volumes.
    - `distance_to_in` of `Box` (13.3 → 9 ns in the VecGeom benchmark, VecGeom 8.0 ns) and `Trd`
      (41 → 26.5 ns, VecGeom 31 ns), with the same results. Box: the slab interval and the checks by
      face in one pass. Trd: the early exit of VecGeom (beyond the z planes and moving away), a
      return at the first face entered, and the face intersections inlined (specialized).
    - `distance_to_in` of `Sphere` (balls and spherical shells: 29 → 16 ns in the VecGeom benchmark,
      `Orb` 25 → 13 ns) and `Torus` (539 → 154 ns, VecGeom 167 ns). Sphere: a path for the spheres
      without θ and ϕ cuts, from the two roots (the general one also checked each root again and
      computed a whole `distance_to_out` to reject grazing rays). Torus: entering through the outer
      surface, the search for the exit (only needed to reject grazing rays) is skipped when the
      curvature bound of the marching shows that the ray stays inside longer than the tolerance;
      same results.
    - Boolean shapes of the flat model (the navigation): the chains of subtractions A - B₁ - B₂ - ...
      (almost all the booleans of LHCb and most of CMS) have fast paths. `distance_to_in` steps from
      lower bounds of the entry (the entry into A, the exits of the Bᵢ containing the probe point)
      instead of all the boundaries of the components (1.2-2× faster), and `distance_to_out` is the
      first of the exit from A and the entries into the Bᵢ (as for two components before). The
      navigation of tracks in LHCb is 20% faster.
- Fixes:
    - Boolean shapes of the flat model: `safety_to_in` and `safety_to_out` were 0 (a valid but useless
      bound); they are now computed for the unions of components and the chains of subtractions.
    - `distance_to_in` of `Box` returns -1 for a point inside, as the other shapes (it returned `Inf`).
    - `distance_to_in` of `Sphere` returns -1 for a point inside, as the other shapes (it returned
      `Inf`). For balls and shells: a point on the surface moving outwards gets no entry (it got a
      negative distance), and in single precision a large shell is entered through its outer
      sphere (the entry could be missed, and the exit of the hole returned).
    - `inside` of `Trd`: the tolerance band of the faces was not measured along their normals (it was
      narrower by a factor of about 2z for the faces along z), so points within the tolerance of a face
      could be inside, while `distance_to_out` from them was 0.
    - Boolean shapes of the flat model: `distance_to_in` from a point on a boundary inside the shape
      (e.g. on the exit surface of a subtracted solid) found no entry.
    - GDML: the rotation of the second solid of a boolean was inverted. As in Geant4, it is the
      rotation of the solid (`G4Transform3D(R, position)`), while the one of a `physvol` is its
      inverse (`G4Transform3D(R.inverse(), position)`); they were read in the same way. All the
      booleans with a rotated operand were wrong (e.g. 466 of the 915 booleans of LHCb, among them
      the coils of the magnet, and 98 of the 553 of CMS).
    - Shapes with ϕ sectors (`Tube`, `Cone`, `Polycone`): `safety_to_in` could overestimate the
      distance (e.g. the distance to the axis for a point in the ϕ range outside `rmax`), and in
      the concave sectors (Δϕ > π) `distance_to_in` could miss the entry through a ϕ face. The
      faces of the ϕ range are now treated as half-planes.
    - `Cone`: `distance_to_in` and `distance_to_out` could miss the conical surface for the rays
      steeper than the surface (e.g. close to the axis, near a tip): the two roots of the
      quadratic equation are now ordered and checked for the direction of the crossing, the
      "moving away" shortcut takes the slope into account, and the root is refined for the
      rays close to tangent in single precision. This also fixes `Polycone.distance_to_in` for the
      sections with a tip.
    - `Polycone.inside` at the plane between two sections: the points on a ϕ face or a lateral
      surface are on the surface (they were inside).
    - GDML: a boolean solid with an operand that is not supported (e.g. a union with an `eltube`)
      made `read_gdml` fail; it is now reduced to its valid operand, with a warning.
      `BooleanUnion` and `BooleanSubtraction` with a `NoShape` operand return the other operand.
    - GDML: the attributes that are missing are 0, as in Geant4 (e.g. a `<position>` with only
      `x`, or a `<tube>` without `rmin` or `startphi`), and the default `deltaphi` of a `<torus>` is
      2π in any angle unit.
    - GDML: files with the root element of the Geant4 extensions (`<gdml_simple_extension>`) are
      read, `<loop>` is ignored with a warning, and the references to undefined solids, volumes,
      positions and rotations give a clear error.

## 0.2.0 - 30-11-2026
- New features:
    - Materials as in Geant4 (G4Isotope, G4Element, G4Material): elements by Z and molar mass (with
      the natural isotopes) or by isotopes, materials of a single element, compounds by number of
      atoms (`atoms=[H => 2, O => 1]`) and mixtures of elements and materials by mass fractions
      (`fractions=[...]`), with state, temperature and pressure. The derived quantities are computed
      as in Geant4: `radiation_length` (Tsai), `nuclear_interaction_length`, `electron_density`,
      `mean_excitation_energy`, `mass_fractions` and `atoms_per_volume` ([#27](https://github.com/JuliaHEP/Geom4hep.jl/pull/27)).
    - NIST data of Geant4 11.3 (generated by `utils/generate_nist_data.py`): `nist_element` (the
      elements with their natural isotopes) and `nist_material` (the `G4_<symbol>` materials of the
      elements and a selection of compounds and HEP materials, e.g. `G4_WATER`, `G4_AIR`,
      `G4_PbWO4`, `G4_Galactic`) ([#27](https://github.com/JuliaHEP/Geom4hep.jl/pull/27)).
    - `Geom4hep.Units`: units of mass, amount, density, energy, temperature and pressure (with
      densities in g/cm³), and the physical constants of CLHEP used for the materials ([#27](https://github.com/JuliaHEP/Geom4hep.jl/pull/27)).
    - GDML: the materials are read completely, with units: elements by Z or by isotopes, materials
      of a single element, `<composite>`, `<fraction>` of elements and materials, `<T>`, `<P>`,
      `<MEE>` and the references to `<quantity>`, and the NIST elements and materials referenced
      but not defined in the file ([#27](https://github.com/JuliaHEP/Geom4hep.jl/pull/27)).
    - `xray(...; quantity=:radlen)` and `quantity=:nuclen`: images of the material budget in
      radiation or nuclear interaction lengths. The flat model (`FlatMaterial`) carries the
      radiation and interaction lengths and the electron density ([#27](https://github.com/JuliaHEP/Geom4hep.jl/pull/27)).
    - `draw` of volumes: the volumes are colored by the dominant element of their material (as in
      Geant4.jl), and the volumes of gases and vacuum are not drawn (`colorby=:level` for the grey
      levels by depth). The meshes of all the volumes are merged into a single mesh with colors at
      the vertices, and each volume is meshed once: large geometries are drawn with a single Makie
      plot, with the triangles sorted by depth in CairoMakie ([#28](https://github.com/JuliaHEP/Geom4hep.jl/pull/28)).
    - `draw(volume; clip=:xy)` (or `:x`, `:y`, `:z`, `:xz`, `:yz`, `:xyz`) cuts away the region
      with positive coordinates along these axes to see the inside of the geometry (as in
      Geant4.jl) ([#28](https://github.com/JuliaHEP/Geom4hep.jl/pull/28)).
    - GDML Rendering example: the CMS and LHCb detectors rendered with GLMakie (colors by material,
      clipping), as the GDML rendering examples of Geant4.jl. The LHCb GDML file is downloaded from
      the repository of Geant4.jl ([#28](https://github.com/JuliaHEP/Geom4hep.jl/pull/28)).
- Fixes:
    - `Sphere`: θ₀ + Δθ beyond π is up to π, as in G4Sphere (the GDML file of LHCb has spheres with
      θ₀ + Δθ = π + 7e-8) ([#28](https://github.com/JuliaHEP/Geom4hep.jl/pull/28)).
    - Meshes of the frusta with steep faces (e.g. a `Trd` with a square base much larger than its
      top): the base was oriented inwards, and the boolean shapes with them were wrong. The
      triangles are now oriented by the normal of the shape at their centroid ([#28](https://github.com/JuliaHEP/Geom4hep.jl/pull/28)).
    - The elements read from GDML without a `formula` take the symbol of the NIST data ([#28](https://github.com/JuliaHEP/Geom4hep.jl/pull/28)).
    - Meshes of `Polycone` and `Polyhedra` with changes of radius between sections: the mesh was
      the union of the closed meshes of the sections, with overlapping caps, and the boolean
      operations on it (`clip` of `draw`) gave spurious faces. The mesh is now the surface of
      revolution of the profile of the shape, closed also for ϕ sectors. The points are computed in
      double precision, and oriented outwards by construction (the orientation with the normals of
      the shape failed for thin walls, e.g. the bellows of the LHCb beam pipe, and for sectors in
      single precision, and the booleans with them were wrong)
      ([#28](https://github.com/JuliaHEP/Geom4hep.jl/pull/28)).
- Breaking changes:
    - `Isotope{T}(name, Z, N, A)` takes `Z` before `N` (as G4Isotope), and the molar mass is the
      field `A` (was `Amass`).
    - `Element` and `Material` have new constructors and fields: `composition` is replaced by
      `isotopes`/`abundances` and `elements`/`massfractions`, `state` is a `Symbol`, and the
      `Material` keyword arguments `mass` and `composition` are removed (`Material{T}(name;
      density=...)` still makes a material with only a density) ([#27](https://github.com/JuliaHEP/Geom4hep.jl/pull/27)).

## 0.1.1 - 25-11-2026
- New features:
    - `shape_to_mesh`: mesh of a shape with normals at the vertices, used by `draw` for smooth
      shading of curved surfaces and sharp edges
      ([#24](https://github.com/JuliaHEP/Geom4hep.jl/pull/24)).
    - `csg_mesh`: mesh of the boolean shapes (and `MultiUnion`) computed with boolean operations on
      the meshes of their operands (BSP trees, as csg.js and ROOT). The result is a closed mesh,
      with the coplanar fragments merged. Used by `mesh` and `draw` for the boolean shapes and
      `MultiUnion`, which were drawn before as the overlay of their operands
      ([#25](https://github.com/JuliaHEP/Geom4hep.jl/pull/25)).
    - RoundCube example: the cube with rounded edges and corners of the Geant4.jl UserLib example,
      built from boolean shapes, with the translation of the Geant4 transformations
      ([#21](https://github.com/JuliaHEP/Geom4hep.jl/pull/21)). The Shapes and RoundCube examples
      draw the boolean shapes ([#25](https://github.com/JuliaHEP/Geom4hep.jl/pull/25)).
- Changes:
    - `draw` and `draw!` pass the extra keyword arguments to the Makie plotting functions, e.g.
      `draw(shape; color=:blue)` or `draw(shape; wireframe=true, linewidth=2)`
      ([#26](https://github.com/JuliaHEP/Geom4hep.jl/pull/26)).
- Fixes:
    - Boolean shapes: `inside` and `normal` at the points on the surface of both operands (seams of
      unions, edges where the cut of a subtraction meets the surface), and the quick bounding box
      checks for the points on the surface of an operand
      ([#21](https://github.com/JuliaHEP/Geom4hep.jl/pull/21)).
- Maintenance:
    - `[compat]` entries for the docs environment (CompatHelper:
      [#18](https://github.com/JuliaHEP/Geom4hep.jl/pull/18),
      [#19](https://github.com/JuliaHEP/Geom4hep.jl/pull/19),
      [#20](https://github.com/JuliaHEP/Geom4hep.jl/pull/20),
      [#23](https://github.com/JuliaHEP/Geom4hep.jl/pull/23)).

## 0.1.0 - 19-11-2026
- New features:
    - Shapes: `Sphere` (with ϕ and θ segments, also GDML `orb`)
      ([#9](https://github.com/JuliaHEP/Geom4hep.jl/pull/9)), `Polyhedra`
      ([#10](https://github.com/JuliaHEP/Geom4hep.jl/pull/10)) and `Torus`
      ([#12](https://github.com/JuliaHEP/Geom4hep.jl/pull/12)), and the mesh of all the shapes for
      drawing.
    - Flat geometry model (`close_geometry`) and navigator (`locate`, `compute_step`) shared by CPUs
      and GPUs (KernelAbstractions), with boolean shapes as flat CSG programs and BVHs for the
      daughters of volumes. `xray` images on CPUs and GPUs
      ([#8](https://github.com/JuliaHEP/Geom4hep.jl/pull/8)).
    - Single precision (`Float32`) support, needed by Apple GPUs
      ([#7](https://github.com/JuliaHEP/Geom4hep.jl/pull/7),
      [#8](https://github.com/JuliaHEP/Geom4hep.jl/pull/8)).
    - Shape benchmarks with the methodology of VecGeom (`benchmark_shape`, `vecgeom_suite`) and
      comparison with VecGeom ([#14](https://github.com/JuliaHEP/Geom4hep.jl/pull/14)).
    - Documentation with Documenter and Literate examples
      ([#15](https://github.com/JuliaHEP/Geom4hep.jl/pull/15)).
- Changes:
    - `snake_case` API (`distance_to_in`, `read_gdml`, `world_volume`, ...) and own point and vector
      types (`Point3`, `Vector3`) ([#7](https://github.com/JuliaHEP/Geom4hep.jl/pull/7)).
    - Drawing functions moved to a Makie package extension
      ([#7](https://github.com/JuliaHEP/Geom4hep.jl/pull/7)).
    - Repository moved to the JuliaHEP organization
      ([#16](https://github.com/JuliaHEP/Geom4hep.jl/pull/16)), and prepared for registration in
      the General registry: license, TagBot and CompatHelper
      ([#17](https://github.com/JuliaHEP/Geom4hep.jl/pull/17)).
- Fixes:
    - Many fixes of the shape functions at surfaces and for grazing rays
      ([#7](https://github.com/JuliaHEP/Geom4hep.jl/pull/7),
      [#8](https://github.com/JuliaHEP/Geom4hep.jl/pull/8),
      [#9](https://github.com/JuliaHEP/Geom4hep.jl/pull/9)).
    - Navigator: the X-ray kernel of the full CMS geometry compiles again on Metal
      ([#11](https://github.com/JuliaHEP/Geom4hep.jl/pull/11)).
    - `Trap` with a face that has an edge of zero length (CMS TEC module frames)
      ([#13](https://github.com/JuliaHEP/Geom4hep.jl/pull/13)).
