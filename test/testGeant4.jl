# Conversion of Geant4 geometries (Geom4hepGeant4Ext): the shapes are compared with the Geant4 solids
# (G4VSolid::Inside) at random points, and the volume hierarchy with G4Navigator. In a module, so that
# the names exported by Geant4 (e.g. kInside, kOutside) do not clash with Geom4hep's in the other tests.
module TestGeant4
using Test, Geom4hep
using Geant4
using Geant4.SystemOfUnits: deg, GeV
using Geom4hep: kInside, kSurface, extent
using LinearAlgebra: det

const G4P = G4ThreeVector
const G4Rot = G4RotationMatrix
const g4keep = Any[]                          # Geant4 objects that Julia must not delete
g4k(x) = (push!(g4keep, x); x)

# Shape of a solid, converted through a logical volume (given the pointer, so that the solid is
# still owned by Julia and can be used after)
function g4shape(solid, ::Type{T}=Float64) where T
    vol = from_geant4(g4k(G4LogicalVolume(CxxPtr(g4k(solid)), CxxPtr(FindOrBuildMaterial(G4NistManager!Instance(), "G4_AIR")),
                                          "G4T_" * String(GetName(solid)))), T)
    vol.shape
end

# Number of random points around the shape where Geant4 and Geom4hep disagree (inside or outside,
# the points on a surface for either are skipped)
function g4mismatches(solid, shape; n=2000)
    lo, hi = extent(shape)
    lo, hi = lo - (hi - lo) * 0.1, hi + (hi - lo) * 0.1
    count(1:n) do _
        p = lo + (hi - lo) .* rand(3)
        g = Int(Inside(solid, G4P(p...)))     # kOutside, kSurface, kInside = 0, 1, 2
        h = inside(shape, Point3{Float64}(p...))
        g != 1 && h != kSurface && (g == 2) != (h == kInside)
    end
end

g4v2(ps) = (v = StdVector{CLHEP!Hep2Vector}(); for (a, b) in ps push!(v, CLHEP!Hep2Vector(a, b)) end; v)

@testset "Geant4" verbose = true begin
    @testset "Solids" begin
        box1, tub1 = g4k(G4Box("G4T_box1", 10, 10, 10)), g4k(G4Tubs("G4T_tub1", 0, 7, 11, 0, 2π))
        tsol = G4TessellatedSolid("G4T_tess")
        p0, p1, p2, p3, p4, apex = G4P(0,0,0), G4P(-10,-10,0), G4P(10,-10,0), G4P(10,10,0), G4P(-10,10,0), G4P(0,0,30)
        for (a, b, c) in ((p1,p0,p2), (p2,p0,p3), (p3,p0,p4), (p4,p0,p1), (p1,p2,apex), (p2,p3,apex), (p3,p4,apex), (p4,p1,apex))
            AddFacet(tsol, move!(G4TriangularFacet(a, b, c, ABSOLUTE)))
        end
        SetSolidClosed(tsol, true)
        mu = G4MultiUnion("G4T_mu")
        AddNode(mu, box1, G4Transform3D(G4Rot(0.3, 0.2, 0.1), G4P(1, 2, 3)))
        AddNode(mu, tub1, G4Transform3D(G4Rot(0, π/2, 0), G4P(15, 0, 0)))
        Voxelize(mu)
        solids = [
            G4Box("G4T_box", 2, 3, 4) => Box,
            G4Tubs("G4T_tubs", 5, 10, 10, 0, 2π/3) => Tube,
            G4CutTubs("G4T_ctubs", 12, 20, 20, 0, 3π/2, G4P(0, -0.7, -0.71), G4P(0.7, 0, 0.71)) => CutTube,
            G4Cons("G4T_cons", 5, 10, 20, 25, 40, 0, 3π/4) => Cone,
            G4Para("G4T_para", 20, 30, 30, 0.2, π/4, π/6) => Trap,
            G4Trd("G4T_trd", 10, 5, 10, 5, 5) => Trd,
            G4Trap("G4T_trap", 60, 20deg, 5deg, 40, 30, 40, 10deg, 16, 10, 14, 10deg) => Trap,
            G4Sphere("G4T_sphere", 7, 10, 0, π/2, π/4, π/2) => Sphere,
            G4Orb("G4T_orb", 10) => Sphere,
            G4Torus("G4T_torus", 40, 60, 200, 0, π/2) => Torus,
            G4Hype("G4T_hype", 5, 10, 0.2, 0.3, 20) => Hype,
            G4Polycone("G4T_pcon", π/4, 3π/2, 9, [5., 7., 9., 11., 25., 27., 29., 31., 37.], zeros(9),
                       [0., 10., 10., 5., 5., 10., 10., 2., 2.]) => Polycone,
            G4GenericPolycone("G4T_gpcon", 0, π, 4, [5., 10., 10., 5.], [0., 10., 20., 30.]) => Polycone,
            G4Polyhedra("G4T_pgon", -π/4, 5π/4, 3, 7, [0., 5., 8., 13., 30., 32., 35.], zeros(7),
                        [0., 15., 15., 4., 4., 10., 10.]) => Polyhedra,
            G4Polyhedra("G4T_pgon2", 0, 2π, 6, 3, [-10., 0., 10.], [2., 3., 2.], [10., 12., 8.]) => Polyhedra,
            G4Polyhedra("G4T_rzpgon", 0, 2π, 5, 4, [5., 10., 10., 5.], [0., 10., 20., 30.]) => Polyhedra,
            G4EllipticalTube("G4T_etube", 5., 10., 20.) => EllipticalTube,
            G4Ellipsoid("G4T_ellipsoid", 10., 20., 50., -10., 40.) => Ellipsoid,
            G4EllipticalCone("G4T_econe", 0.5, 0.3, 20., 10.) => EllipticalCone,
            G4Paraboloid("G4T_paraboloid", 20., 5., 15.) => Paraboloid,
            G4Tet("G4T_tet", G4P(0, 0, 0), G4P(10, 0, 0), G4P(0, 10, 0), G4P(0, 0, 10)) => Tessellated,
            G4GenericTrap("G4T_gtrap", 10., g4v2([(-3,-3), (-3,3), (3,3), (3,-3), (-2,-2), (-2,2), (2,2), (2,-2)])) => Tessellated,
            G4ExtrudedSolid("G4T_xtru", g4v2([(-10,-10), (-10,10), (0,3), (10,10), (10,-10)]), 20.,
                            CLHEP!Hep2Vector(1, 2), 1.0, CLHEP!Hep2Vector(0, 0), 0.5) => Tessellated,
            tsol => Tessellated,
            mu => MultiUnion,
            G4SubtractionSolid("G4T_sub", CxxPtr(box1), CxxPtr(tub1)) => BooleanSubtraction,
            G4IntersectionSolid("G4T_inter", CxxPtr(box1), CxxPtr(box1), G4Transform3D(G4Rot(π/4, 0.3, 0), G4P(2, 3, 4))) => BooleanIntersection,
            G4UnionSolid("G4T_union", CxxPtr(tub1), CxxPtr(box1), G4Transform3D(G4Rot(0, π/3, 0.2), G4P(5, 10, 1))) => BooleanUnion,
            G4SubtractionSolid("G4T_sub2", CxxPtr(box1), CxxPtr(tub1), CxxPtr(g4k(G4Rot(0.3, 0.5, 0.7))), G4P(3, -2, 1)) => BooleanSubtraction,
        ]
        for (solid, S) in solids
            shape = g4shape(solid)
            @test shape isa S
            @test g4mismatches(solid, shape) == 0
        end
        # Float32
        @test g4shape(G4Polycone("G4T_pcon32", 0, 2π, 3, [-10., 0., 10.], [0., 1., 0.], [5., 8., 6.]), Float32) isa Polycone{Float32}
        # a solid without a Geom4hep equivalent: approximated by Tessellated (or NoShape)
        twb = G4TwistedBox("G4T_twbox", 30deg, 10, 10, 10)
        @test (@test_logs (:warn, r"approximated by Tessellated") g4shape(twb)) isa Tessellated
        lv = g4k(G4LogicalVolume(G4TwistedBox("G4T_twbox2", 30deg, 10, 10, 10), FindOrBuildMaterial(G4NistManager!Instance(), "G4_AIR"), "G4T_twbox2"))
        @test (@test_logs (:warn, r"replaced by NoShape") from_geant4(lv; tessellate=false)).shape isa NoShape
    end

    @testset "Materials" begin
        nist = G4NistManager!Instance()
        for name in ("G4_WATER", "G4_Fe", "G4_AIR", "G4_PbWO4", "G4_lAr")
            m = FindOrBuildMaterial(nist, name)
            gm = from_geant4(g4k(G4LogicalVolume(g4k(G4Box("G4T_m" * name, 1, 1, 1)), m, "G4T_m" * name))).material
            @test gm.name == name
            @test radiation_length(gm) ≈ GetRadlen(m) rtol = 1e-9
            @test nuclear_interaction_length(gm) ≈ GetNuclearInterLength(m) rtol = 1e-9
            @test electron_density(gm) ≈ GetElectronDensity(m) rtol = 1e-9
            @test mean_excitation_energy(gm) ≈ GetMeanExcitationEnergy(GetIonisation(m)[]) rtol = 1e-9
        end
    end

    @testset "Volumes" begin
        # placements, replicas along z, phi and rho, and parameterised volumes
        nist = G4NistManager!Instance()
        air, fe, pb = FindOrBuildMaterial(nist, "G4_AIR"), FindOrBuildMaterial(nist, "G4_Fe"), FindOrBuildMaterial(nist, "G4_Pb")
        water, si = FindOrBuildMaterial(nist, "G4_WATER"), FindOrBuildMaterial(nist, "G4_Si")
        lv(solid, mat, name) = g4k(G4LogicalVolume(g4k(solid), mat, name))
        place(rot, pos, l, name, mother) = g4k(G4PVPlacement(rot, pos, l, name, mother, false, 0))
        function construct(_)
            worldLV = lv(G4Box("G4T_World", 100, 100, 100), air, "G4T_World")
            envLV = lv(G4Box("G4T_Env", 20, 15, 10), water, "G4T_Env")
            place(G4Rot(0.4, 0, 0), G4P(6, 2, 0), lv(G4Tubs("G4T_In", 0, 5, 8, 0, 2π), fe, "G4T_In"), "G4T_In", envLV)
            place(nothing, G4P(-10, -5, 0), lv(G4Orb("G4T_O", 3), pb, "G4T_O"), "G4T_O", envLV)
            place(G4Rot(0.3, 0.6, 0.9), G4P(40, 40, 40), envLV, "G4T_Env1", worldLV)
            place(G4Rot(-0.5, 0.2, 0), G4P(-40, 40, -40), envLV, "G4T_Env2", worldLV)
            calLV = lv(G4Box("G4T_Cal", 20, 20, 30), air, "G4T_Cal")
            layLV = lv(G4Box("G4T_Layer", 20, 20, 3), pb, "G4T_Layer")
            g4k(G4PVReplica("G4T_Layer", layLV, calLV, kZAxis, 10, 6.0))
            place(nothing, G4P(0, 0, 1.5), lv(G4Box("G4T_Abs", 20, 20, 1), si, "G4T_Abs"), "G4T_Abs", layLV)
            place(nothing, G4P(40, -40, 0), calLV, "G4T_Cal", worldLV)
            cylLV = lv(G4Tubs("G4T_Cyl", 0, 30, 20, 0.3, 6π/4), air, "G4T_Cyl")
            secLV = lv(G4Tubs("G4T_Sector", 0, 30, 20, -π/8, π/4), fe, "G4T_Sector")
            g4k(G4PVReplica("G4T_Sector", CxxPtr(secLV), CxxPtr(cylLV), kPhi, 6, π/4, 0.3))
            place(nothing, G4P(20, 3, 0), lv(G4Box("G4T_Tag", 3, 1, 5), pb, "G4T_Tag"), "G4T_Tag", secLV)
            place(G4Rot(0, π/2, 0), G4P(-50, -50, 0), cylLV, "G4T_Cyl", worldLV)
            shLV = lv(G4Tubs("G4T_Shells", 5, 25, 10, 0, 2π), air, "G4T_Shells")
            g4k(G4PVReplica("G4T_Shell", CxxPtr(lv(G4Tubs("G4T_Shell", 5, 9, 10, 0, 2π), si, "G4T_Shell")), CxxPtr(shLV), kRho, 5, 4.0, 5.0))
            place(nothing, G4P(-50, 50, 50), shLV, "G4T_Shells", worldLV)
            pmLV = lv(G4Box("G4T_ParamMother", 30, 10, 10), air, "G4T_ParamMother")
            cellLV = lv(G4Box("G4T_Cell", 4, 4, 4), water, "G4T_Cell")
            xpos = [-24., -12., 0., 12., 24.]
            ptransform(copyNo, pv, xpos) = (SetTranslation(pv, G4P(xpos[copyNo+1], 0, 3 * (copyNo - 2) / 2)); nothing)
            g4k(G4PVParameterised("G4T_Cell", cellLV, pmLV, kXAxis, length(xpos), ptransform; data=xpos))
            place(G4Rot(0.2, 0, 0), G4P(0, 0, 0), pmLV, "G4T_ParamMother", worldLV)
            place(nothing, G4P(0, 0, 0), worldLV, "G4T_World", nothing)
        end
        @eval struct G4TDetector <: G4JLDetector end
        @eval Geant4.getConstructor(::G4TDetector) = $construct
        # one event closes the geometry (the voxels that G4Navigator needs for replicas)
        app = G4JLApplication(; detector=G4TDetector(), physics_type=QBBC, nthreads=0,
                              generator=G4JLGunGenerator(particle="geantino", energy=1GeV, direction=G4P(0, 0, 1), position=G4P(0, 0, 0)))
        configure(app); initialize(app); beamOn(app, 1)
        g4world = Geant4.GetWorldVolume()
        world = from_geant4(g4world)
        @test world.label == "G4T_World"
        @test [(d.volume.label, length(d.volume.daughters)) for d in world.daughters] ==
              [("G4T_Env", 2), ("G4T_Env", 2), ("G4T_Cal", 10), ("G4T_Cyl", 6), ("G4T_Shells", 5), ("G4T_ParamMother", 5)]
        @test world[1] === world[2]                                  # the logical volumes are shared
        @test world.daughters[1].volume.material.name == "G4_WATER"

        # the volume and the local point of random points, with G4Navigator
        function locate(vol, p)
            for d in vol.daughters
                q = d.transformation * p
                inside(d.volume.shape, q) == kInside && return locate(d.volume, q)
            end
            vol, p
        end
        nav = G4Navigator()
        SetWorldVolume(nav, CxxPtr(g4world))
        nbad, seen = 0, Set{String}()
        for i in 1:20000
            # every other point near the small parameterised cells (5 boxes of 8 mm, 0.03% of the world)
            p = (rand(3) .- 0.5) .* (isodd(i) ? [200, 200, 200] : [64, 24, 24])
            pv = LocateGlobalPointAndSetup(nav, G4P(p...), ConstCxxPtr{G4ThreeVector}(C_NULL), false, true)
            lp = TransformPoint(GetGlobalToLocalTransform(nav), G4P(p...))
            Int(Inside(GetSolid(GetLogicalVolume(pv[])[])[], lp)) == 1 && continue      # on a surface
            name = String(GetName(GetLogicalVolume(pv[])[]))
            push!(seen, name)
            vol, q = locate(world, Point3{Float64}(p...))
            nbad += vol.label != name || maximum(abs.(q - Vector3{Float64}(x(lp), y(lp), z(lp)))) > 1e-9
        end
        @test nbad == 0
        @test issubset(["G4T_Layer", "G4T_Abs", "G4T_Sector", "G4T_Shell", "G4T_Cell", "G4T_Env"], seen)

        # a sub-volume, by name or by logical volume, and Float32
        cal = from_geant4("G4T_Cal")
        @test cal.label == "G4T_Cal" && length(cal.daughters) == 10
        @test from_geant4(GetLogicalVolume(g4world)[], Float32) isa Volume{Float32}
        @test world_volume(cal).daughters[1].volume.label == "G4T_Cal"
        @test_throws ArgumentError from_geant4("G4T_NoSuchVolume")
    end

    @testset "Reflections" begin
        # reflection.gdml read by Geant4 (the reflected placement makes a G4ReflectedSolid, with
        # G4ReflectionFactory): converted exactly, as read_gdml reads it, and as G4Navigator
        # locates points (in the frame of the reflected solid: z reflected)
        file = joinpath(@__DIR__, "reflection.gdml")
        parser = g4k(G4GDMLParser())
        SetOverlapCheck(parser, false)
        Read(parser, file, false)
        g4world = GetWorldVolume(parser, "Default")
        world = @test_logs from_geant4(g4world)                        # no warnings: nothing approximated
        gdml = read_gdml(file)
        @test [det(Matrix(d.transformation.rotation)) for d in world.daughters] ≈ [1, -1]
        @test world.daughters[2].volume.shape isa Box                # the constituent solid, not tessellated
        function locate(vol, p)
            for d in vol.daughters
                q = d.transformation * p
                inside(d.volume.shape, q) == kInside && return locate(d.volume, q)
            end
            vol, p
        end
        nav = G4Navigator()
        SetWorldVolume(nav, g4world)
        nbad, ngdml, seen = 0, 0, Set{Tuple{String,Bool}}()
        for _ in 1:20000
            p = (rand(3) .- 0.5) .* [600, 200, 200]
            vol, q = locate(world, Point3{Float64}(p...))
            gvol, gq = locate(gdml, Point3{Float64}(p...))
            ngdml += replace(vol.label, "_refl" => "") != gvol.label || maximum(abs.(q - gq)) > 1e-9   # G4ReflectionFactory names
            pv = LocateGlobalPointAndSetup(nav, G4P(p...), ConstCxxPtr{G4ThreeVector}(C_NULL), false, true)
            lp = TransformPoint(GetGlobalToLocalTransform(nav), G4P(p...))
            Int(Inside(GetSolid(GetLogicalVolume(pv[])[])[], lp)) == 1 && continue      # on a surface
            name = String(GetName(GetLogicalVolume(pv[])[]))
            reflected = p[1] < 0 && name != "G4R_World"
            push!(seen, (replace(name, "_refl" => ""), reflected))
            nbad += vol.label != name ||
                    maximum(abs.(q - Vector3{Float64}(x(lp), y(lp), reflected ? -z(lp) : z(lp)))) > 1e-9
        end
        @test nbad == 0
        @test ngdml == 0
        @test issubset([("G4R_Mark", false), ("G4R_Mark", true), ("G4R_Body", true)], seen)
    end
end

end # module TestGeant4
