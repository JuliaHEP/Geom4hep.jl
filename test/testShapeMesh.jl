using LinearAlgebra
import GeometryBasics

@testset "shape_to_mesh{$T}" for T in (Float64, Float32)
    signed_volume(P, F) = sum(f -> P[f[1]] ⋅ (P[f[2]] × P[f[3]]), F) / 6
    @testset "$(shapename(s))" for s in test_shapes(T)
        m = shape_to_mesh(s)
        P, F, N = GeometryBasics.coordinates(m), GeometryBasics.faces(m), m.normal
        @test !isempty(F)
        @test length(N) == length(P)
        @test all(n -> norm(n) ≈ 1, N)
        # the normals of the vertices are on the outer side of their triangles
        @test all(f -> ((P[f[2]] - P[f[1]]) × (P[f[3]] - P[f[1]])) ⋅ (N[f[1]] + N[f[2]] + N[f[3]]) > 0, F)
        # a closed surface oriented outwards encloses the volume of the shape
        @test signed_volume(P, F) ≈ capacity(s) rtol = 0.02
    end
    @testset "csg_mesh $(shapename(s))" for s in test_shapes(T)
        s isa Union{BooleanUnion,BooleanSubtraction,BooleanIntersection,MultiUnion} || continue
        m = csg_mesh(s)
        P, F = GeometryBasics.coordinates(m), GeometryBasics.faces(m)
        # closed (no T-junctions): every edge is shared by two triangles, in opposite directions
        edges = Dict{Tuple{Int,Int},Int}()
        for f in F, k in 1:3
            e = (Int(f[k]), Int(f[mod1(k + 1, 3)]))
            edges[e] = get(edges, e, 0) + 1
        end
        @test all(==(1), values(edges))
        @test all(e -> haskey(edges, (e[2], e[1])), keys(edges))
        @test signed_volume(P, F) ≈ capacity(s) rtol = 0.02
    end
    @testset "steep frustums" begin
        # the normals at the corners of the base of a steep frustum point up: the base was oriented
        # inwards, and the subtraction of a box from it was wrong
        trd = Trd{T}(250, 100, 250, 100, 100)
        m = shape_to_mesh(trd)
        @test signed_volume(GeometryBasics.coordinates(m), GeometryBasics.faces(m)) ≈ capacity(trd) rtol = 1e-5
        cut = BooleanSubtraction(trd, Box{T}(1000, 1000, 1000), Transformation3D{T}(1000 - 0.01, 0, 0))
        m = csg_mesh(cut)
        P = GeometryBasics.coordinates(m)
        @test maximum(p -> p[1], P) < 0
        @test signed_volume(P, GeometryBasics.faces(m)) ≈ capacity(trd) / 2 rtol = 1e-3
    end
    @testset "sections with steps" begin
        # polycones and polyhedra with changes of radius between sections (two z planes at the same
        # z), full and sectors: the mesh was the union of the closed meshes of the sections, with
        # overlapping caps, and the subtraction of a box from it had spurious faces
        function edge_uses(m)
            pts, tris = Geom4hep._welded_triangles(Geom4hep.Point3{Float64}.(GeometryBasics.coordinates(m)), GeometryBasics.faces(m))
            uses = Dict{Tuple{Int,Int},Int}()
            for t in tris, k in 1:3
                e = minmax(t[k], t[mod1(k + 1, 3)])
                uses[e] = get(uses, e, 0) + 1
            end
            return values(uses)
        end
        rmin, rmax, z = [0, 10, 5, 5, 5], [20, 30, 15, 25, 25], [-10, 0, 0, 20, 30]
        for s in (Polycone{T}(rmin, rmax, z, 0, 2π), Polycone{T}(rmin, rmax, z, 0.3, 1.5),
                  Polyhedra{T}(6, rmin, rmax, z), Polyhedra{T}(6, rmin, rmax, z, 0.3, 1.5))
            @test all(==(2), edge_uses(GeometryBasics.mesh(s)))         # closed
            m = shape_to_mesh(s)
            @test signed_volume(GeometryBasics.coordinates(m), GeometryBasics.faces(m)) ≈ capacity(s) rtol = 0.02
            cut = BooleanSubtraction(s, Box{T}(100, 100, 100), Transformation3D{T}(100 - T(0.01), 0, 0))
            P = GeometryBasics.coordinates(csg_mesh(cut))
            lo, hi = extent(s)
            @test maximum(p -> p[1], P) < 0
            @test all(p -> all(lo .- T(1e-3) .<= Point3{T}(p) .<= hi .+ T(1e-3)), P)   # no faces of the box
        end
    end
    @testset "thin polycones" begin
        # the meshes of polycones are oriented by construction: orienting them with the normals of
        # the shape failed for thin walls (corrugated cones and bellows of the LHCb beam pipe)
        z = T[0, 4, 8, 12, 16, 20, 24, 28]
        rmin = T[5, 11, 6, 12, 7, 13, 8, 14]
        cone = Polycone{T}(rmin, rmin .+ T(0.076), z, 1.658, 2.967)
        bellow = Polycone{T}(T[71, 71, 89.5, 71, 89.5, 71, 71, 71], T[90, 90, 90, 90, 90, 71.5, 90, 71.5],
                             T[-32.75, -32.25, -32.25, -27.75, -27.75, -27.25, -27.25, -22.75], 0, 2π)
        for s in (cone, bellow)
            m = shape_to_mesh(s)
            @test signed_volume(GeometryBasics.coordinates(m), GeometryBasics.faces(m)) ≈ capacity(s) rtol = 0.02
        end
    end
    @testset "single precision sector" begin
        # the HEC sectors of CMS (one-sided polyhedra over ϕ = 350°..370°): in Float32 the points of
        # the mesh were off the ϕ faces by more than the tolerance, a triangle of a ϕ face was
        # oriented inwards, and the subtraction of a box kept a face of the box
        ph = Polyhedra{T}(1, T[1775, 1775, 1775, 2770.71, 2813.42, 2813.42], T[1866.5, 1866.5, 1927.03, 2870, 2870, 2870],
                          T[3242, 3704.6, 3750.22, 4460.79, 4491.27, 5541], deg2rad(350.0), deg2rad(20.0))   # as from GDML
        place = Transformation3D{T}(3679.2947, 3679.2947, 0) *
                inv(Transformation3D{T}(Geom4hep.RotMatrix3{T}(1, 0, 0, 0, -1, -8.742278e-8, 0, 8.742278e-8, -1), Vector3{T}(0, 0, 0)))
        cut = BooleanSubtraction(ph, Box{T}(3679.3047, 3679.3047, 6399.855), place)
        lo, hi = extent(ph)
        P = GeometryBasics.coordinates(csg_mesh(cut))
        @test all(p -> all(lo .- 1 .<= Point3{T}(p) .<= hi .+ 1), P)
        @test minimum(p -> p[2], P) > -1                 # the half y < 0 (y > 0 in the world) is cut
    end
    @testset "csg_mesh coplanar faces" begin
        a = Box{T}(1, 1, 1)
        # touching boxes: the common face (x = 1) disappears, and the fragments of the other faces
        # are merged: a box of 6 faces (12 triangles)
        m = csg_mesh(BooleanUnion(a, a, Transformation3D{T}(2, 0, 0)))
        P, F = GeometryBasics.coordinates(m), GeometryBasics.faces(m)
        @test !any(f -> all(i -> abs(P[i][1] - 1) < 1e-5, f), F)
        @test length(F) == 12
        @test signed_volume(P, F) ≈ 16
        # a slot through the box, flush with two of its faces
        m = csg_mesh(BooleanSubtraction(a, Box{T}(0.5, 0.5, 1)))
        @test signed_volume(GeometryBasics.coordinates(m), GeometryBasics.faces(m)) ≈ 6
        # a box with a face in common with the subtracted one: empty
        @test isempty(GeometryBasics.faces(csg_mesh(BooleanSubtraction(a, a))))
        # an empty MultiUnion has an empty mesh
        @test isempty(GeometryBasics.faces(mesh(MultiUnion{T}())))
    end
    @testset "transformation" begin
        s = Tube{T}(1, 2, 3, 0, 2π)
        t = Transformation3D{T}(10, 0, 0, RotXYZ{T}(π/2, 0, 0))
        m = shape_to_mesh(s; transformation=t)
        P = GeometryBasics.coordinates(m)
        @test signed_volume(P, GeometryBasics.faces(m)) ≈ capacity(s) rtol = 0.02
        @test sum(P) / length(P) ≈ GeometryBasics.Point3{T}(10, 0, 0) atol = 1e-3
        # normals rotated with the shape: along the axis (±y) on the end caps, perpendicular to it
        # on the cylinders
        @test count(n -> abs(n[2]) ≈ 1, m.normal) > 0
        @test all(n -> abs(n[2]) ≈ 1 || abs(n[2]) < 1e-3, m.normal)
    end
end

@testset "csg_mesh sliver" begin
    # A tetrahedron (a, b, c, d) with the face (a, c, b) split at the middle m of the edge ab, and
    # a sliver of zero width (a, m, b) between this face and the face (a, b, d), as earcut can
    # produce. The sliver is dropped and m inserted in the edge ab of (a, b, d): the mesh stays
    # closed (it was open when the zero-area triangle of the sliver was skipped).
    pts = Point3{Float64}[(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (0.5, 0, 0)]
    a, b, c, d, m = 1:5
    loops = [[a, c, b, m], [a, b, d], [a, d, c], [b, c, d], [a, m, b]]
    tris = Geom4hep._triangulate_loops!(loops, pts, 1e-9)
    edges = Set((Int(t[k]), Int(t[mod1(k + 1, 3)])) for t in tris for k in 1:3)
    @test all(e -> (e[2], e[1]) in edges, edges)
    @test m in Iterators.flatten(Tuple.(tris))
    @test sum(t -> pts[t[1]] ⋅ (pts[t[2]] × pts[t[3]]), tris) / 6 ≈ 1 / 6
end

@testset "csg_mesh of the booleans of cms2018" begin
    # two of these large subtractions had open meshes (slivers of zero width left by earcut)
    function booleans!(acc, vol)
        vol.shape isa Geom4hep.BooleanShape && (acc[vol.shape] = nothing)
        foreach(d -> booleans!(acc, d.volume), vol.daughters)
        return acc
    end
    world = read_gdml(joinpath(@__DIR__, "..", "examples", "cms2018.gdml"), Float64)
    shapes = collect(booleans!(IdDict{Any,Nothing}(), world) |> keys)
    @test length(shapes) > 100
    closed(F) = (E = Set((Int(f[k]), Int(f[mod1(k + 1, 3)])) for f in F for k in 1:3);
                 all(e -> (e[2], e[1]) in E, E))
    @test all(s -> closed(GeometryBasics.faces(csg_mesh(s; facets=32))), shapes)
end

@testset "reflected meshes, empty operands, and Float32 CSG" begin
    sv(m) = (P = coordinates(m); sum(f -> P[f[1]] ⋅ (P[f[2]] × P[f[3]]), faces(m)) / 6)
    closed(F) = (E = Set((Int(f[k]), Int(f[mod1(k + 1, 3)])) for f in F for k in 1:3);
                 all(e -> (e[2], e[1]) in E, E))

    for T in (Float64, Float32)
        b = Box{T}(2, 3, 4)
        b2 = Box{T}(1, 1, 1)
        refl = Transformation3D{T}(RotMatrix3{T}(Geom4hep.SMatrix{3,3,T}(-1,0,0, 0,1,0, 0,0,1)), Vector3{T}(2, 0, 0))
        refl0 = Transformation3D{T}(RotMatrix3{T}(Geom4hep.SMatrix{3,3,T}(-1,0,0, 0,1,0, 0,0,1)), Vector3{T}(0, 0, 0))

        # 1. shape_to_mesh under reflection
        mr = shape_to_mesh(b; transformation=refl0)
        P, F, N = coordinates(mr), faces(mr), mr.normal
        @test sv(mr) ≈ 192
        @test all(f -> ((P[f[2]] - P[f[1]]) × (P[f[3]] - P[f[1]])) ⋅ (N[f[1]] + N[f[2]] + N[f[3]]) > 0, F)

        # 2. csg_mesh under reflection (and double reflection)
        for (sh, expv) in (
            (BooleanUnion(b, b2, refl), 196),
            (BooleanSubtraction(b, b2, refl), 188),
            (BooleanIntersection(b, b2, refl), 4),
            (MultiUnion{T}([b, b2], [one(Transformation3D{T}), refl]), 196),
            (BooleanUnion(b, b2, refl * refl0), 196),
        )
            m = csg_mesh(sh)
            @test closed(faces(m))
            @test sv(m) ≈ expv atol = T(1e-2)
        end

        # Simulated clipper subtraction with reflected volume transform (MakieExt clipped_mesh)
        cutter = Box{T}(5, 5, 5)
        clip_t = Transformation3D{T}(-5, 0, 0) * inv(refl0)
        mc = csg_mesh(BooleanSubtraction(b, cutter, clip_t))
        @test closed(faces(mc))
        @test sv(mc) ≈ 96 atol = T(1e-2)
        @test all(p -> p[1] <= tolerance(T), coordinates(mc))

        # 3. Empty operands in csg_mesh
        empty_sub = BooleanSubtraction(b, b)
        @test isempty(faces(csg_mesh(BooleanIntersection(b, empty_sub))))
        @test isempty(faces(csg_mesh(BooleanIntersection(empty_sub, b))))
        @test isempty(faces(csg_mesh(BooleanIntersection(b, MultiUnion{T}()))))
        mu_u = csg_mesh(BooleanUnion(b, MultiUnion{T}()))
        mu_s = csg_mesh(BooleanSubtraction(b, MultiUnion{T}()))
        @test closed(faces(mu_u)) && sv(mu_u) ≈ 192
        @test closed(faces(mu_s)) && sv(mu_s) ≈ 192
    end

    # 4. Float32 rotated booleans stay closed with default eps
    for s in (1f0, 10000f0)
        rot = Transformation3D{Float32}(0.2f0 * s, 0.1f0 * s, 0f0, RotXYZ{Float32}(0.3f0, 0.4f0, 0.5f0))
        sh = BooleanSubtraction(Box{Float32}(s, s, s), Tube{Float32}(0f0, 0.5f0 * s, s, 0f0, Float32(2π)), rot)
        @test closed(faces(csg_mesh(sh)))
    end
end
