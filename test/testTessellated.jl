@testset "Tessellated{$T}" for T in (Float64, Float32)
    tol = Geom4hep.tolerance(T)
    vx, vy, vz = Vector3{T}(1, 0, 0), Vector3{T}(0, 1, 0), Vector3{T}(0, 0, 1)

    @testset "cube" begin
        # the faces in any order of their vertices: they are oriented when the shape is built
        V = [(-10,-10,-10), (10,-10,-10), (10,10,-10), (-10,10,-10), (-10,-10,10), (10,-10,10), (10,10,10), (-10,10,10)]
        F = [(1,2,3,4), (5,6,7,8), (1,2,6,5), (2,3,7,6), (3,4,8,7), (4,1,5,8)]
        t = Tessellated{T}(V, F)
        box = Box{T}(10, 10, 10)
        @test length(t.facets) == 12
        @test capacity(t) ≈ capacity(box)
        @test surface(t) ≈ surface(box)
        @test extent(t) == extent(box)
        p0, px, ps = Point3{T}(0, 0, 0), Point3{T}(30, 0, 0), Point3{T}(10, 0, 0)
        @test inside(t, p0) == Geom4hep.kInside
        @test inside(t, px) == Geom4hep.kOutside
        @test inside(t, ps) == Geom4hep.kSurface
        @test distance_to_out(t, p0, vx) ≈ 10
        @test distance_to_out(t, Point3{T}(1, 2, 3), vz) ≈ 7
        @test distance_to_in(t, px, -vx) ≈ 20
        @test distance_to_in(t, px, vx) == Inf
        @test distance_to_in(t, px, vy) == Inf
        @test distance_to_in(t, p0, vx) == -1                # from inside
        @test distance_to_out(t, px, vx) == -1               # from outside
        @test distance_to_in(t, ps, -vx) ≈ 0 atol = tol       # on the surface, entering
        @test distance_to_in(t, ps, vx) == Inf               # on the surface, leaving
        @test distance_to_out(t, ps, vx) ≈ 0 atol = tol
        @test distance_to_out(t, ps, -vx) ≈ 20
        @test safety_to_in(t, px) ≈ 20
        @test safety_to_in(t, Point3{T}(20, 20, 0)) ≈ 10√2
        @test safety_to_out(t, Point3{T}(1, 2, 3)) ≈ 7
        @test safety_to_in(t, p0) < 0 && safety_to_out(t, px) < 0
        @test normal(t, ps) ≈ vx
        @test normal(t, Point3{T}(10, 10, 0)) ≈ normalize(Vector3{T}(1, 1, 0))
        @test normal(t, p0) == zero(Vector3{T})
        # the same results as the box for random rays
        rng = Geom4hep.Random.MersenneTwister(1)
        for _ in 1:200
            p = Point3{T}(rand(rng, T, 3) .* 18 .- 9)
            d = normalize(Vector3{T}(randn(rng, T, 3)))
            @test distance_to_out(t, p, d) ≈ distance_to_out(box, p, d) rtol = 100eps(T)
            q = Point3{T}(rand(rng, T, 3) .* 80 .- 40)
            all(abs.(q) .> 10) || continue
            @test distance_to_in(t, q, d) ≈ distance_to_in(box, q, d) rtol = 100eps(T)
        end
        @test_throws ArgumentError Tessellated{T}([(0,0,0), (1,0,0), (0,1,0)], [(1,2,3)])   # no volume
        tet = Tet{T}((0, 0, 0), (10, 0, 0), (0, 10, 0), (0, 0, 10))
        @test tet isa Tessellated{T} && capacity(tet) ≈ 1000 / 6
        @test inside(tet, Point3{T}(1, 1, 1)) == Geom4hep.kInside
    end

    @testset "extruded solid" begin
        L = [(0, 0), (20, 0), (20, 10), (10, 10), (10, 20), (0, 20)]        # an L, non-convex
        for poly in (L, reverse(L))                                          # either orientation
            x = ExtrudedSolid{T}(poly, 5)
            @test x isa Tessellated{T}
            @test capacity(x) ≈ 300 * 10
            @test surface(x) ≈ 2 * 300 + 80 * 10
            @test inside(x, Point3{T}(15, 15, 0)) == Geom4hep.kOutside      # in the notch of the L
            @test inside(x, Point3{T}(5, 15, 0)) == Geom4hep.kInside
            @test distance_to_in(x, Point3{T}(15, 15, 0), -vx) ≈ 5
            @test distance_to_out(x, Point3{T}(5, 5, 0), vx) ≈ 15
            @test distance_to_out(x, Point3{T}(5, 15, 0), vx) ≈ 5
            @test distance_to_in(x, Point3{T}(30, 15, 0), -vx) ≈ 20         # crosses the notch
        end
        # sections with offsets and scales: the volume is the integral of the area of the sections
        sq = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
        x = ExtrudedSolid{T}(sq, [(-10, (0, 0), 10), (0, (5, 5), 5), (10, (0, 0), 10)])
        area(s) = 4s^2
        @test capacity(x) ≈ 2 * 10 / 6 * (area(10) + 4 * area(7.5) + area(5)) rtol = 10eps(T)
        @test extent(x)[2] ≈ Point3{T}(10, 10, 10)
        @test_throws ArgumentError ExtrudedSolid{T}(sq, [(1, (0, 0), 1), (0, (0, 0), 1)])
        # the G4ExtrudedSolid form with two sections
        @test capacity(ExtrudedSolid{T}(sq, 10, (5, 5), 5, (0, 0), 10)) ≈ 2 * 10 / 6 * (area(5) + 4 * area(7.5) + area(10)) rtol = 10eps(T)
    end

    @testset "generic trapezoid" begin
        # with planar faces: the same as the Trap
        trap = Trap{T}(20, 0, 0, 30, 20, 20, 0, 30, 20, 20, 0)
        g = GenericTrap{T}(20, [(-20,-30), (-20,30), (20,30), (20,-30), (-20,-30), (-20,30), (20,30), (20,-30)])
        @test length(g.facets) == 12
        @test capacity(g) ≈ capacity(trap)
        @test distance_to_out(g, Point3{T}(1, 2, 3), vx) ≈ distance_to_out(trap, Point3{T}(1, 2, 3), vx)
        # collapsed vertices: a pyramid
        pyr = GenericTrap{T}(10, [(-10,-10), (-10,10), (10,10), (10,-10), (0,0), (0,0), (0,0), (0,0)])
        @test capacity(pyr) ≈ 400 * 20 / 3
        @test inside(pyr, Point3{T}(0, 0, 9)) == Geom4hep.kInside
        @test inside(pyr, Point3{T}(5, 5, 5)) == Geom4hep.kOutside
        # twisted: the volume is exact, the surface within twist / (16 nslices)
        v = [(-10,-10), (-10,10), (10,10), (10,-10), (-10,10), (10,10), (10,-10), (-10,-10)]
        tw = GenericTrap{T}(10, v; nslices=8)
        @test capacity(tw) ≈ 20 / 6 * (400 + 4 * 200 + 400) rtol = 10eps(T)
        twist = hypot(20, 20)
        # points of the exact (bilinear) surface of the first side face, across its middle
        b1, b2, t1, t2 = v[1], v[2], v[5], v[6]
        maxdev = maximum(0:0.05:1) do f
            x(k) = (1 - f) * ((b1[k] + b2[k]) / 2) + f * ((t1[k] + t2[k]) / 2)
            abs(safety_to_in(tw, Point3{T}(x(1), x(2), -10 + 20f)))
        end
        @test maxdev > 0
        @test maxdev < twist / 16 / 8 + tol
        @test_throws ArgumentError GenericTrap{T}(10, v[1:7])
    end

    @testset "flat model" begin
        world = Volume{T}("World", Box{T}(100, 100, 100), Material{T}("Vacuum"; density=0))
        x = Volume{T}("X", ExtrudedSolid{T}([(0, 0), (20, 0), (20, 10), (10, 10), (10, 20), (0, 20)], 5),
                      Material{T}("Iron"; density=7.87))
        place_daughter!(world, Transformation3D{T}(0, 0, 50), x)
        model, index = close_geometry(world; with_index=true)
        s = locate(model, Point3{T}(5, 15, 50))
        @test index.volumes[s.volume].label == "X"
        s = locate(model, Point3{T}(15, 15, 50))                      # in the notch
        @test index.volumes[s.volume].label == "World"
        step, s = compute_step(model, s, Point3{T}(15, 15, 50), -vx, T(Inf))
        @test step ≈ 5 atol = 10tol
        @test index.volumes[s.volume].label == "X"
        @test shape_call(capacity, model, model.volumes[s.volume].shape) ≈ 3000
    end

    @testset "GDML" begin
        file = tempname() * ".gdml"
        write(file, """
        <?xml version="1.0" encoding="UTF-8"?>
        <gdml>
          <define>
            <position name="v1" x="10" y="10" z="0"/>
            <position name="v2" x="-10" y="10" z="0"/>
            <position name="v3" x="-10" y="-10" z="0"/>
            <position name="v4" x="0" y="0" z="10"/>
          </define>
          <materials>
            <material name="Iron" Z="26"><D value="7.87"/><atom value="55.845"/></material>
          </materials>
          <solids>
            <box name="WorldBox" x="1000" y="1000" z="1000"/>
            <para name="pa" x="20" y="40" z="60" alpha="30" theta="20" phi="10" aunit="deg"/>
            <xtru name="xt" lunit="cm">
              <twoDimVertex x="0" y="0"/><twoDimVertex x="2" y="0"/><twoDimVertex x="2" y="1"/>
              <twoDimVertex x="1" y="1"/><twoDimVertex x="1" y="2"/><twoDimVertex x="0" y="2"/>
              <section zOrder="1" zPosition="1" xOffset="0" yOffset="0" scalingFactor="1"/>
              <section zOrder="0" zPosition="-1" xOffset="0" yOffset="0" scalingFactor="1"/>
            </xtru>
            <arb8 name="ar" dz="10" v1x="-10" v1y="-10" v2x="-10" v2y="10" v3x="10" v3y="10" v4x="10" v4y="-10"
                  v5x="0" v5y="0" v6x="0" v6y="0" v7x="0" v7y="0" v8x="0" v8y="0"/>
            <tet name="te" vertex1="v1" vertex2="v2" vertex3="v3" vertex4="v4"/>
            <tessellated name="ts">
              <triangular vertex1="v1" vertex2="v2" vertex3="v4"/>
              <triangular vertex1="v2" vertex2="v3" vertex3="v4"/>
              <triangular vertex1="v3" vertex2="v1" vertex3="v4"/>
              <triangular vertex1="v1" vertex2="v3" vertex3="v2"/>
            </tessellated>
          </solids>
          <structure>
            <volume name="PA"><materialref ref="Iron"/><solidref ref="pa"/></volume>
            <volume name="XT"><materialref ref="Iron"/><solidref ref="xt"/></volume>
            <volume name="AR"><materialref ref="Iron"/><solidref ref="ar"/></volume>
            <volume name="TE"><materialref ref="Iron"/><solidref ref="te"/></volume>
            <volume name="TS"><materialref ref="Iron"/><solidref ref="ts"/></volume>
            <volume name="World">
              <materialref ref="Iron"/><solidref ref="WorldBox"/>
              <physvol><volumeref ref="PA"/><position name="p1" x="-200"/></physvol>
              <physvol><volumeref ref="XT"/><position name="p2" x="-100"/></physvol>
              <physvol><volumeref ref="AR"/></physvol>
              <physvol><volumeref ref="TE"/><position name="p4" x="100"/></physvol>
              <physvol><volumeref ref="TS"/><position name="p5" x="200"/></physvol>
            </volume>
          </structure>
          <setup name="Default" version="1.0"><world ref="World"/></setup>
        </gdml>
        """)
        w = @test_logs read_gdml(file, T)                  # no warnings: all the solids are supported
        rm(file)
        vols = Dict(d.volume.label => d.volume.shape for d in w.daughters)
        @test vols["PA"] isa Trap{T}
        @test all(vols["PA"].coordinates .≈ Para{T}(10, 20, 30, deg2rad(30), deg2rad(20), deg2rad(10)).coordinates)
        @test capacity(vols["PA"]) ≈ 20 * 40 * 60          # parallelepiped: the volume of the box
        @test capacity(vols["XT"]) ≈ 300 * 20
        @test capacity(vols["AR"]) ≈ 400 * 20 / 3
        @test capacity(vols["TE"]) ≈ 200 * 10 / 3
        @test capacity(vols["TS"]) ≈ 200 * 10 / 3
    end
end
