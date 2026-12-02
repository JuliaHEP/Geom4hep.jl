using Random

@testset "EllipticalCone{$T}" for T in (Float64, Float32)
    vx, vy, vz = Vector3{T}(1, 0, 0), Vector3{T}(0, 1, 0), Vector3{T}(0, 0, 1)
    p0 = Point3{T}(0, 0, 0)
    c = EllipticalCone{T}(0.5, 1, 100, 50)                                # semi-axes 50 and 100 at z = 0
    @test capacity(c) ≈ (1.5^3 - 0.5^3) * π * 50 * 100 * 100 / 3
    @test surface(EllipticalCone{T}(1, 1, 100, 50)) ≈ surface(Cone{T}(0, 150, 0, 50, 50, 0, 2π))
    @test extent(c) == (Point3{T}(-75, -150, -50), Point3{T}(75, 150, 50))
    @test inside(c, p0) == Geom4hep.kInside
    @test inside(c, Point3{T}(50, 0, 0)) == Geom4hep.kSurface
    @test inside(c, Point3{T}(0, -100, 0)) == Geom4hep.kSurface
    @test inside(c, Point3{T}(0, 0, 50)) == Geom4hep.kSurface
    @test inside(c, Point3{T}(40, 0, 30)) == Geom4hep.kOutside            # semi-axis 35 at z = 30
    @test distance_to_out(c, p0, vx) ≈ 50
    @test distance_to_out(c, p0, vy) ≈ 100
    @test distance_to_out(c, p0, vz) ≈ 50
    @test distance_to_in(c, Point3{T}(200, 0, 0), -vx) ≈ 150
    @test distance_to_in(c, Point3{T}(0, 0, -100), vz) ≈ 50
    @test distance_to_in(c, Point3{T}(200, 0, 0), vx) == Inf
    @test distance_to_in(c, Point3{T}(0, 200, 40), -vy) ≈ 200 - 60
    @test distance_to_in(c, p0, vx) == -1
    @test distance_to_out(c, Point3{T}(200, 0, 0), vx) == -1
    @test normal(c, Point3{T}(50, 0, 0)) ≈ normalize(Vector3{T}(2, 0, 1))
    @test normal(c, Point3{T}(0, 0, -50)) ≈ -vz
    @test safety_to_out(c, p0) ≈ 50 / sqrt(1.25)                           # exact: the x side
    @test safety_to_in(c, Point3{T}(0, 0, 60)) ≈ 10
    @test safety_to_in(c, p0) < 0 && safety_to_out(c, Point3{T}(200, 0, 0)) < 0
    # the apex, when the cut is at its height (zcut is limited to zheight)
    t = EllipticalCone{T}(1, 2, 50, 80)
    @test t.dz == 50
    @test inside(t, Point3{T}(0, 0, 50)) == Geom4hep.kSurface
    @test distance_to_in(t, Point3{T}(0, 0, 100), -vz) ≈ 50
    @test distance_to_out(t, Point3{T}(0, 0, 10), vz) ≈ 40
    @test normal(t, Point3{T}(0, 0, 50)) ≈ vz
    @test_throws ArgumentError EllipticalCone{T}(0, 1, 1, 1)
    @test_throws ArgumentError EllipticalCone{T}(1, 1, 1, 0)
end

@testset "Paraboloid{$T}" for T in (Float64, Float32)
    vx, vy, vz = Vector3{T}(1, 0, 0), Vector3{T}(0, 1, 0), Vector3{T}(0, 0, 1)
    p0 = Point3{T}(0, 0, 0)
    s = Paraboloid{T}(100, 20, 60)                                         # x² + y² = 16 z + 2000
    r0 = sqrt(T(2000))
    @test capacity(s) ≈ π * (20^2 + 60^2) * 100
    @test surface(s) ≈ π * 16^2 / 6 * ((1 + 4 * 3600 / 256)^1.5 - (1 + 4 * 400 / 256)^1.5) + π * (400 + 3600)
    @test extent(s) == (Point3{T}(-60, -60, -100), Point3{T}(60, 60, 100))
    @test inside(s, p0) == Geom4hep.kInside
    @test inside(s, Point3{T}(44, 0, 0)) == Geom4hep.kInside
    @test inside(s, Point3{T}(45, 0, 0)) == Geom4hep.kOutside
    @test inside(s, Point3{T}(0, 60, 100)) == Geom4hep.kSurface
    @test inside(s, Point3{T}(0, 20, -100)) == Geom4hep.kSurface
    @test distance_to_out(s, p0, vx) ≈ r0
    @test distance_to_out(s, p0, vz) ≈ 100
    @test distance_to_out(s, Point3{T}(0, 0, -90), -vz) ≈ 10
    @test distance_to_in(s, Point3{T}(0, 0, -200), vz) ≈ 100
    @test distance_to_in(s, Point3{T}(100, 0, 0), -vx) ≈ 100 - r0
    @test distance_to_in(s, Point3{T}(100, 0, 0), vy) == Inf
    @test distance_to_in(s, p0, vx) == -1
    @test distance_to_out(s, Point3{T}(100, 0, 0), vx) == -1
    @test normal(s, Point3{T}(r0, 0, 0)) ≈ normalize(Vector3{T}(2r0, 0, -16))
    @test normal(s, Point3{T}(0, 0, 100)) ≈ vz
    @test safety_to_in(s, Point3{T}(0, 0, 150)) ≈ 50
    @test 0 < safety_to_out(s, Point3{T}(30, 0, 0)) <= r0 - 30
    @test safety_to_in(s, p0) < 0 && safety_to_out(s, Point3{T}(100, 0, 0)) < 0
    # with a tip
    t = Paraboloid{T}(50, 0, 40)
    @test inside(t, Point3{T}(0, 0, -50)) == Geom4hep.kSurface
    @test distance_to_in(t, Point3{T}(0, 0, -100), vz) ≈ 50
    @test safety_to_out(t, Point3{T}(1, 0, -45)) > 0                        # near the tip
    @test_throws ArgumentError Paraboloid{T}(10, 20, 20)
    @test_throws ArgumentError Paraboloid{T}(0, 1, 2)
end

@testset "Hype{$T}" for T in (Float64, Float32)
    vx, vy, vz = Vector3{T}(1, 0, 0), Vector3{T}(0, 1, 0), Vector3{T}(0, 0, 1)
    p0 = Point3{T}(0, 0, 0)
    h = Hype{T}(10, 20, atan(0.5), π / 4, 100)                             # tan² = 1/4 and 1
    @test h.endrmin ≈ sqrt(T(2600)) && h.endrmax ≈ sqrt(T(10400))
    @test capacity(h) ≈ 2π * 100 * (2 * (400 - 100) + 10400 - 2600) / 3
    @test surface(Hype{T}(10, 20, 0, 0, 100)) ≈ surface(Tube{T}(10, 20, 100, 0, 2π))
    @test surface(Hype{T}(0, 200, π / 4, 0, 100)) ≈ 2π * 200 * 200 + 2π * sqrt(2) * 100^2 + 2π * (200^2 - 100^2)   # cylinder and cone
    @test extent(h) == (Point3{T}(-h.endrmax, -h.endrmax, -100), Point3{T}(h.endrmax, h.endrmax, 100))
    @test inside(h, Point3{T}(15, 0, 0)) == Geom4hep.kInside
    @test inside(h, Point3{T}(5, 0, 0)) == Geom4hep.kOutside               # in the hole
    @test inside(h, Point3{T}(25, 0, 0)) == Geom4hep.kOutside
    @test inside(h, Point3{T}(20, 0, 0)) == Geom4hep.kSurface
    @test inside(h, Point3{T}(0, 10, 0)) == Geom4hep.kSurface
    @test inside(h, Point3{T}(40, 0, 50)) == Geom4hep.kInside              # radii 26.9 and 53.9 at z = 50
    @test distance_to_out(h, Point3{T}(15, 0, 0), vx) ≈ 5
    @test distance_to_out(h, Point3{T}(15, 0, 0), -vx) ≈ 5
    @test distance_to_out(h, Point3{T}(75, 0, 90), vz) ≈ 10
    @test distance_to_in(h, p0, vx) ≈ 10                                    # from the hole
    @test distance_to_in(h, p0, vz) == Inf                                  # along the axis, in the hole
    @test distance_to_in(h, Point3{T}(200, 0, 0), -vx) ≈ 180
    @test distance_to_in(h, Point3{T}(75, 0, 200), -vz) ≈ 100
    @test distance_to_in(h, Point3{T}(15, 0, 0), vx) == -1
    @test distance_to_out(h, Point3{T}(5, 0, 0), vx) == -1
    @test normal(h, Point3{T}(20, 0, 0)) ≈ vx
    @test normal(h, Point3{T}(0, 10, 0)) ≈ -vy
    @test normal(h, Point3{T}(75, 0, 100)) ≈ vz
    @test 4.9 < safety_to_out(h, Point3{T}(15, 0, 0)) <= 5                  # lower bounds (as G4Hype)
    @test safety_to_in(h, Point3{T}(0, 0, 0)) ≈ 10
    @test safety_to_in(h, Point3{T}(0, 0, 200)) > 0 && 9 < safety_to_in(h, Point3{T}(30, 0, 0)) <= 10
    @test safety_to_in(h, Point3{T}(15, 0, 0)) < 0 && safety_to_out(h, Point3{T}(5, 0, 0)) < 0
    # without inner surface, and with a cone as inner surface
    n = Hype{T}(0, 20, 0, π / 4, 100)
    @test distance_to_out(n, p0, vz) ≈ 100
    @test inside(n, p0) == Geom4hep.kInside
    k = Hype{T}(0, 20, π / 4, π / 3, 100)
    @test inside(k, Point3{T}(10, 0, 5)) == Geom4hep.kInside
    @test inside(k, Point3{T}(1, 0, 5)) == Geom4hep.kOutside                # inside the cone
    @test distance_to_in(k, Point3{T}(0, 0, 50), vx) ≈ 50
    # the stereo angles as in Geant4: any angle, only tan² matters
    @test Hype{T}(10, 30, 10, 20, 25).tout ≈ abs(tan(T(20)))
    @test_throws ArgumentError Hype{T}(20, 10, 0, 0, 10)
    @test_throws ArgumentError Hype{T}(10, 20, π / 3, 0, 100)              # inner surface outside the outer one
end

@testset "Consistency of the quadric shapes{$T}" for T in (Float64, Float32)
    tol = Geom4hep.tolerance(T)
    function check_rays(s; n=1500)
        rng = MersenneTwister(7)
        lo, hi = extent(s)
        span, c, L = hi - lo, (lo + hi) / 2, norm(hi - lo)
        bad = 0
        for _ in 1:n
            p = Point3{T}(lo .+ rand(rng, T, 3) .* span)
            st = inside(s, p)
            if st == Geom4hep.kOutside
                d = normalize(c - p + Vector3{T}(randn(rng, T, 3)) * maximum(span) / 10)
                t = distance_to_in(s, p, d)
                if isinf(t)
                    bad += any(k -> (q = p + (k * 2L / 200) * d; inside(s, q) == Geom4hep.kInside && safety_to_out(s, q) > 1e-3L), 1:200)
                else
                    bad += inside(s, p + t * d) != Geom4hep.kSurface || safety_to_in(s, p) > t + 10tol
                end
            elseif st == Geom4hep.kInside
                d = normalize(Vector3{T}(randn(rng, T, 3)))
                t = distance_to_out(s, p, d)
                bad += !(t > 0 && inside(s, p + t * d) == Geom4hep.kSurface && safety_to_out(s, p) <= t + 10tol)
            end
        end
        bad
    end
    for s in (EllipticalCone{T}(0.5, 1.2, 100, 50), EllipticalCone{T}(0.3, 0.3, 80, 80), Paraboloid{T}(100, 20, 60),
              Paraboloid{T}(50, 0, 40), Hype{T}(20, 40, 0.3, 0.6, 100), Hype{T}(0, 40, 0, 0.5, 100),
              Hype{T}(0, 30, 0.6, 0.6, 50), Hype{T}(10, 14, 1.2, 1.2, 30))
        @test check_rays(s) == 0
        @test capacity(s) ≈ estimate_capacity(s) rtol = 0.02
    end
end

@testset "Quadric shapes in GDML and the flat model{$T}" for T in (Float64, Float32)
    file = tempname() * ".gdml"
    write(file, """
    <?xml version="1.0" encoding="UTF-8"?>
    <gdml>
      <materials>
        <material name="Water" Z="1"><D value="1"/><atom value="1"/></material>
      </materials>
      <solids>
        <box name="WorldBox" x="1000" y="1000" z="1000"/>
        <elcone name="ec" dx="0.5" dy="1" zmax="10" zcut="5" lunit="cm"/>
        <paraboloid name="pb" rlo="2" rhi="6" dz="10" lunit="cm"/>
        <hype name="hy" rmin="1" rmax="2" inst="26.56505" outst="45" aunit="deg" z="200" lunit="mm"/>
      </solids>
      <structure>
        <volume name="EC"><materialref ref="Water"/><solidref ref="ec"/></volume>
        <volume name="PB"><materialref ref="Water"/><solidref ref="pb"/></volume>
        <volume name="HY"><materialref ref="Water"/><solidref ref="hy"/></volume>
        <volume name="World">
          <materialref ref="Water"/><solidref ref="WorldBox"/>
          <physvol><volumeref ref="EC"/><position name="p1" x="-300"/></physvol>
          <physvol><volumeref ref="PB"/></physvol>
          <physvol><volumeref ref="HY"/><position name="p3" x="300"/></physvol>
        </volume>
      </structure>
      <setup name="Default" version="1.0"><world ref="World"/></setup>
    </gdml>
    """)
    w = @test_logs read_gdml(file, T)
    rm(file)
    vols = Dict(d.volume.label => d.volume for d in w.daughters)
    ec, pb, hy = vols["EC"].shape, vols["PB"].shape, vols["HY"].shape
    @test ec isa EllipticalCone{T} && ec.a == 0.5 && ec.h == 100 && ec.dz == 50    # dx and dy without unit
    @test pb isa Paraboloid{T} && capacity(pb) ≈ π * (20^2 + 60^2) * 100
    @test hy isa Hype{T} && hy.dz == 100 && hy.tout ≈ 1 && hy.rmax == 2               # z is the full length
    model, index = close_geometry(w; with_index=true)
    s = locate(model, Point3{T}(-300, 60, 0))
    @test index.volumes[s.volume].label == "EC"
    s = locate(model, Point3{T}(0, 0, 0))
    @test index.volumes[s.volume].label == "PB"
    s = locate(model, Point3{T}(300, 0, 0))                                   # in the hole of the hype
    @test index.volumes[s.volume].label == "World"
    s = locate(model, Point3{T}(-300, 0, -200))
    step, s = compute_step(model, s, Point3{T}(-300, 0, -200), Vector3{T}(0, 0, 1), T(Inf))
    @test step ≈ 150 atol = 10Geom4hep.tolerance(T)
    @test index.volumes[s.volume].label == "EC"
end
