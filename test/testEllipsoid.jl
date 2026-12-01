@testset "EllipticalTube{$T}" for T in (Float64, Float32)
    tol = Geom4hep.tolerance(T)
    vx, vy, vz = Vector3{T}(1, 0, 0), Vector3{T}(0, 1, 0), Vector3{T}(0, 0, 1)
    p0 = Point3{T}(0, 0, 0)
    e = EllipticalTube{T}(30, 20, 50)
    @test capacity(e) ≈ 2π * 30 * 20 * 50
    @test surface(EllipticalTube{T}(10, 10, 50)) ≈ surface(Tube{T}(0, 10, 50, 0, 2π))
    @test surface(e) ≈ 2π * 30 * 20 + 2 * 50 * 158.65439589290587 rtol = 10eps(T)   # perimeter of the ellipse (30, 20)
    @test extent(e) == (Point3{T}(-30, -20, -50), Point3{T}(30, 20, 50))
    @test inside(e, p0) == Geom4hep.kInside
    @test inside(e, Point3{T}(30, 0, 0)) == Geom4hep.kSurface
    @test inside(e, Point3{T}(25, 15, 0)) == Geom4hep.kOutside               # inside the bounding box
    @test inside(e, Point3{T}(0, 0, 50)) == Geom4hep.kSurface
    @test distance_to_out(e, p0, vx) ≈ 30
    @test distance_to_out(e, p0, vy) ≈ 20
    @test distance_to_out(e, p0, vz) ≈ 50
    @test distance_to_out(e, Point3{T}(0, 10, 0), vx) ≈ 30 * sqrt(1 - 0.25)
    @test distance_to_in(e, Point3{T}(100, 0, 0), -vx) ≈ 70
    @test distance_to_in(e, Point3{T}(0, 0, 100), -vz) ≈ 50
    @test distance_to_in(e, Point3{T}(100, 0, 0), vx) == Inf
    @test distance_to_in(e, Point3{T}(100, 25, 0), -vx) == Inf              # misses the ellipse
    @test distance_to_in(e, p0, vx) == -1                                    # inside
    @test distance_to_out(e, Point3{T}(100, 0, 0), vx) == -1                 # outside
    @test distance_to_in(e, Point3{T}(30, 0, 0), -vx) <= 0                   # on the surface, entering
    @test distance_to_in(e, Point3{T}(30, 0, 0), vx) == Inf                  # leaving
    @test distance_to_out(e, Point3{T}(30, 0, 0), vx) ≈ 0 atol = tol
    @test normal(e, Point3{T}(30, 0, 0)) ≈ vx
    @test normal(e, Point3{T}(0, 20, 0)) ≈ vy
    @test normal(e, Point3{T}(0, 20, 50)) ≈ normalize(Vector3{T}(0, 1, 1))
    q = Point3{T}(30cos(1), 20sin(1), 0)                                     # normal ∝ (x/a², y/b²)
    @test normal(e, q) ≈ normalize(Vector3{T}(q[1] / 900, q[2] / 400, 0))
    @test safety_to_out(e, Point3{T}(0, 0, 45)) ≈ 5
    @test 0 < safety_to_out(e, Point3{T}(10, 5, 0)) <= distance_to_out(e, Point3{T}(10, 5, 0), vy)
    @test safety_to_in(e, Point3{T}(0, 40, 0)) ≈ 20
    @test safety_to_in(e, p0) < 0 && safety_to_out(e, Point3{T}(100, 0, 0)) < 0
    # far points (moved closer for the precision of the quadratic equation)
    @test distance_to_in(e, Point3{T}(1e6, 10, 0), -vx) ≈ 1e6 - 30 * sqrt(1 - 0.25) rtol = 10eps(T)
    @test_throws ArgumentError EllipticalTube{T}(0, 1, 1)
end

@testset "Ellipsoid{$T}" for T in (Float64, Float32)
    tol = Geom4hep.tolerance(T)
    vx, vy, vz = Vector3{T}(1, 0, 0), Vector3{T}(0, 1, 0), Vector3{T}(0, 0, 1)
    p0 = Point3{T}(0, 0, 0)
    s = Ellipsoid{T}(10, 20, 30)
    @test capacity(s) ≈ 4π / 3 * 10 * 20 * 30
    @test surface(Ellipsoid{T}(10, 10, 10)) ≈ 4π * 100
    @test surface(Ellipsoid{T}(10, 10, 10, -5, 5)) ≈ 2π * 10 * 10 + 2π * 75             # zone 2πRh and two discs
    @test surface(s) ≈ 4888.2146 rtol = 1e-6                                 # (10, 20, 30): numerical integration
    @test extent(s) == (Point3{T}(-10, -20, -30), Point3{T}(10, 20, 30))
    @test inside(s, p0) == Geom4hep.kInside
    @test inside(s, Point3{T}(0, 20, 0)) == Geom4hep.kSurface
    @test inside(s, Point3{T}(8, 16, 0)) == Geom4hep.kOutside
    @test distance_to_out(s, p0, vx) ≈ 10
    @test distance_to_out(s, p0, vy) ≈ 20
    @test distance_to_out(s, p0, -vz) ≈ 30
    @test distance_to_in(s, Point3{T}(0, 0, -100), vz) ≈ 70
    @test distance_to_in(s, Point3{T}(0, 0, -100), -vz) == Inf
    @test distance_to_in(s, Point3{T}(50, 0, 0), vy) == Inf
    @test distance_to_in(s, p0, vx) == -1
    @test distance_to_out(s, Point3{T}(50, 0, 0), vx) == -1
    @test normal(s, Point3{T}(10, 0, 0)) ≈ vx
    @test normal(s, Point3{T}(0, 0, -30)) ≈ -vz
    @test safety_to_out(s, p0) ≈ 10
    @test safety_to_in(s, Point3{T}(0, 0, 40)) ≈ 10
    # cuts: as G4Ellipsoid, 0 and 0 is no cut, otherwise a cut at 0 is a cut
    h = Ellipsoid{T}(10, 20, 30, 0, 30)                                      # upper half
    @test capacity(h) ≈ capacity(s) / 2
    @test extent(h) == (Point3{T}(-10, -20, 0), Point3{T}(10, 20, 30))
    @test distance_to_in(h, Point3{T}(0, 0, -50), vz) ≈ 50
    @test distance_to_out(h, Point3{T}(0, 0, 1), -vz) ≈ 1
    @test normal(h, Point3{T}(1, 1, 0)) ≈ -vz
    @test normal(h, Point3{T}(10, 0, 0)) ≈ normalize(Vector3{T}(1, 0, -1))   # edge of the cut
    c = Ellipsoid{T}(10, 20, 30, 15, 60)                                     # cut above the centre, top cut ignored
    @test c.ztop == 30
    @test extent(c)[2][1] ≈ 10 * sqrt(1 - 0.25)
    @test capacity(c) ≈ π * 10 * 20 * 30 * (1 - 0.5)^2 * (2 + 0.5) / 3        # cap of height 15
    @test_throws ArgumentError Ellipsoid{T}(10, 20, 30, 10, 5)
    @test_throws ArgumentError Ellipsoid{T}(10, 20, 30, 30, 40)
end

@testset "EllipticalTube and Ellipsoid in GDML and the flat model{$T}" for T in (Float64, Float32)
    file = tempname() * ".gdml"
    write(file, """
    <?xml version="1.0" encoding="UTF-8"?>
    <gdml>
      <materials>
        <material name="Water" Z="1"><D value="1"/><atom value="1"/></material>
      </materials>
      <solids>
        <box name="WorldBox" x="1000" y="1000" z="1000"/>
        <eltube name="et" lunit="cm" dx="3" dy="2" dz="5"/>
        <ellipsoid name="el" lunit="cm" ax="1" by="2" cz="3"/>
        <ellipsoid name="half" lunit="cm" ax="1" by="2" cz="3" zcut1="0" zcut2="3"/>
        <union name="head"><first ref="et"/><second ref="half"/><position name="p" z="50"/></union>
      </solids>
      <structure>
        <volume name="ET"><materialref ref="Water"/><solidref ref="et"/></volume>
        <volume name="EL"><materialref ref="Water"/><solidref ref="el"/></volume>
        <volume name="HEAD"><materialref ref="Water"/><solidref ref="head"/></volume>
        <volume name="World">
          <materialref ref="Water"/><solidref ref="WorldBox"/>
          <physvol><volumeref ref="ET"/><position name="p1" x="-200"/></physvol>
          <physvol><volumeref ref="EL"/></physvol>
          <physvol><volumeref ref="HEAD"/><position name="p3" x="200"/></physvol>
        </volume>
      </structure>
      <setup name="Default" version="1.0"><world ref="World"/></setup>
    </gdml>
    """)
    w = @test_logs read_gdml(file, T)
    rm(file)
    vols = Dict(d.volume.label => d.volume for d in w.daughters)
    @test vols["ET"].shape isa EllipticalTube{T} && capacity(vols["ET"].shape) ≈ 2π * 30 * 20 * 50
    @test vols["EL"].shape isa Ellipsoid{T} && capacity(vols["EL"].shape) ≈ 4π / 3 * 10 * 20 * 30
    @test vols["HEAD"].shape.right.zbottom == 0                                # half ellipsoid
    model, index = close_geometry(w; with_index=true)
    s = locate(model, Point3{T}(-200, 15, 0))
    @test index.volumes[s.volume].label == "ET"
    s = locate(model, Point3{T}(200, 0, 70))                                 # in the half ellipsoid
    @test index.volumes[s.volume].label == "HEAD"
    s = locate(model, Point3{T}(0, 0, -100))
    step, s = compute_step(model, s, Point3{T}(0, 0, -100), Vector3{T}(0, 0, 1), T(Inf))
    @test step ≈ 70 atol = 10Geom4hep.tolerance(T)
    @test index.volumes[s.volume].label == "EL"
end
