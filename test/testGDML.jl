@testset "GDML{$T}" for T in (Float64, Float32)
    world = read_gdml(joinpath(@__DIR__, "twoboxes.gdml"), T)
    @test world isa Volume{T}
    @test world.label == "World"
    @test world.shape isa Box{T}
    @test extent(world.shape)[2] ≈ Point3{T}(500, 500, 500)     # 100 cm full length → 500 mm half
    @test world.material.name == "Air"
    @test world.material.density ≈ T(0.00121399936124299)
    @test length(world.material.elements) == 4
    @test world.material.elements[1].name == "Nitrogen"
    @test length(world.material.elements[1].isotopes) == 2
    @test world.material.elements[1].A ≈ T((0.99632 * 14.0031 + 0.00368 * 15.0001) * 1000)   # g/mole
    @test sum(mass_fractions(world.material)) ≈ 1
    @test radiation_length(world.material) ≈ T(301.5e3) rtol = 0.01                       # ~ 301.5 m

    @test length(world.daughters) == 1
    trd = world.daughters[1]
    @test trd.volume.label == "TRD"
    @test trd.volume.shape isa Trd{T}
    @test trd.volume.material.name == "Steel"
    # position (0,0,200) mm, rotation 45° around z
    @test trd.transformation.translation ≈ Vector3{T}(0, 0, 200)
    @test Geom4hep.contains(trd, Point3{T}(0, 0, 200))
    @test !Geom4hep.contains(trd, Point3{T}(0, 0, 0))

    @testset "sphere and optical elements" begin
        w = @test_logs read_gdml(joinpath(@__DIR__, "mirror.gdml"), T)      # no warnings
        mirror = w.daughters[1].volume
        @test mirror.shape isa BooleanIntersection
        @test mirror.shape.left isa Sphere{T}
        model, index = close_geometry(w; with_index=true)
        @test [v.label for v in index.volumes] == ["World", "Mirror"]
        @test [m.name for m in index.materials] == ["Gas", "Glass"]
        # a ray along z from the origin hits the inner surface of the mirror at z = 1500 - 500
        p, d = Point3{T}(0, 0, 0), Vector3{T}(0, 0, 1)
        s = locate(model, p)
        @test index.volumes[s.volume].label == "World"
        step, s = compute_step(model, s, p, d, T(Inf))
        @test step ≈ 1000 atol = 10Geom4hep.tolerance(T)
        @test index.volumes[s.volume].label == "Mirror"
        @test index.materials[material_index(model, s)].name == "Glass"
    end

    @testset "$f" for f in ("boxes.gdml", "booleans.gdml", "cuttubes.gdml", "polycones.gdml", "polyhedra.gdml", "torus.gdml")
        w = read_gdml(joinpath(@__DIR__, "..", "examples", f), T)
        @test w isa Volume{T}
        if f == "booleans.gdml"     # a single boolean solid as world
            @test w.shape isa Geom4hep.BooleanShape
        else
            @test !isempty(w.daughters)
        end
    end
end

@testset "GDML units" begin
    @test Geom4hep._lunit(Dict("lunit" => "cm")) == 10
    @test Geom4hep._lunit(Dict{String,String}()) == 1               # default mm
    @test Geom4hep._aunit(Dict("aunit" => "deg")) ≈ π/180
    @test Geom4hep._aunit(Dict{String,String}()) == 1               # default rad
    @test_throws ArgumentError Geom4hep._lunit(Dict("lunit" => "furlong"))
end

@testset "GDML expressions and defaults{$T}" for T in (Float64, Float32)
    names = Dict("HALFPI" => π/2, "w" => 3.0)
    @test Geom4hep._gdml_eval(names, "2*(HALFPI+0.2*pi)") ≈ 2 * (π/2 + 0.2π)
    @test Geom4hep._gdml_eval(names, "1.*pi") ≈ π                     # "1." is valid in CLHEP, not in Julia
    @test Geom4hep._gdml_eval(names, "w**2 + sqrt(4)") ≈ 11
    @test Geom4hep._gdml_eval(names, "2*cm + 1*m") ≈ 1020             # the units are known
    @test Geom4hep._gdml_eval(names, "-w/2") ≈ -1.5
    @test_throws ArgumentError Geom4hep._gdml_eval(names, "undefined_name * 2")
    @test_throws ArgumentError Geom4hep._gdml_eval(names, "run(`ls`)")       # only arithmetic and math functions
    @test_throws ArgumentError Geom4hep._gdml_eval(names, "1 +")
    dicts = Geom4hep.GDMLDicts{T}()
    @test Geom4hep._num(dicts, T, " 125") == T(125)                   # plain numbers: parsed directly
    @test Geom4hep._num(dicts, T, "0.1") === parse(T, "0.1")

    file = tempname() * ".gdml"
    write(file, """
    <?xml version="1.0" encoding="UTF-8"?>
    <gdml_simple_extension>
      <define>
        <constant name="HALFPI" value="pi/2."/>
        <constant name="TWOPI" value="2.*pi"/>
        <variable name="wextent" value="2000"/>
        <expression name="customangle">2*(HALFPI+0.2*pi)</expression>
        <quantity name="tlen" type="length" value="10" unit="cm"/>
        <position name="shiftx" x="-wextent/8"/>
        <rotation name="rotz" z="90" unit="deg"/>
      </define>
      <materials>
        <material name="Iron" Z="26"><D value="7.87"/><atom value="55.845"/></material>
      </materials>
      <solids>
        <box name="WorldBox" x="wextent" y="wextent" z="wextent"/>
        <tube name="t1" z="tlen" rmax="10" deltaphi="customangle" aunit="rad"/>
        <torus name="tor" rmax="5" rtor="50"/>
        <twistedbox name="et" PhiTwist="1" x="30" y="30" z="30"/>
        <union name="u1"><first ref="t1"/><second ref="et"/><position name="p" x="5"/></union>
        <subtraction name="s1"><first ref="et"/><second ref="t1"/></subtraction>
        <union name="u2"><first ref="et"/><second ref="t1"/></union>
        <intersection name="i1"><first ref="t1"/><second ref="et"/></intersection>
      </solids>
      <structure>
        <volume name="T"><materialref ref="Iron"/><solidref ref="t1"/></volume>
        <volume name="Tor"><materialref ref="Iron"/><solidref ref="tor"/></volume>
        <volume name="U1"><materialref ref="Iron"/><solidref ref="u1"/></volume>
        <volume name="S1"><materialref ref="Iron"/><solidref ref="s1"/></volume>
        <volume name="U2"><materialref ref="Iron"/><solidref ref="u2"/></volume>
        <volume name="I1"><materialref ref="Iron"/><solidref ref="i1"/></volume>
        <volume name="World">
          <materialref ref="Iron"/><solidref ref="WorldBox"/>
          <physvol><volumeref ref="T"/><positionref ref="shiftx"/><rotationref ref="rotz"/></physvol>
          <physvol><volumeref ref="Tor"/><position name="pz" z="100"/></physvol>
          <physvol><volumeref ref="U1"/></physvol>
          <physvol><volumeref ref="S1"/></physvol>
          <physvol><volumeref ref="U2"/></physvol>
          <physvol><volumeref ref="I1"/></physvol>
        </volume>
      </structure>
      <setup name="Default" version="1.0"><world ref="World"/></setup>
    </gdml_simple_extension>
    """)
    w = @test_logs (:warn, r"unsupported shapes") (:warn, r"4 boolean solids") match_mode=:any read_gdml(file, T)
    rm(file)
    @test extent(w.shape)[2] ≈ Point3{T}(1000, 1000, 1000)
    vols = Dict(d.volume.label => d for d in w.daughters)
    t = vols["T"]
    @test t.volume.shape isa Tube{T}
    @test t.volume.shape.rmin == 0 && t.volume.shape.z ≈ 50                # rmin missing: 0; tlen = 100 mm
    @test t.volume.shape.Δϕ ≈ T(2 * (π/2 + 0.2π))
    @test t.transformation.translation ≈ Vector3{T}(-250, 0, 0)            # y and z missing: 0
    @test vols["Tor"].volume.shape.Δϕ ≈ T(2π)                              # deltaphi missing: 2π in any aunit
    @test vols["Tor"].transformation.translation ≈ Vector3{T}(0, 0, 100)
    @test vols["U1"].volume.shape === t.volume.shape                       # union with an unsupported operand
    @test vols["U2"].volume.shape === t.volume.shape                       # union with an unsupported first operand
    # a subtraction from an unsupported solid, and an intersection with one, are empty (NoShape):
    # their volumes, without daughters, are not placed
    @test !haskey(vols, "S1") && !haskey(vols, "I1")

    # the constructors of booleans with an empty operand
    b, n = Box{T}(1, 1, 1), NoShape{T}()
    @test BooleanUnion(b, n) === b && BooleanUnion(n, b) === b && BooleanSubtraction(b, n) === b
    @test BooleanUnion(n, n) === n && BooleanSubtraction(n, n) === n && BooleanIntersection(n, n) === n
    @test_throws ArgumentError BooleanUnion(n, b, Transformation3D{T}(1, 0, 0))
end

@testset "GDML rotations of booleans and physvols{$T}" for T in (Float64, Float32)
    # As in Geant4: the second solid of a boolean is rotated by R (G4Transform3D(R, pos)), a
    # physvol by R⁻¹ (G4Transform3D(R.inverse(), pos)). A slot rotated by 30° about z runs along
    # (cos 30°, sin 30°) in the boolean, and the same slot as a physvol along (cos 30°, -sin 30°).
    file = tempname() * ".gdml"
    write(file, """
    <?xml version="1.0" encoding="UTF-8"?>
    <gdml>
      <materials>
        <material name="Water" Z="1"><D value="1"/><atom value="1"/></material>
      </materials>
      <solids>
        <box name="WorldBox" x="1000" y="1000" z="1000"/>
        <box name="plate" x="100" y="100" z="10"/>
        <box name="slot" x="200" y="10" z="40"/>
        <subtraction name="slotted"><first ref="plate"/><second ref="slot"/>
          <rotation name="r1" z="30" unit="deg"/></subtraction>
      </solids>
      <structure>
        <volume name="Slotted"><materialref ref="Water"/><solidref ref="slotted"/></volume>
        <volume name="Slot"><materialref ref="Water"/><solidref ref="slot"/></volume>
        <volume name="World">
          <materialref ref="Water"/><solidref ref="WorldBox"/>
          <physvol><volumeref ref="Slotted"/></physvol>
          <physvol><volumeref ref="Slot"/><position name="p2" z="200"/><rotation name="r2" z="30" unit="deg"/></physvol>
        </volume>
      </structure>
      <setup name="Default" version="1.0"><world ref="World"/></setup>
    </gdml>
    """)
    w = read_gdml(file, T)
    rm(file)
    vols = Dict(d.volume.label => d for d in w.daughters)
    s = vols["Slotted"].volume.shape
    @test inside(s, Point3{T}(40, 40tan(π / 6), 0)) == Geom4hep.kOutside     # in the slot
    @test inside(s, Point3{T}(40, -40tan(π / 6), 0)) == Geom4hep.kInside
    t = vols["Slot"].transformation
    @test inside(vols["Slot"].volume.shape, t * Point3{T}(80cos(π / 6), -80sin(π / 6), 200)) == Geom4hep.kInside
    @test inside(vols["Slot"].volume.shape, t * Point3{T}(80cos(π / 6), 80sin(π / 6), 200)) == Geom4hep.kOutside
end

@testset "GDML reflections{$T}" for T in (Float64, Float32)
    # reflection.gdml: a body with a mark (a tube segment without the quadrant x > 0, y < 0) at
    # (20, 0, 30), placed at x = 200, and at x = -200 reflected (scale z = -1) and rotated by 90° about
    # z (x -> R⁻¹ S x + position, with R⁻¹ = RotZ(-90°))
    w = @test_logs read_gdml(joinpath(@__DIR__, "reflection.gdml"), T)        # no warnings
    t1, t2 = w.daughters[1].transformation, w.daughters[2].transformation
    @test det(Matrix(t1.rotation)) ≈ 1 && det(Matrix(t2.rotation)) ≈ -1
    model, index = close_geometry(w; with_index=true)
    label(p) = index.volumes[locate(model, Point3{T}(p...)).volume].label
    @test label((225, 5, 38)) == "G4R_Mark" && label((225, -5, 30)) == "G4R_Body"      # not reflected
    # reflected: the mark local point (5, 5, 8) is at (-195, -25, -38), and (5, -5, 0) (in the
    # missing quadrant) at (-205, -25, -30)
    @test label((-195, -25, -38)) == "G4R_Mark" && label((-205, -25, -30)) == "G4R_Body"
    @test label((-195, -25, 38)) == "G4R_Body"                                         # where it would be without the reflection
    s = locate(model, Point3{T}(-195, -25, -38))
    @test s.tolocal * Point3{T}(-195, -25, -38) ≈ Point3{T}(5, 5, 8)                  # composed transformations
    @test det(Matrix(s.tolocal.rotation)) ≈ -1
end

@testset "GDML multiUnion{$T}" for T in (Float64, Float32)
    # nodes placed as the second solid of a boolean (G4Transform3D(R, position)): a slot rotated by 30°
    # about z runs along (cos 30°, sin 30°)
    file = tempname() * ".gdml"
    write(file, """
    <?xml version="1.0" encoding="UTF-8"?>
    <gdml>
      <define><position name="shift" x="100"/><rotation name="r30" z="30" unit="deg"/></define>
      <materials><material name="Water" Z="1"><D value="1"/><atom value="1"/></material></materials>
      <solids>
        <box name="WorldBox" x="1000" y="1000" z="1000"/>
        <box name="cube" x="20" y="20" z="20"/>
        <box name="slot" x="200" y="10" z="40"/>
        <multiUnion name="mu">
          <multiUnionNode name="n1"><solid ref="cube"/><positionref ref="shift"/></multiUnionNode>
          <multiUnionNode name="n2"><solid ref="slot"/><rotationref ref="r30"/></multiUnionNode>
        </multiUnion>
      </solids>
      <structure>
        <volume name="MU"><materialref ref="Water"/><solidref ref="mu"/></volume>
        <volume name="World"><materialref ref="Water"/><solidref ref="WorldBox"/><physvol><volumeref ref="MU"/></physvol></volume>
      </structure>
      <setup name="Default" version="1.0"><world ref="World"/></setup>
    </gdml>
    """)
    w = @test_logs read_gdml(file, T)
    rm(file)
    mu = w.daughters[1].volume.shape
    @test mu isa MultiUnion{T} && ncomponents(mu) == 2
    @test inside(mu, Point3{T}(100, 0, 0)) == Geom4hep.kInside                       # the cube, shifted
    @test inside(mu, Point3{T}(40, 40tan(π / 6), 0)) == Geom4hep.kInside              # along the slot
    @test inside(mu, Point3{T}(40, -40tan(π / 6), 0)) == Geom4hep.kOutside
    m = close_geometry(w)
    s = locate(m, Point3{T}(40, 40tan(π / 6), 0))
    @test s.volume == 2                                                                 # in the multiUnion volume
end
