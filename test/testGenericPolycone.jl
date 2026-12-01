@testset "GenericPolycone and GenericPolyhedra{$T}" for T in (Float64, Float32)
    # exact volume of the revolution of an (r, z) polygon over Δϕ (Pappus): area × centroid radius × Δϕ
    function pappus(r, z, Δϕ)
        A = Cr = 0.0
        for i in eachindex(r)
            j = mod1(i + 1, length(r))
            c = r[i] * z[j] - r[j] * z[i]
            A += c; Cr += (r[i] + r[j]) * c
        end
        abs(A / 2) * Cr / (3A) * Δϕ
    end
    profiles = (([0, 5, 0], [10, 20, 30]),                                         # double cone
                ([100, 300, 100], [500, 1000, 1200]),
                ([0, 9, 5, 0], [-12, -12, 12, 12]),
                ([10, 20, 20, 15, 15, 20, 20, 10], [0, 0, 10, 10, 20, 20, 30, 30]))     # steps
    for (r, z) in profiles, (ϕ₀, Δϕ) in ((0, 2π), (1, 4))
        g = GenericPolycone{T}(ϕ₀, Δϕ, r, z)
        @test g isa Polycone{T}
        @test capacity(g) ≈ pappus(r, z, Δϕ) rtol = 100eps(T)
        @test capacity(GenericPolycone{T}(ϕ₀, Δϕ, reverse(r), reverse(z))) ≈ capacity(g)   # any order
        n = 7
        h = GenericPolyhedra{T}(ϕ₀, Δϕ, n, r, z)                     # r: radius of the corners
        @test h isa Polyhedra{T}
        α = Δϕ / n
        @test capacity(h) ≈ pappus(r, z, Δϕ) * n * sin(α) / Δϕ rtol = 100eps(T)
    end
    # a cut in the profile at the same z: two separate pieces
    @test_throws ArgumentError GenericPolycone{T}(0, 2π, [10, 30, 30, 25, 25, 15, 15, 10], [0, 0, 10, 10, 2, 2, 10, 10])
    @test_throws ArgumentError GenericPolycone{T}(0, 2π, [0, 5], [10, 20])

    file = tempname() * ".gdml"
    write(file, """
    <?xml version="1.0" encoding="UTF-8"?>
    <gdml>
      <materials><material name="Water" Z="1"><D value="1"/><atom value="1"/></material></materials>
      <solids>
        <box name="WorldBox" x="1000" y="1000" z="1000"/>
        <genericPolycone name="gpc" startphi="0" deltaphi="360" aunit="deg" lunit="cm">
          <rzpoint r="0" z="1"/><rzpoint r="0.5" z="2"/><rzpoint r="0" z="3"/>
        </genericPolycone>
        <genericPolyhedra name="gph" startphi="0" deltaphi="90" numsides="3" aunit="deg" lunit="cm">
          <rzpoint r="0" z="1"/><rzpoint r="0.5" z="2"/><rzpoint r="0" z="3"/>
        </genericPolyhedra>
      </solids>
      <structure>
        <volume name="PC"><materialref ref="Water"/><solidref ref="gpc"/></volume>
        <volume name="PH"><materialref ref="Water"/><solidref ref="gph"/></volume>
        <volume name="World">
          <materialref ref="Water"/><solidref ref="WorldBox"/>
          <physvol><volumeref ref="PC"/><position name="p1" x="-200"/></physvol>
          <physvol><volumeref ref="PH"/><position name="p2" x="200"/></physvol>
        </volume>
      </structure>
      <setup name="Default" version="1.0"><world ref="World"/></setup>
    </gdml>
    """)
    w = @test_logs read_gdml(file, T)
    rm(file)
    vols = Dict(d.volume.label => d.volume.shape for d in w.daughters)
    @test capacity(vols["PC"]) ≈ 2π * 25 * 10 / 3
    @test capacity(vols["PH"]) ≈ pappus([0, 5, 0], [10, 20, 30], π/2) * 3 * sin(π/6) / (π/2)
end
