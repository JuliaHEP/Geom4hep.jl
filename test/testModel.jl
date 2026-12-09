using Random

# tree volumes in the order used by close_geometry (preorder, shared volumes once)
function volume_order(world)
    vols = Any[]; seen = IdDict{Any,Bool}()
    walk(v) = (haskey(seen, v) && return; seen[v] = true; push!(vols, v); foreach(d -> walk(d.volume), v.daughters))
    walk(world)
    return vols
end

@testset "GeometryModel{$T}" for T in (Float64, Float32)
    P(x, y, z) = Point3{T}(x, y, z)
    tr(x, y, z) = Transformation3D{T}(x, y, z)
    mat = Material{T}("mat"; density=1)

    @testset "boolean shapes as CSG" begin
        b = Box{T}(1, 1, 1)
        chain = BooleanUnion(BooleanUnion(BooleanUnion(b, b, tr(2, 0, 0)), b, tr(4, 0, 0)), b, tr(6, 0, 0))
        sub = BooleanSubtraction(BooleanSubtraction(Box{T}(10, 10, 10), b, tr(2, 0, 0)), b, tr(-2, 0, 0))
        world = Volume{T}("world", Box{T}(100, 100, 100), mat)
        place_daughter!(world, tr(0, 0, 0), Volume{T}("chain", chain, mat))
        place_daughter!(world, tr(0, 50, 0), Volume{T}("sub", sub, mat))
        m = close_geometry(world)
        kinds = eltype.(m.shapes)
        @test Geom4hep.FlatCSG{T} in kinds
        @test count(==(Geom4hep.FlatCSG{T}), kinds) == 1
        @test length(m.shapes[findfirst(==(Geom4hep.FlatCSG{T}), kinds)]) == 2     # two boolean shapes
        @test length(m.csg_components) == 4 + 3                    # 4 union components + box minus 2 boxes
        @test length(m.csg_program) == (4 + 3) + (3 + 2)            # components + operations
        @test Box{T} in kinds && length(m.shapes[findfirst(==(Box{T}), kinds)]) == 3   # world, b, big box
        rng = MersenneTwister(1)
        for (k, v) in enumerate(volume_order(world))
            lo, hi = extent(v.shape)
            for _ in 1:500
                p = Point3{T}(lo .- 1 .+ (hi .- lo .+ 2) .* rand(rng, T, 3))
                @test inside(v.shape, p) == shape_call(inside, m, m.volumes[k].shape, p)
            end
        end
    end

    @testset "two-component booleans" begin
        # flat booleans of two components (fast path of distance_to_out for A - B and A ∩ B) against the tree shapes
        rot(x, y, z, a, b, c) = Transformation3D{T}(x, y, z, RotXYZ{T}(a, b, c))
        shapes = [BooleanSubtraction(Box{T}(350, 350, 25), Tube{T}(0, 32, 50, 0, 2π), tr(0, 0, 0)),
                  BooleanSubtraction(Tube{T}(5, 20, 20, 0, 2π), Box{T}(8, 8, 30), rot(10, 0, 0, 0, 0, 0.5)),
                  BooleanSubtraction(Sphere{T}(0, 20, 0, 2π, 0, π), Box{T}(10, 10, 10), tr(15, 0, 0)),
                  BooleanIntersection(Box{T}(20, 20, 20), Sphere{T}(10, 25, 0, 2π, 0, π), tr(0, 0, 5)),
                  BooleanIntersection(Tube{T}(0, 20, 20, 0, 2π), Box{T}(15, 15, 15), rot(3, 0, 0, 0.4, 0, 0.7)),
                  BooleanUnion(Box{T}(10, 10, 10), Tube{T}(0, 5, 20, 0, 2π), tr(0, 0, 0))]
        world = Volume{T}("world", Box{T}(1000, 1000, 1000), mat)
        foreach(s -> place_daughter!(world, tr(0, 0, 0), Volume{T}("s", s, mat)), shapes)
        m = close_geometry(world)
        rng = MersenneTwister(3)
        nbad = ninside = nnormal = 0
        for (k, s) in enumerate(shapes), _ in 1:2000
            ref = m.volumes[k+1].shape
            lo, hi = extent(s)
            p = Point3{T}(lo .- 2 .+ (hi .- lo .+ 4) .* rand(rng, T, 3))
            d = Vector3{T}(normalize(randn(rng, 3))...)
            pos = inside(s, p)
            nbad += pos != shape_call(inside, m, ref, p)
            pos == kInside || continue
            ninside += 1
            dist = distance_to_out(s, p, d)
            nbad += !isapprox(dist, shape_call(distance_to_out, m, ref, p, d); atol=10push_tolerance(T), rtol=1e-4)
            n = shape_call(normal, m, ref, p + dist * d)          # at the exit point, along the ray
            nnormal += isapprox(norm(n), 1; rtol=1e-3) && n ⋅ d > 0
        end
        @test nbad == 0
        @test nnormal == ninside
    end

    @testset "chains of subtractions" begin
        # A - B₁ - B₂ - ... in the flat model (fast paths of distance_to_in and distance_to_out) against
        # the tree shapes (the algorithms of Geant4), and the detection of the chains
        rot(x, y, z, a, b, c) = Transformation3D{T}(x, y, z, RotXYZ{T}(a, b, c))
        S(a, b, t) = BooleanSubtraction(a, b, t)
        shapes = [S(S(Box{T}(30, 20, 10), Tube{T}(0, 5, 20, 0, 2π), tr(-12, 0, 0)), Tube{T}(0, 5, 20, 0, 2π), tr(12, 0, 0)),
                  S(S(S(Tube{T}(10, 40, 15, 0, 2π), Box{T}(5, 50, 5), rot(0, 0, 0, 0, 0, 0.3)), Box{T}(50, 3, 30), tr(0, 20, 0)),
                    Sphere{T}(0, 12, 0, 2π, 0, π), tr(30, 0, 15)),
                  S(S(Trd{T}(25, 25, 195, 455, 99), Box{T}(10, 100, 50), tr(0, 0, 20)), Tube{T}(0, 20, 30, 0, 2π), rot(0, -150, 0, π/2, 0, 0)),
                  S(Polycone{T}([0, 0, 0], [10, 20, 10], [-20, 0, 20], 0, 2π), Box{T}(5, 5, 30), tr(0, 0, 0)),
                  BooleanUnion(S(Box{T}(10, 10, 10), Box{T}(5, 5, 20), tr(0, 0, 0)), Box{T}(2, 2, 2), tr(20, 0, 0))]   # not a chain
        world = Volume{T}("world", Box{T}(2000, 2000, 2000), mat)
        foreach(s -> place_daughter!(world, tr(0, 0, 0), Volume{T}("s", s, mat)), shapes)
        m = close_geometry(world)
        csgs = m.shapes[findfirst(==(Geom4hep.FlatCSG{T}), eltype.(m.shapes))]
        @test [c.kind for c in csgs] == [fill(Geom4hep.CSG_SUBCHAIN, 4); Geom4hep.CSG_GENERIC]
        rng = MersenneTwister(5)
        nbad = nin = nout = 0
        for (k, s) in enumerate(shapes), i in 1:3000
            ref = m.volumes[k+1].shape
            lo, hi = extent(s)
            p = Point3{T}(lo .- 5 .+ (hi .- lo .+ 10) .* rand(rng, T, 3))
            d = Vector3{T}(normalize(randn(rng, 3))...)
            i % 2 == 0 && (d = Vector3{T}(normalize((lo + hi) / 2 - p + Vector3{T}(randn(rng, T, 3)...))...))   # aimed at it
            pos = inside(s, p)
            nbad += pos != shape_call(inside, m, ref, p)
            if pos == kInside
                nout += 1
                nbad += !isapprox(distance_to_out(s, p, d), shape_call(distance_to_out, m, ref, p, d); atol=10push_tolerance(T), rtol=1e-4)
            elseif pos == kOutside
                a, b = distance_to_in(s, p, d), shape_call(distance_to_in, m, ref, p, d)
                nin += isfinite(a)
                same = (isinf(a) && isinf(b)) || isapprox(a, b; atol=10push_tolerance(T), rtol=1e-4)
                # a ray that only grazes the shape at the earlier entry (not inside just after it) can
                # be a miss or an entry at the touching point (in single precision a few in 10⁵ rays)
                t = min(a, b)
                nbad += !same && !(isfinite(t) && inside(s, p + (t + 10push_tolerance(T)) * d) != kInside)
            end
        end
        @test nbad == 0
        @test nin > 2000 && nout > 1000                              # entries and exits were tested
    end

    @testset "unions of components" begin
        # MultiUnions and chains of unions in the flat model: the kind, the BVH, the agreement with the
        # generic algorithm (the previous one), and the safeties of unions and chains of subtractions
        rng = MersenneTwister(6)
        mus = map(1:3) do _
            mu = MultiUnion{T}()
            for i in 1:30
                pos = rand(rng, T, 3) .* 40 .- 20
                sh = rand(rng, Bool) ? Box{T}((1 .+ 4 .* rand(rng, T, 3))...) : Tube{T}(0, 2 + 3rand(rng), 2 + 4rand(rng), 0, 2π)
                add_component!(mu, sh, Transformation3D{T}(pos..., RotXYZ{T}((rand(rng, T, 3) .* T(π))...)))
            end
            mu
        end
        U(a, b, t) = BooleanUnion(a, b, t)
        chainu = U(U(Box{T}(5, 5, 5), Tube{T}(0, 3, 10, 0, 2π), tr(4, 0, 0)), Sphere{T}(0, 4), tr(-5, 0, 3))
        sub = BooleanSubtraction(BooleanSubtraction(Box{T}(10, 10, 10), Tube{T}(0, 3, 20, 0, 2π), tr(3, 0, 0)), Box{T}(2, 20, 2), tr(-4, 0, 0))
        shapes = [mus; chainu; sub]
        world = Volume{T}("world", Box{T}(2000, 2000, 2000), mat)
        foreach(s -> place_daughter!(world, tr(0, 0, 0), Volume{T}("s", s, mat)), shapes)
        m = close_geometry(world)
        csgs = m.shapes[findfirst(==(Geom4hep.FlatCSG{T}), eltype.(m.shapes))]
        @test [c.kind for c in csgs] == [fill(Geom4hep.CSG_UNIONS, 4); Geom4hep.CSG_SUBCHAIN]
        @test all(c -> (c.bvh > 0) == (c.kind == Geom4hep.CSG_UNIONS), csgs)
        generic(c) = typeof(c)(c.model, Geom4hep.FlatCSG{T}(c.csg.first_comp, c.csg.ncomp, c.csg.first_op, c.csg.nops,
                                                             c.csg.aabb, Geom4hep.CSG_GENERIC, Int32(0)))
        close(a, b) = (isinf(a) && isinf(b)) || (a < 0 && b < 0) || isapprox(a, b; atol=10push_tolerance(T), rtol=1e-4)
        nbad = nsafety = 0
        for (k, s) in enumerate(shapes), _ in 1:1500
            c = Geom4hep.shape_call(identity, m, m.volumes[k+1].shape)
            g = generic(c)
            lo, hi = extent(s)
            p = Point3{T}(lo .- 2 .+ (hi .- lo .+ 4) .* rand(rng, T, 3))
            d = Vector3{T}(normalize(randn(rng, 3))...)
            pos = inside(c, p)
            nbad += pos != inside(g, p)
            nbad += !close(distance_to_in(c, p, d), distance_to_in(g, p, d))
            pos == kInside && (nbad += !close(distance_to_out(c, p, d), distance_to_out(g, p, d)))
            # safeties: lower bounds of the distances, negative on the wrong side
            if pos == kOutside
                si = safety_to_in(c, p)
                nsafety += !(si > 0 && all(_ -> (e = Vector3{T}(normalize(randn(rng, 3))...); distance_to_in(g, p, e) >= si - 10tolerance(T)), 1:5))
            elseif pos == kInside
                so = safety_to_out(c, p)
                nsafety += !(safety_to_in(c, p) < 0 && so >= 0 && all(_ -> (e = Vector3{T}(normalize(randn(rng, 3))...); distance_to_out(g, p, e) >= so - 10tolerance(T)), 1:5))
            end
        end
        @test nbad == 0
        @test nsafety == 0
    end

    @testset "GDML models" begin
        for f in ("boxes.gdml", "polycones.gdml", "polyhedra.gdml", "torus.gdml", "cuttubes.gdml", "booleans.gdml")
            world = read_gdml(joinpath(@__DIR__, "..", "examples", f), T)
            m = close_geometry(world)
            vols = volume_order(world)
            @test length(m.volumes) == length(vols)
            @test length(m.placements) == sum(v -> length(v.daughters), vols)
            rng = MersenneTwister(2)
            nbad = 0
            for (k, v) in enumerate(vols), _ in 1:100
                lo, hi = extent(v.shape)
                p = Point3{T}(lo .+ (hi .- lo) .* rand(rng, T, 3))
                d = Vector3{T}(normalize(randn(rng, 3))...)
                ref = m.volumes[k].shape
                pos = inside(v.shape, p)
                nbad += pos != shape_call(inside, m, ref, p)
                if pos == kInside
                    nbad += !isapprox(distance_to_out(v.shape, p, d), shape_call(distance_to_out, m, ref, p, d); atol=10push_tolerance(T), rtol=1e-4)
                elseif pos == kOutside
                    nbad += !isapprox(distance_to_in(v.shape, p, d), shape_call(distance_to_in, m, ref, p, d); atol=10push_tolerance(T), rtol=1e-4)
                end
            end
            @test nbad == 0
        end
    end

    @testset "polycone views" begin
        world = read_gdml(joinpath(@__DIR__, "..", "examples", "polycones.gdml"), T)
        m = close_geometry(world)
        @test !isempty(m.cones)
        @test Geom4hep.FlatPolycone{T} in eltype.(m.shapes)
        @test all(isbitstype, eltype.(m.shapes))
    end
end

@testset "Segments of large spheres{$T}" for T in (Float64, Float32)
    # A flat mirror of the LHCb RICH1 (a 6 mm thick segment of a sphere of 2.65 km), placed alone and
    # as a boolean component, with values representable in Float32: the Float32 model must agree with
    # the Float64 one, which needs the frame of the segment to be moved near it (see `recenter`)
    d = π/180
    args = Float64.(Float32.((2654100, 2654106, -0.0047492828268044d, 0.00949856565360501d, 89.996006284901d, 0.007987430197998d)))
    function model(F)
        mat = Material{F}("mat"; density=1)
        world = Volume{F}("world", Box{F}(3000, 3000, 3000), mat)
        mirror = Sphere{F}(args...)
        # a rotation of -π/2 around y, exact (RotXYZ in Float32 has cos = -4.4e-8, which moves the
        # segment by 0.1 mm with a translation of 2.65 km: a different geometry than in Float64)
        R = RotMatrix3{F}(F[0 0 -1; 0 1 0; 1 0 0])
        place_daughter!(world, Transformation3D{F}(R, Vector3{F}(-186.5, 219, 2654103)), Volume{F}("mirror", mirror, mat))
        cut = BooleanIntersection(mirror, Box{F}(100, 100, 100), Transformation3D{F}(2654103, 0, 0))
        place_daughter!(world, Transformation3D{F}(R, Vector3{F}(-186.5, -500, 2654103)), Volume{F}("cut", cut, mat))
        return close_geometry(world)
    end
    m, m64 = model(T), model(Float64)
    @test all(p -> norm(p.transformation.translation) < 1000, m.placements)      # frames near the segments
    rng = MersenneTwister(2)
    # the θ and ϕ boundaries of a shifted sphere are rounded to |C|⋅eps (0.3 mm in Float32): a ray
    # near the edges of the segment can enter it at a different point or miss it
    nhit, nbad = 0, 0
    for i in 1:500, y in (219, -500)
        dir = normalize(Vector3{Float64}(0.2randn(rng), 0.2randn(rng), -1))
        target = Point3{Float64}(-186.5 + 150(2rand(rng) - 1), y + 150(2rand(rng) - 1), 0)
        p = target - 400 * dir
        s, s64 = locate(m, Point3{T}(p)), locate(m64, p)
        step, s = compute_step(m, s, Point3{T}(p), Vector3{T}(dir), T(1e4))
        step64, s64 = compute_step(m64, s64, p, dir, 1e4)
        step64 < 1e4 || continue
        nhit += 1
        err = s.volume == s64.volume ? abs(step - step64) : Inf
        err > 1e-3 && (nbad += 1)
    end
    @test nhit > 200
    @test nbad <= nhit ÷ 100
end

@testset "Navigator{$T}" for T in (Float64, Float32)
    mat   = Material{T}("vacuum"; density=0)
    world = Volume{T}("world", Box{T}(100, 100, 100), mat)
    inner = Volume{T}("inner", Box{T}(10, 10, 10), Material{T}("iron"; density=7.87))
    core  = Volume{T}("core", Box{T}(2, 2, 2), Material{T}("lead"; density=11.35))
    place_daughter!(inner, Transformation3D{T}(0, 0, 0), core)
    place_daughter!(world, Transformation3D{T}(0, 0, 0), inner)
    place_daughter!(world, Transformation3D{T}(50, 0, 0), inner)
    m = close_geometry(world; bvh_threshold=1)          # also exercise the BVH with few daughters

    @test locate(m, Point3{T}(0, 0, 0)).volume == 3     # world=1, inner=2, core=3 (preorder)
    @test locate(m, Point3{T}(55, 0, 0)).volume == 2
    @test locate(m, Point3{T}(30, 0, 0)).volume == 1
    @test !in_world(locate(m, Point3{T}(300, 0, 0)))
    @test locate(m, Point3{T}(51, 1, 1)).depth == 2

    point, dir = Point3{T}(-90, 0, 0), Vector3{T}(1, 0, 0)
    s = locate(m, point)
    steps, vols = T[], Int32[]
    while in_world(s) && length(steps) < 50
        step, s = compute_step(m, s, point, dir, T(1e6))
        push!(steps, step)
        point += step * dir
        in_world(s) && push!(vols, s.volume)
    end
    @test steps ≈ T[80, 8, 4, 8, 30, 8, 4, 8, 40] atol = 10push_tolerance(T)
    @test vols == Int32[2, 3, 2, 1, 2, 3, 2, 1]

    # step limited by step_limit: same state
    s0 = locate(m, Point3{T}(-90, 0, 0))
    step, s1 = compute_step(m, s0, Point3{T}(-90, 0, 0), dir, T(5))
    @test step == 5 && s1 == s0

    # X-ray: rays along z through the world; pixels on the axis x=y=0 cross 20 iron + 4 lead (- 4 iron)
    u, v, img, ns = xray(m, 3, 201)
    i, j = argmin(abs.(u)), argmin(abs.(v))
    @test img[i, j] ≈ 16 * T(7.87) + 4 * T(11.35) rtol = 1e-3
    @test maximum(img) ≈ img[i, j] rtol = 1e-3
    @test minimum(img) == 0
end

@testset "Navigation at surfaces{$T}" for T in (Float64, Float32)
    # a daughter sharing the inner surface of its mother, crossed by rays at grazing angles: the
    # point pushed into the mother is still on the surface of the daughter, which must be entered
    world  = Volume{T}("world", Box{T}(5000, 5000, 100), Material{T}("vacuum"; density=0))
    mother = Volume{T}("mother", Tube{T}(3800, 4000, 50, 0, 2π), Material{T}("air"; density=1))
    inner  = Volume{T}("inner", Tube{T}(3800, 3900, 50, 0, 2π), Material{T}("iron"; density=10))
    place_daughter!(mother, Transformation3D{T}(0, 0, 0), inner)
    place_daughter!(world, Transformation3D{T}(0, 0, 0), mother)
    m = close_geometry(world)
    nbad = 0
    for y in range(T(3700), T(3799), length=200)
        p, d = Point3{T}(-4500, y, 0), Vector3{T}(1, 0, 0)
        s = locate(m, p)
        mass = zero(T)
        while in_world(s)
            ρ = m.materials[material_index(m, s)].density
            step, s = compute_step(m, s, p, d, T(Inf))
            p += step * d
            mass += step * ρ
        end
        x(r) = sqrt(r^2 - y^2)
        expected = 2 * (10 * (x(T(3900)) - x(T(3800))) + (x(T(4000)) - x(T(3900))))
        nbad += !isapprox(mass, expected; rtol=1e-3)
    end
    @test nbad == 0

    # the same with boxes (whose distance_to_in on the surface is not exactly 0): a daughter sharing
    # the +y face of its mother, rays entering the mother through that face at grazing angles
    world  = Volume{T}("world", Box{T}(500, 500, 500), Material{T}("vacuum"; density=0))
    mother = Volume{T}("mother", Box{T}(100, 100, 100), Material{T}("air"; density=1))
    inner  = Volume{T}("inner", Box{T}(100, 10, 100), Material{T}("iron"; density=10))
    place_daughter!(mother, Transformation3D{T}(0, 90, 0), inner)
    place_daughter!(world, Transformation3D{T}(0, 0, 0), mother)
    m = close_geometry(world)
    nbad = 0
    for θ in range(T(0.01), T(0.2), length=50), z in (T(-50), T(0), T(50))
        d = Vector3{T}(cos(θ), -sin(θ), 0)
        p = Point3{T}(-50, 100, z) - T(200) * d                # crossing y = 100 at x = -50
        s = locate(m, p)
        mass = zero(T)
        while in_world(s)
            ρ = m.materials[material_index(m, s)].density
            step, s = compute_step(m, s, p, d, T(Inf))
            p += step * d
            mass += step * ρ
        end
        l, L = 20 / sin(θ), 150 / cos(θ)                       # paths to the bottom of the daughter, to x = 100
        expected = l < L ? 10l + (L - l) : 10L
        nbad += !isapprox(mass, expected; rtol=1e-3)
    end
    @test nbad == 0

    # leaving a (non-convex) boolean shape at an angle from its surface: not entering it again there
    u = BooleanUnion(Box{T}(10, 10, 10), Box{T}(10, 50, 50), Transformation3D{T}(30, 0, 0))
    world = Volume{T}("world", Box{T}(100, 100, 100), Material{T}("vacuum"; density=0))
    place_daughter!(world, Transformation3D{T}(0, 0, 0), Volume{T}("u", u, Material{T}("mat"; density=1)))
    m = close_geometry(world)
    nbad = 0
    for y in range(T(-9), T(9), length=50), z in range(T(-9), T(9), length=50)
        p = Point3{T}(10, y, z)                            # on the +x face of the first box
        d = Vector3{T}(1 / 2, 0, sqrt(T(3)) / 2)           # 60° from the normal
        nbad += !isapprox(shape_call(distance_to_in, m, m.volumes[2].shape, p, d), 20; atol=1e-2)
    end
    @test nbad == 0
end

@testset "Navigation in polyhedra{$T}" for T in (Float64, Float32)
    # 18 steel wedges fill the 18-sided air polyhedra HRCF exactly (shared side and end surfaces):
    # a ray must not make a step longer than the tolerances in the air
    world, index = close_geometry(read_gdml(joinpath(@__DIR__, "..", "examples", "polyhedra.gdml"), T); with_index=true)
    m = world
    air = findfirst(v -> v.label == "HRCF", index.volumes)
    rng = MersenneTwister(7)
    nbad = nsteel = 0
    for _ in 1:300
        p = Point3{T}(0, 0, 0) + Vector3{T}((rand(rng, T) * 2 - 1) * 3400, (rand(rng, T) * 2 - 1) * 3400, -1400)
        d = normalize(Vector3{T}(randn(rng, T), randn(rng, T), 1))
        s = locate(m, p)
        n = 0
        while in_world(s) && n < 10_000
            step, s2 = compute_step(m, s, p, d, T(Inf))
            s.volume == air && step > 100push_tolerance(T) && (nbad += 1)
            index.volumes[s.volume].label == "HEC" && (nsteel += 1)
            p += step * d
            s = s2
            n += 1
        end
        @test !in_world(s)
    end
    @test nsteel > 100
    @test nbad == 0
end

# Reference step without the model: the deepest volume of the tree containing the point (pushed along
# the ray), and the smallest of the distance to leave it and the distances to its daughters
function reference_step(world::Volume{T}, point, dir, push) where T
    vol, tolocal = world, one(Transformation3D{T})
    q = point + push * dir
    inside(world.shape, q) == kInside || return nothing
    while true
        next = findfirst(d -> inside(d.volume.shape, d.transformation * (tolocal * q)) == kInside, vol.daughters)
        next === nothing && break
        tolocal = vol.daughters[next].transformation * tolocal
        vol = vol.daughters[next].volume
    end
    lp, ld = tolocal * point, tolocal * dir
    step = distance_to_out(vol.shape, lp, ld)
    for d in vol.daughters
        t = distance_to_in(d.volume.shape, d.transformation * lp, d.transformation * ld)
        t >= 0 && t < step && (step = t)
    end
    return step, vol
end

@testset "Navigator agreement (GDML, flat model)" begin
    T = Float64
    world = read_gdml(joinpath(@__DIR__, "..", "examples", "boxes.gdml"), T)
    m, index = close_geometry(world; with_index=true)
    lo, hi = extent(world.shape)
    rng = MersenneTwister(1234)
    nsteps = nbad = 0
    for _ in 1:200
        p0 = Point3{T}(lo .+ (hi .- lo) .* (T(0.1) .+ T(0.8) .* rand(rng, T, 3)))
        d  = Vector3{T}(normalize(randn(rng, T, 3)))
        s = locate(m, p0)
        p = p0
        while in_world(s)
            ref = reference_step(world, p, d, 2push_tolerance(T))
            ref === nothing && break
            vol = index.volumes[s.volume]
            a, s = compute_step(m, s, p, d, T(1e10))
            nbad += !(vol === ref[2] && isapprox(a, ref[1]; atol=10push_tolerance(T)))
            p += a * d; nsteps += 1
        end
    end
    @test nbad == 0
    @test nsteps > 200
end

@testset "Navigation robustness (cms2018)" begin
    # rays from the origin used to fail with the tree navigator ("Negative distanceToOut")
    T = Float64
    world = read_gdml(joinpath(@__DIR__, "..", "examples", "cms2018.gdml"), T)
    m = close_geometry(world)
    rng = MersenneTwister(1)
    for _ in 1:20
        d = Vector3{T}(normalize(randn(rng, 3))...)
        p = Point3{T}(0, 0, 0)
        s = locate(m, p)
        n = 0
        while in_world(s) && n < 20_000
            step, s = compute_step(m, s, p, d, T(1e10))
            p += step * d
            n += 1
        end
        @test !in_world(s)
        @test n < 20_000
    end
end
