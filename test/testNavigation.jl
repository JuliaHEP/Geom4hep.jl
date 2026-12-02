using Random

@testset "BVH{$T}" for T in (Float64, Float32)
    mat = Material{T}("vacuum"; density=0)
    world = Volume{T}("world", Box{T}(1000, 1000, 1000), mat)
    cell = Volume{T}("cell", Box{T}(4, 4, 4), mat)
    for i in -5:5, j in -5:5
        place_daughter!(world, Transformation3D{T}(10i, 10j, 0), cell)
    end
    n = length(world.daughters)
    bvh = build_bvh(world.daughters)
    @test sort(pvolindices(bvh)) == 1:n
    # Only the daughter at the origin is selected when the AABB filter contains the origin
    p = Point3{T}(1, 1, 1)
    sel = pvolindices(x -> Geom4hep.inside(x, p), bvh)
    @test any(world.daughters[i].transformation.translation ≈ Vector3{T}(0, 0, 0) for i in sel)
    @test length(sel) < n
end

@testset "Navigation{$T}" for T in (Float64, Float32)
    mat   = Material{T}("vacuum"; density=0)
    world = Volume{T}("world", Box{T}(100, 100, 100), mat)
    inner = Volume{T}("inner", Box{T}(10, 10, 10), mat)
    core  = Volume{T}("core", Box{T}(2, 2, 2), mat)
    place_daughter!(inner, Transformation3D{T}(0, 0, 0), core)
    place_daughter!(world, Transformation3D{T}(0, 0, 0), inner)
    place_daughter!(world, Transformation3D{T}(50, 0, 0), inner)   # inner centred at x = +50

    for threshold in (0, 100)                     # with BVHs (every volume) and with linear scans
        model, index = close_geometry(world; with_index=true, bvh_threshold=threshold)
        label(s) = index.volumes[s.volume].label
        @test label(locate(model, Point3{T}(0, 0, 0))) == "core"
        @test label(locate(model, Point3{T}(55, 0, 0))) == "inner"
        @test label(locate(model, Point3{T}(30, 0, 0))) == "world"
        @test !in_world(locate(model, Point3{T}(300, 0, 0)))

        # Shoot along +x from x = -90 and record the boundaries crossed
        point = Point3{T}(-90, 0, 0)
        dir   = Vector3{T}(1, 0, 0)
        s = locate(model, point)
        steps, labels = T[], String[]
        while in_world(s) && length(steps) < 50
            step, s = compute_step(model, s, point, dir, T(1e6))
            push!(steps, step)
            point = point + dir * step
            in_world(s) && push!(labels, label(s))
        end
        expected = T[80, 8, 4, 8, 30, 8, 4, 8, 40]   # boundaries at -10,-2,2,10,40,48,52,60,100
        @test length(steps) == length(expected)
        @test all(isapprox.(steps, expected; atol=10push_tolerance(T)))
        @test labels == ["inner", "core", "inner", "world", "inner", "core", "inner", "world"]
    end
end

@testset "Navigator agreement (GDML)" begin
    # the BVHs (with the pruning by the current step) against linear scans of the daughters
    for f in ("boxes.gdml", "booleans.gdml"), T in (Float64, Float32)
        world = read_gdml(joinpath(@__DIR__, "..", "examples", f), T)
        mb, ml = close_geometry(world; bvh_threshold=0), close_geometry(world; bvh_threshold=typemax(Int))
        lo, hi = extent(world.shape)
        rng = MersenneTwister(1234)
        ntotal = nbad = 0
        for _ in 1:200
            p0 = Point3{T}(lo .+ (hi .- lo) .* (T(0.1) .+ T(0.8) .* rand(rng, T, 3)))
            d  = Vector3{T}(normalize(randn(rng, T, 3)))
            sa, sb = locate(mb, p0), locate(ml, p0)
            nbad += sa.volume != sb.volume
            pa, n = p0, 0
            while in_world(sa) && n < 1000
                a, sa = compute_step(mb, sa, pa, d, T(1e10))
                b, sb = compute_step(ml, sb, pa, d, T(1e10))
                nbad += !(a == b && sa.volume == sb.volume)
                pa += d * a; n += 1
            end
            ntotal += n
        end
        @test nbad == 0
        @test ntotal > 100
    end
end
