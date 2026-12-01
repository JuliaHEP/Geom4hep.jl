using Random

# Consistency of the distances and safeties on random rays: the shapes with ϕ sectors (convex and
# concave), the cones with a tip, and polycones with tips and steps between their sections
@testset "Sectors and tips{$T}" for T in (Float64, Float32)
    tol = Geom4hep.tolerance(T)
    function check_rays(s; n=1500)
        rng = MersenneTwister(7)
        lo, hi = extent(s)
        span, c, L = hi - lo, (lo + hi) / 2, norm(hi - lo)
        bad_entry = bad_safety = bad_miss = bad_exit = 0
        for _ in 1:n
            p = Point3{T}(lo .+ rand(rng, T, 3) .* span)
            st = inside(s, p)
            if st == Geom4hep.kOutside
                d = normalize(c - p + Vector3{T}(randn(rng, T, 3)) * maximum(span) / 10)
                t = distance_to_in(s, p, d)
                if isinf(t)       # a miss: no point well inside the shape along the ray
                    bad_miss += any(k -> (q = p + (k * 2L / 200) * d; inside(s, q) == Geom4hep.kInside && safety_to_out(s, q) > 1e-3L), 1:200)
                else
                    bad_entry += inside(s, p + t * d) != Geom4hep.kSurface
                    bad_safety += safety_to_in(s, p) > t + 10tol
                end
            elseif st == Geom4hep.kInside
                d = normalize(Vector3{T}(randn(rng, T, 3)))
                t = distance_to_out(s, p, d)
                bad_exit += !(t > 0 && inside(s, p + t * d) == Geom4hep.kSurface && safety_to_out(s, p) <= t + 10tol)
            end
        end
        (entry=bad_entry, safety=bad_safety, miss=bad_miss, exit=bad_exit)
    end
    ok = (entry=0, safety=0, miss=0, exit=0)
    for Δϕ in (2.0, π, 4.0, 2π)
        @test check_rays(Tube{T}(100, 300, 250, 1, Δϕ)) == ok
        @test check_rays(Tube{T}(0, 300, 250, 1, Δϕ)) == ok
        @test check_rays(Cone{T}(100, 300, 100, 200, 250, 1, Δϕ)) == ok
        @test check_rays(Cone{T}(0, 300, 0, 0, 250, 1, Δϕ)) == ok                 # tip at +z
        @test check_rays(Cone{T}(0, 0, 0, 300, 250, 1, Δϕ)) == ok                 # tip at -z
        @test check_rays(Cone{T}(50, 300, 0, 0, 250, 1, Δϕ)) == ok
        @test check_rays(Polycone{T}([100, 100, 100], [100, 300, 100], [500, 1000, 1200], 1, Δϕ)) == ok
        @test check_rays(Polycone{T}([0, 0, 0], [0, 5, 0], [10, 20, 30], 1, Δϕ)) == ok                          # double cone
        @test check_rays(Polycone{T}([10, 10, 15, 15, 10, 10], fill(20, 6), [0, 10, 10, 20, 20, 30], 1, Δϕ)) == ok  # steps
    end
    # safety in a concave sector: a point in the ϕ range, outside rmax (it was the distance to the axis)
    tub = Tube{T}(100, 300, 250, 1, 4)
    p = Point3{T}(332cos(2.3), 332sin(2.3), 0)
    @test safety_to_in(tub, p) ≈ 32 rtol = 1e-5
    # the point on the ϕ face, at the plane between two sections of a polycone, is on the surface
    pc = Polycone{T}([0, 0, 0], [0, 5, 0], [10, 20, 30], 1, 2)
    @test inside(pc, Point3{T}(cos(1), sin(1), 20)) == Geom4hep.kSurface
end
