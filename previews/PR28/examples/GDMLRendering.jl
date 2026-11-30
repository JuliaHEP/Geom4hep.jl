using Geom4hep, Geom4hep.Units
using GLMakie: GLMakie, Figure, LScene, save, cam3d!, PointLight, DirectionalLight, AmbientLight, RGBf, Vec3f
using Downloads

function find_volume(top, name)
    seen = Set{Int}()
    stack = [top]
    while !isempty(stack)
        vol = pop!(stack)
        vol.id in seen && continue
        push!(seen, vol.id)
        replace(vol.label, r"0x[0-9a-f]+$" => "") == name && return vol
        append!(stack, (d.volume for d in reverse(vol.daughters)))
    end
    error("volume $name not found")
end

function render(vol, file; maxlevel, clip=:xy, eye=nothing, lookat=nothing)
    lo, hi = extent(vol.shape)
    center = (lo .+ hi) ./ 2
    lookat = something(lookat, Tuple(center))
    eye = something(eye, Tuple(center .+ maximum(hi .- lo) .* (1.25, 0.85, -0.7)))
    fig = Figure(size=(1080, 800), backgroundcolor=:black)
    scene = LScene(fig[1, 1]; show_axis=false, scenekw=(; backgroundcolor=:black,
                   lights=[PointLight(RGBf(1, 1, 1), Vec3f(1, 1, 0)),
                           DirectionalLight(RGBf(1, 1, 1), Vec3f(1, 1, 1)),
                           AmbientLight(RGBf(0.5, 0.5, 0.5))]))
    cam3d!(scene.scene; eyeposition=Vec3f(eye...), lookat=Vec3f(lookat...), upvector=Vec3f(0, 1, 0), center=false)
    @time draw!(scene, vol; maxlevel, clip)
    save(file, fig; px_per_unit=1)
    return fig
end

cms = read_gdml(joinpath(pkgdir(Geom4hep), "examples", "cms2018.gdml"), Float32)

render(find_volume(cms, "CMSE"), "cms2018_CMSE.png"; maxlevel=5, eye=(24m, 18m, 10m))

for name in ("Tracker", "MUON", "EBAR")
    render(find_volume(cms, name), "cms2018_$name.png"; maxlevel=5)
end

url = "https://raw.githubusercontent.com/JuliaHEP/Geant4.jl/master/docs/src/examples/LHCb_Upgrade_fullLHCb.gdml"
lhcbfile = joinpath(tempdir(), "LHCb_Upgrade_fullLHCb.gdml")
isfile(lhcbfile) || Downloads.download(url, lhcbfile)
lhcb = read_gdml(lhcbfile, Float32);

render(lhcb, "LHCb.png"; maxlevel=6, eye=(-16m, 12m, -6m), lookat=(0, 0, 9m))

for (name, maxlevel) in (("BeforeMagnetRegion_VP_lvVP", 4), ("BeforeMagnetRegion_Rich1_lvRich1Master", 7),
                         ("BeforeMagnetRegion_UT_lvUT", 7), ("AfterMagnetRegion_Rich2_lvRich2Master", 7),
                         ("DownstreamRegion_Muon_lvMuonBack", 4))
    render(find_volume(lhcb, "_dd_Geometry_" * name), "LHCb_$(split(name, '_')[end]).png"; maxlevel)
end
