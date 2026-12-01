using Test
using Geom4hep, LinearAlgebra

@testset "Geom4hep tests" verbose = true begin 
    include("testTransformation3D.jl")
    include("testBox.jl")
    include("testTrd.jl")
    include("testTube.jl")
    include("testCone.jl")
    include("testPolycone.jl")
    include("testPolyhedra.jl")
    include("testGenericPolycone.jl")
    include("testTorus.jl")
    include("testTrap.jl")
    include("testCutTube.jl")
    include("testSphere.jl")
    include("testTessellated.jl")
    include("testEllipsoid.jl")
    include("testBoolean.jl")
    include("testMultiUnion.jl")
    include("testVolume.jl")
    include("testMaterials.jl")
    include("testNormals.jl")
    include("testShapeMesh.jl")
    include("testNavigation.jl")
    include("testModel.jl")
    include("testGDML.jl")
    include("testBenchmark.jl")
end
