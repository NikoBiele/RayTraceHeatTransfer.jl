module RayTraceHeatTransferMakieExt

using GeometryBasics
using Makie
using RayTraceHeatTransfer
import RayTraceHeatTransfer: PolyFace3D, PolyVolume2D, plotMesh, plotField,
                             SurfaceDomain3D, DomainPlot3D, plotDomain3D

include("plotMesh.jl")
include("plotField.jl")
include("plotDomain3D.jl")

end