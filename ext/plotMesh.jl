"""
    plotMesh(ax, domain::RayTracingDomain2D; supervolumes = false, wallNumbers = [],
             volumeNumbers = [], color = :lightblue, strokecolor = :black,
             strokewidth = 1)

Draw the mesh of a 2D domain into the axis `ax`, to inspect it before tracing. The
spines of the axis are hidden.

# Keyword arguments
- `supervolumes`: draw the regions the domain was built from, each labelled with
  its number, in place of the cells.
- `volumeNumbers`: the numbers of the cells to label; cell 3 is labelled `g3`.
- `wallNumbers`: the numbers of the wall elements to label; wall element 3 is
  labelled `w3`.
- `color`: the fill colour of the cells.
- `strokecolor`, `strokewidth`: colour and width of the outlines.

Cells and wall elements carry the numbers they have in the exchange factors, so
the labels show which row belongs to which element. For a 3D domain see
[`plotDomain3D`](@ref).

# Example
    fig = Figure()
    ax = Axis(fig[1, 1]; aspect = DataAspect())
    plotMesh(ax, domain; volumeNumbers = 1:5, wallNumbers = 1:4)
    fig
"""
function RayTraceHeatTransfer.plotMesh(ax, domain::RayTracingDomain2D;
                                       supervolumes=false, wallNumbers=[],
                                       volumeNumbers=[], color=:lightblue,
                                       strokecolor=:black, strokewidth=1)

    function plot_volume(ax, volume::PolyVolume2D, index=nothing)
        Makie.poly!(ax, Point2f[volume.vertices...], color=(color, 0.5), strokecolor=strokecolor, strokewidth=strokewidth)
        if index !== nothing
            Makie.text!(ax, "g$(index)", position=volume.midPoint, space = :data)
        end
        # arrows!(ax, Point2f[volume.wallMidPoints...], Point2f[volume.outwardNormals...], color=:black, lengthscale=0.1)
        # text!(ax, String[[volume.solidWalls[i] ? "solid" : "gas" for i in 1:length(volume.wallMidPoints)]...], position=volume.wallMidPoints, align=(:center, :center), space = :data)
        # text!(ax, "$(volume.T_g)", position=volume.midPoint, align=(:center, :center), space = :data)
        # text!(ax, String[["$(volume.T_w[i])" for i in 1:length(volume.wallMidPoints)]...], position=[volume.wallMidPoints[i] for i = 1:length(volume.wallMidPoints)], align=(:center, :center), space = :data)

    end

    function plot_surface(ax, volume::PolyVolume2D, index=nothing, wallNumber=nothing)
        # poly!(ax, Point2f[volume.vertices...], color=(color, 0.5), strokecolor=strokecolor, strokewidth=strokewidth)
        if index !== nothing && wallNumber !== nothing
            Makie.text!(ax, "w$(index)", position=volume.wallMidPoints[wallNumber], space = :data)
        end
        # arrows!(ax, Point2f[volume.wallMidPoints...], Point2f[volume.outwardNormals...], color=:black, lengthscale=0.1)
        # text!(ax, String[[volume.solidWalls[i] ? "solid" : "gas" for i in 1:length(volume.wallMidPoints)]...], position=volume.wallMidPoints, align=(:center, :center), space = :data)
        # text!(ax, "$(volume.T_g)", position=volume.midPoint, align=(:center, :center), space = :data)
        # text!(ax, String[["$(volume.T_w[i])" for i in 1:length(volume.wallMidPoints)]...], position=[volume.wallMidPoints[i] for i = 1:length(volume.wallMidPoints)], align=(:center, :center), space = :data)

    end

    # plot entire current mesh (including specific numberings)
    volume_count = 0
    surface_count = 0
    for i in eachindex(domain.coarse_mesh)
        if supervolumes == true
            plot_volume(ax, domain.coarse_mesh[i], i)
        else
            for subvolume in domain.fine_mesh[i] # volume in domain.fine_mesh[i]
                volume_count += 1
                if volumeNumbers != [] && volume_count in volumeNumbers
                    plot_volume(ax, subvolume, volume_count)
                else
                    plot_volume(ax, subvolume)
                end
                for (i, solidWall) in enumerate(subvolume.solidWalls)
                    if solidWall
                        surface_count += 1
                        if wallNumbers != [] && surface_count in wallNumbers
                            plot_surface(ax, subvolume, surface_count, i)
                        end
                    end
                end
            end
        end
    end

    hidespines!(ax)
end