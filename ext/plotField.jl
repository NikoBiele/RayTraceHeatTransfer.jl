# 2D field plot: the cells as polygons coloured by a field of the medium, and
# optionally the walls as line segments coloured by the same field of the walls

# the value of a field of one element; a spectral field is summed over its bins
_field_total(value::Number) = value
_field_total(value::AbstractVector) = sum(value)

"""
    plotField(ax, domain::RayTracingDomain2D; field = :T, cmap = :thermal,
              colorrange = nothing, include_walls = false, outlines = true,
              strokecolor = :black, strokewidth = 0.5, wallwidth = 4)

Draw a field of a 2D domain into the axis `ax`, every cell coloured by its value.

# Keyword arguments
- `field`: the field to draw, without its ending: `:T` draws `T_g` in the cells
  and `T_w` on the walls. Other fields are `:q`, `:j`, `:e`, `:g`, `:r`, `:g_a`
  and `:i`. A spectral field is summed over its bins.
- `cmap`: the colormap.
- `colorrange`: the two values at the ends of the colormap. Without it the range
  covers every value that is drawn.
- `include_walls`: also draw the walls, as line segments coloured by their values.
- `outlines`: draw the outline of every cell.
- `strokecolor`, `strokewidth`: colour and width of the cell outlines.
- `wallwidth`: width of the wall segments. They are drawn on a casing in
  `strokecolor`, so that a wall stands out from the cells beside it.

Returns the plot of the cells, so a colorbar is `Colorbar(fig[1, 2], plt)`. The
walls share its colormap and range.

# Example
    fig = Figure()
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "x [m]", ylabel = "y [m]")
    plt = plotField(ax, domain; field = :T, include_walls = true)
    Colorbar(fig[1, 2], plt; label = "T [K]")
    fig
"""
function RayTraceHeatTransfer.plotField(ax, domain::RayTracingDomain2D;
                                        field::Symbol = :T, cmap = :thermal,
                                        colorrange = nothing,
                                        include_walls::Bool = false,
                                        outlines::Bool = true, strokecolor = :black,
                                        strokewidth = 0.5, wallwidth = 4)
    cell_field = Symbol(field, :_g)
    wall_field = Symbol(field, :_w)

    # ---- the cells, in the order of the volume numbers ---------------------------
    polygons = [Polygon([Point2f(v[1], v[2]) for v in element.vertices])
                for region in domain.fine_mesh for element in region]
    values = [Float64(_field_total(getfield(element, cell_field)))
              for region in domain.fine_mesh for element in region]

    # ---- the walls: two points and two equal values per segment ------------------
    segments = Point2f[]
    wall_values = Float64[]
    if include_walls
        for region in domain.fine_mesh, element in region
            n = length(element.vertices)
            for k in 1:n
                if element.solidWalls[k]
                    a = element.vertices[k]
                    b = element.vertices[mod1(k + 1, n)]
                    value = Float64(_field_total(getfield(element, wall_field)[k]))
                    push!(segments, Point2f(a[1], a[2]), Point2f(b[1], b[2]))
                    push!(wall_values, value, value)
                end
            end
        end
    end

    # ---- one colour range for cells and walls ------------------------------------
    if colorrange === nothing
        low, high = extrema(values)
        if !isempty(wall_values)
            low = min(low, minimum(wall_values))
            high = max(high, maximum(wall_values))
        end
        limits = (low, high)
    else
        limits = colorrange
    end

    if outlines
        outline_width = strokewidth
    else
        outline_width = 0
    end
    cells = Makie.poly!(ax, polygons; color = values, colormap = cmap,
                        colorrange = limits, strokecolor = strokecolor,
                        strokewidth = outline_width)
    if !isempty(segments)
        # a casing under the coloured segments, so that a wall stands out from the
        # cells beside it even where their values are close
        Makie.linesegments!(ax, segments; color = strokecolor,
                            linewidth = wallwidth + 2)
        Makie.linesegments!(ax, segments; color = wall_values, colormap = cmap,
                            colorrange = limits, linewidth = wallwidth)
    end
    return cells
end