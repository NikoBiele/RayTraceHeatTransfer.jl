println("\n" * "-"^60)
println("Testing block meshes from an outline")
println("-"^60)

# block_mesh(outline; cell_size) divides a domain without holes into blocks with
# three or four corners, and refine_mesh(points, cells, divisions) divides the cells
# of any mesh and returns tables again. Together they must fill the outline without
# gaps or hanging points, agree with the table constructor, and refuse an outline
# that is not a simple closed line.

using RayTraceHeatTransfer
using Test

# ---- helpers -----------------------------------------------------------------

# the point numbers of row r of a table of cells, each once
function bm_row(cells, r)
    numbers = Int[]
    for p in view(cells, r, :)
        if !(p in numbers)
            push!(numbers, p)
        end
    end
    return numbers
end;

# the signed area of a cell, positive when counter-clockwise
function bm_cell_area(points, numbers)
    twice = zero(eltype(points))
    n = length(numbers)
    for k in 1:n
        a = numbers[k]
        b = numbers[mod1(k + 1, n)]
        twice += points[a, 1] * points[b, 2] - points[b, 1] * points[a, 2]
    end
    return twice / 2
end;

# the area and the perimeter of a closed outline given as a list of points
function bm_outline_measures(outline)
    twice = 0.0
    perimeter = 0.0
    for k in 1:(length(outline) - 1)
        p = outline[k]
        q = outline[k + 1]
        twice += p[1] * q[2] - q[1] * p[2]
        perimeter += hypot(q[1] - p[1], q[2] - p[2])
    end
    return abs(twice) / 2, perimeter
end;

# the total length of the edges that belong to one cell only
function bm_boundary_length(points, cells)
    uses = Dict{Tuple{Int, Int}, Int}()
    for r in axes(cells, 1)
        numbers = bm_row(cells, r)
        n = length(numbers)
        for k in 1:n
            a = numbers[k]
            b = numbers[mod1(k + 1, n)]
            key = (min(a, b), max(a, b))
            uses[key] = get(uses, key, 0) + 1
        end
    end
    total = zero(eltype(points))
    for ((a, b), count) in uses
        if count == 1
            total += hypot(points[b, 1] - points[a, 1], points[b, 2] - points[a, 2])
        end
    end
    return total
end;

# the number of triangles in a table of cells
bm_triangles(cells) = count(r -> length(bm_row(cells, r)) == 3, axes(cells, 1));

# Mesh an outline and test what must hold for every outline: the blocks and the
# refined cells are counter-clockwise, fill the outline and have its perimeter as
# their boundary; every block gives the cells its divisions call for; the given
# points keep their numbers; and the table constructor agrees. Returns both meshes.
function bm_check(outline, cell_size; direction = nothing)
    blocks = block_mesh(outline; cell_size = cell_size, direction = direction)
    fine = refine_mesh(blocks.points, blocks.cells, blocks.divisions)
    area, perimeter = bm_outline_measures(outline)
    for mesh in (blocks, fine)
        areas = [bm_cell_area(mesh.points, bm_row(mesh.cells, r))
                 for r in axes(mesh.cells, 1)]
        @test all(a -> a > 0, areas)
        @test isapprox(sum(areas), area; rtol = 1e-9)
        @test isapprox(bm_boundary_length(mesh.points, mesh.cells), perimeter; rtol = 1e-9)
    end

    n_blocks = size(blocks.cells, 1)
    expected = zeros(Int, n_blocks)
    for c in 1:n_blocks
        n1, n2 = blocks.divisions[c]
        if length(bm_row(blocks.cells, c)) == 3
            @test n1 == n2
            expected[c] = div(n1 * (n1 + 1), 2)
        else
            expected[c] = n1 * n2
        end
    end
    @test [count(==(c), fine.parents) for c in 1:n_blocks] == expected
    @test fine.points[1:size(blocks.points, 1), :] == blocks.points

    with_divisions = RayTracingDomain2D(blocks.points, blocks.cells;
                                        Ndiv = blocks.divisions, acceleration = false,
                                        verbose = false)
    @test sum(length, with_divisions.fine_mesh) == size(fine.cells, 1)
    from_refined = RayTracingDomain2D(fine.points, fine.cells; acceleration = false,
                                      verbose = false)
    @test sum(length, from_refined.fine_mesh) == size(fine.cells, 1)
    return blocks, fine
end;

# a regular polygon with n corners on a circle of radius 1, closed
function bm_regular(n)
    outline = [(cosd(-90 + 180 / n + 360 * k / n), sind(-90 + 180 / n + 360 * k / n))
               for k in 0:(n - 1)]
    push!(outline, outline[1])
    return outline
end;

# an outline turned by an angle [deg] about the origin
function bm_rotated(outline, angle)
    return [(p[1] * cosd(angle) - p[2] * sind(angle),
             p[1] * sind(angle) + p[2] * cosd(angle)) for p in outline]
end;

# an outline with every coordinate multiplied by a factor
bm_scaled(outline, factor) = [(factor * p[1], factor * p[2]) for p in outline];

# ---- outlines, closed ----------------------------------------------------------

bm_house() = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (1.0, 3.0), (0.0, 2.0), (0.0, 0.0)];
bm_duct() = [(0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (1.0, 1.0), (1.0, 3.0), (0.0, 3.0),
             (0.0, 0.0)];

# name, outline, cell size, blocks, blocks that are triangles
function bm_shapes()
    boiler = [(1.0, 0.0), (3.0, 0.0), (4.0, 1.5), (4.0, 6.0), (3.0, 7.5), (1.0, 7.5),
              (0.0, 6.0), (0.0, 1.5), (1.0, 0.0)]
    nose_boiler = [(1.0, 0.0), (3.0, 0.0), (4.0, 1.5), (4.0, 4.0), (3.2, 4.6), (4.0, 5.2),
                   (4.0, 6.0), (3.0, 7.5), (1.0, 7.5), (0.0, 6.0), (0.0, 1.5), (1.0, 0.0)]
    lopsided = [(1.0, 0.0), (3.0, 0.0), (4.0, 1.5), (4.0, 6.0), (2.5, 7.5), (1.3, 7.5),
                (0.0, 6.3), (0.0, 1.1), (1.0, 0.0)]
    real_boiler = [(1.2, 0.0), (2.0, 0.0), (3.6, 1.6), (3.6, 4.2), (2.9, 4.8), (3.6, 5.3),
                   (3.6, 6.5), (6.0, 6.5), (6.0, 7.6), (0.0, 7.6), (0.0, 1.4), (1.2, 0.0)]
    hopper = [(1.8, 0.0), (2.2, 0.0), (4.0, 3.0), (0.0, 3.0), (1.8, 0.0)]
    triangle = [(0.0, 0.0), (3.0, 0.0), (1.0, 2.5), (0.0, 0.0)]
    furnace = [(0.0, 0.0), (3.0, 0.0), (3.0, 2.0), (1.75, 2.0), (1.75, 0.9), (1.65, 0.9),
               (1.65, 2.0), (0.0, 2.0), (0.0, 0.0)]
    plus = [(1.0, 0.0), (2.0, 0.0), (2.0, 1.0), (3.0, 1.0), (3.0, 2.0), (2.0, 2.0),
            (2.0, 3.0), (1.0, 3.0), (1.0, 2.0), (0.0, 2.0), (0.0, 1.0), (1.0, 1.0),
            (1.0, 0.0)]
    comb = [(0.0, 0.0), (2.5, 0.0), (2.5, 0.8), (2.6, 0.8), (2.6, 0.0), (4.0, 0.0),
            (4.0, 2.0), (1.5, 2.0), (1.5, 1.2), (1.4, 1.2), (1.4, 2.0), (0.0, 2.0),
            (0.0, 0.0)]
    staircase = [(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (4.0, 1.0), (4.0, 2.0), (6.0, 2.0),
                 (6.0, 3.0), (3.0, 3.0), (3.0, 2.0), (1.0, 2.0), (1.0, 1.0), (0.0, 1.0),
                 (0.0, 0.0)]
    slanted_baffle = [(0.0, 0.0), (3.0, 0.0), (3.0, 2.0), (2.0, 2.0), (1.5, 1.0),
                      (1.4, 1.0), (1.4, 2.0), (0.0, 2.0), (0.0, 0.0)]
    sawtooth = [(0.0, 0.0), (4.0, 0.0), (4.0, 1.0), (3.5, 1.5), (3.0, 1.0), (2.5, 1.5),
                (2.0, 1.0), (1.5, 1.5), (1.0, 1.0), (0.5, 1.5), (0.0, 1.0), (0.0, 0.0)]
    converging_duct = [(0.0, 0.0), (4.0, 0.5), (4.0, 1.5), (0.0, 2.0), (0.0, 0.0)]
    shallow_wall = [(0.0, 0.0), (4.0, 0.0), (4.0, 1.2), (0.0, 1.0), (0.0, 0.0)]
    chamfer_baffle = [(0.0, 0.0), (3.0, 0.0), (3.0, 1.2), (2.2, 2.0), (1.2, 2.0),
                      (1.2, 0.9), (1.1, 0.9), (1.1, 2.0), (0.0, 2.0), (0.0, 0.0)]
    chevron = [(0.0, 0.0), (1.5, 1.0), (3.0, 0.0), (3.0, 1.5), (1.5, 2.5), (0.0, 1.5),
               (0.0, 0.0)]
    cyclone = [(0.8, 0.0), (1.2, 0.0), (2.0, 2.0), (2.0, 3.0), (3.0, 3.0), (3.0, 3.5),
               (2.0, 3.5), (2.0, 4.0), (0.0, 4.0), (0.0, 2.0), (0.8, 0.0)]
    pentagon = [(0.0, 0.0), (4.0, 0.3), (3.5, 2.5), (1.2, 3.0), (-0.3, 1.4), (0.0, 0.0)]
    return (("boiler", boiler, 0.5, 9, 4),
            ("boiler with nose", nose_boiler, 0.5, 24, 6),
            ("lopsided boiler", lopsided, 0.5, 25, 4),
            ("real boiler", real_boiler, 0.5, 29, 4),
            ("hopper", hopper, 0.3, 3, 2),
            ("house", bm_house(), 0.3, 4, 2),
            ("triangle", triangle, 0.3, 2, 2),
            ("furnace with baffle", furnace, 0.3, 5, 0),
            ("L-shaped duct", bm_duct(), 0.3, 3, 0),
            ("rotated duct", bm_rotated(bm_duct(), 30.0), 0.3, 3, 0),
            ("plus", plus, 0.3, 5, 0),
            ("channel with two baffles", comb, 0.3, 13, 0),
            ("staircase", staircase, 0.3, 7, 0),
            ("slanted baffle", slanted_baffle, 0.3, 7, 1),
            ("sawtooth", sawtooth, 0.3, 16, 8),
            ("converging duct", converging_duct, 0.3, 1, 0),
            ("shallow wall", shallow_wall, 0.3, 1, 0),
            ("chamfer and baffle", chamfer_baffle, 0.3, 9, 1),
            ("chevron", chevron, 0.3, 11, 4),
            ("cyclone", cyclone, 0.3, 13, 2),
            ("irregular pentagon", pentagon, 0.3, 5, 2),
            ("regular pentagon", bm_regular(5), 0.2, 4, 2),
            ("regular hexagon", bm_regular(6), 0.2, 6, 4),
            ("regular heptagon", bm_regular(7), 0.2, 8, 2),
            ("regular octagon", bm_regular(8), 0.2, 9, 4),
            ("regular 19-gon", bm_regular(19), 0.2, 60, 4))
end;

# ---- tests ---------------------------------------------------------------------

@testset "blocks fill the outline and agree with the constructor" begin
    for (name, outline, cell_size, n_blocks, n_triangles) in bm_shapes()
        blocks, fine = bm_check(outline, cell_size)
        @test size(blocks.cells, 1) == n_blocks
        @test bm_triangles(blocks.cells) == n_triangles
    end
    println("  ", length(bm_shapes()), " outlines: conforming, with the expected blocks")
end

@testset "cell counts at a given cell size" begin
    # sides that are a whole number of cells long, so the counts do not hinge on
    # rounding
    blocks, fine = bm_check(bm_house(), 0.1)
    @test size(fine.cells, 1) == 510
    @test bm_triangles(fine.cells) == 20
    blocks, fine = bm_check(bm_duct(), 0.1)
    @test size(fine.cells, 1) == 500
    @test bm_triangles(fine.cells) == 0
    # a wall at a small angle to the grid stays the side of one quadrilateral
    shallow_wall = [(0.0, 0.0), (4.0, 0.0), (4.0, 1.2), (0.0, 1.0), (0.0, 0.0)]
    blocks, fine = bm_check(shallow_wall, 0.1)
    @test blocks.divisions == [(40, 12)] || blocks.divisions == [(12, 40)]
    @test size(fine.cells, 1) == 480
    println("  cell counts follow the cell size")
end

@testset "a triangle takes its count from its inner sides" begin
    # the roof of the house is two right triangles with the roof as their longest
    # side; their legs are 1 m, so 10 divisions at 0.1 m, not the 14 of the roof
    blocks = block_mesh(bm_house(); cell_size = 0.1)
    for c in axes(blocks.cells, 1)
        if length(bm_row(blocks.cells, c)) == 3
            @test blocks.divisions[c] == (10, 10)
        end
    end
    println("  a long wall does not refine a triangle")
end

@testset "the triangular cells of a triangle lie at its longest side" begin
    # the number of triangular cells with two points on the line a x + b y = c
    function triangles_on_line(fine, a, b, c)
        n_on_line = 0
        for r in axes(fine.cells, 1)
            numbers = bm_row(fine.cells, r)
            if length(numbers) == 3
                distances = [a * fine.points[p, 1] + b * fine.points[p, 2] - c
                             for p in numbers]
                if count(d -> abs(d) < 1e-9, distances) == 2
                    n_on_line += 1
                end
            end
        end
        return n_on_line
    end

    # a quadrilateral below and a triangle above that share the longest side of the
    # triangle, on the line y = 0; the two other sides of the triangle are walls
    points = [0.0 0.0; 4.0 0.0; 4.0 -1.0; 0.0 -1.0; 1.0 1.0]
    cells = [4 3 2 1; 1 2 5 5]
    fine = refine_mesh(points, cells, [(4, 1), (4, 4)])
    @test size(fine.cells, 1) == 4 + 10
    @test bm_triangles(fine.cells) == 4
    @test triangles_on_line(fine, 0.0, 1.0, 0.0) == 4
    println("  the row of triangular cells sits at the longest side")

    # a tie: the shared side and the wall from point 2 to point 5 are equally long,
    # the other wall is shorter; the tie goes to the wall, which lies on the line
    # sin(40°) x + cos(40°) y = 2 sin(40°)
    points = [0.0 0.0; 2.0 0.0; 2.0 -1.0; 0.0 -1.0; 2 - 2 * cosd(40) 2 * sind(40)]
    cells = [4 3 2 1; 1 2 5 5]
    fine = refine_mesh(points, cells, [(4, 1), (4, 4)])
    @test bm_triangles(fine.cells) == 4
    @test triangles_on_line(fine, sind(40), cosd(40), 2 * sind(40)) == 4
    println("  between equally long sides the row sits at the wall")
end

@testset "forms of input" begin
    closed = bm_house()
    reference = block_mesh(closed; cell_size = 0.1)
    open_list = closed[1:(end - 1)]
    as_matrix = [open_list[k][j] for k in eachindex(open_list), j in 1:2]
    for outline in (open_list, reverse(open_list), as_matrix, reverse(as_matrix; dims = 1))
        mesh = block_mesh(outline; cell_size = 0.1)
        @test size(mesh.cells) == size(reference.cells)
        @test size(mesh.points) == size(reference.points)
        @test sort(mesh.divisions) == sort(reference.divisions)
    end
    # the float type of the outline is kept
    big_mesh = block_mesh(BigFloat.(as_matrix); cell_size = 0.1)
    @test eltype(big_mesh.points) == BigFloat
    @test size(big_mesh.cells) == size(reference.cells)
    println("  lists and matrices, open and closed, in either direction")
end

@testset "the size of the outline does not matter" begin
    reference = block_mesh(bm_house(); cell_size = 0.1)
    reference_fine = refine_mesh(reference.points, reference.cells, reference.divisions)
    for factor in (1e-3, 1e3)
        blocks = block_mesh(bm_scaled(bm_house(), factor); cell_size = 0.1 * factor)
        fine = refine_mesh(blocks.points, blocks.cells, blocks.divisions)
        @test blocks.cells == reference.cells
        @test blocks.divisions == reference.divisions
        @test fine.cells == reference_fine.cells
    end
    println("  the same blocks and cells in millimetres and in kilometres")
end

@testset "direction and points on a straight wall" begin
    # the grid of the house follows its walls, at 0 degrees; 90 is the same grid
    reference = block_mesh(bm_house(); cell_size = 0.1)
    for direction in (0.0, 90.0, 180)
        mesh = block_mesh(bm_house(); cell_size = 0.1, direction = direction)
        @test mesh.points == reference.points
        @test mesh.cells == reference.cells
    end
    # any other direction must still give a conforming mesh
    bm_check(bm_house(), 0.2; direction = 45.0)
    bm_check(bm_house(), 0.2; direction = 20.0)

    # a point on a straight wall forces a block boundary there
    square = [(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]
    with_point = [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)]
    @test size(block_mesh(square; cell_size = 0.5).cells, 1) == 1
    @test size(block_mesh(with_point; cell_size = 0.5).cells, 1) == 2
    println("  the direction can be set, and a wall point splits the blocks")
end

@testset "outlines and tables that must be refused" begin
    mesh(outline) = block_mesh(outline; cell_size = 0.1)
    @test_throws "at least three points" mesh([(0.0, 0.0), (1.0, 0.0)])
    @test_throws "are the same point" mesh([(0.0, 0.0), (1.0, 0.0), (1.0, 0.0), (0.0, 1.0)])
    @test_throws "crosses or touches itself" mesh([(0.0, 0.0), (2.0, 0.0), (0.0, 1.0),
                                                   (2.0, 1.0)])
    @test_throws "folds back" mesh([(0.0, 0.0), (2.0, 0.0), (1.0, 0.0), (1.0, 1.0)])
    @test_throws "must have two columns" mesh([0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0])
    @test_throws "must be positive" block_mesh(bm_house(); cell_size = 0.0)

    # a triangle needs two equal divisions, and every cell needs its divisions
    points = [0.0 0.0; 1.0 0.0; 0.0 1.0]
    @test_throws "must be equal" refine_mesh(points, [1 2 3], [(2, 3)])
    @test_throws "entries for" refine_mesh(points, [1 2 3], [(2, 2), (2, 2)])
    println("  bad outlines and divisions are refused with a message")
end