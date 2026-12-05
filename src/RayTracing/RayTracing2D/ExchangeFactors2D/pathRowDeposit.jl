# Exchange factors from recorded ray paths, deposited row by row. The row of an
# emitter is complete when its rays are done, so the rows are stored in compressed
# form and each matrix is built from them without sorting: dense when more than
# DENSE_FILL_LIMIT of its entries are nonzero, sparse otherwise.

# The rows of one block of consecutive emitters for one spectral bin. Row i of the
# block belongs to emitter first_row + i - 1 and has count[i] entries; the entries
# of the rows follow each other in cols and vals. Every row sums to one.
struct DepositedRows
    first_row::Int
    count::Vector{Int}
    cols::Vector{Int32}
    vals::Vector{Float64}
end

# Append the finished row of bin k to rows, normalised to sum to one, and clear it
function _store_row!(rows::DepositedRows, row::Matrix{Float64}, k::Int,
                     touched::Vector{Int})
    total = 0.0
    @inbounds for c in touched
        total += row[k, c]
    end
    entries = 0
    @inbounds for c in touched
        value = row[k, c]
        if value != 0.0
            push!(rows.cols, Int32(c))
            push!(rows.vals, value / total)
            entries += 1
        end
        row[k, c] = 0.0
    end
    push!(rows.count, entries)
    return nothing
end

# Deposit every recorded ray into the row of its emitter, for all spectral bins.
# Returns rows[k][b]: the rows of emitter block b for bin k, blocks in emitter order.
function _deposit_rows(store::RayPathStore, beta_T::Matrix{Float64}, ns::Int, N::Int)
    n_bins = size(beta_T, 1)
    seg_cell, seg_len, ray_start = store.seg_cell, store.seg_len, store.ray_start
    ray_end = store.ray_end

    # emitter e owns rays e_start[e]:e_start[e+1]-1
    rays_cast = zeros(Int, N)
    for e in store.ray_emitter
        rays_cast[e] += 1
    end
    e_start = cumsum(vcat(1, rays_cast))

    blocks = collect(Iterators.partition(1:N, cld(N, Threads.nthreads())))
    rows = [[DepositedRows(first(block), Int[], Int32[], Float64[]) for block in blocks]
            for _ in 1:n_bins]

    Threads.@threads for b in eachindex(blocks)
        row = zeros(n_bins, N)       # the row of the current emitter, one line per bin
        t = ones(n_bins)             # transmission along the current ray
        marker = falses(N)
        touched = Int[]              # the columns the current emitter has reached

        @inbounds for e in blocks[b]
            for r in e_start[e]:e_start[e+1]-1
                fill!(t, 1.0)
                for s in ray_start[r]:ray_start[r+1]-1
                    c = Int(seg_cell[s])
                    v = c - ns
                    len = Float64(seg_len[s])
                    if !marker[c]
                        marker[c] = true
                        push!(touched, c)
                    end
                    @simd for k in 1:n_bins
                        ek = exp(-beta_T[k, v] * len)
                        row[k, c] += t[k] * (1.0 - ek)
                        t[k] *= ek
                    end
                end
                # what is left of the ray reaches the wall it ended on
                w = Int(ray_end[r])
                if !marker[w]
                    marker[w] = true
                    push!(touched, w)
                end
                @simd for k in 1:n_bins
                    row[k, w] += t[k]
                end
            end
            for k in 1:n_bins
                _store_row!(rows[k][b], row, k, touched)
            end
            for c in touched
                marker[c] = false
            end
            empty!(touched)
        end
    end
    return rows
end

# Dense matrix from the rows of one bin; every block writes its own rows
function _dense_from_rows(rows::Vector{DepositedRows}, N::Int)
    F = zeros(N, N)
    Threads.@threads for b in eachindex(rows)
        block = rows[b]
        position = 0
        @inbounds for i in eachindex(block.count)
            e = block.first_row + i - 1
            for _ in 1:block.count[i]
                position += 1
                F[e, block.cols[position]] = block.vals[position]
            end
        end
    end
    return F
end

# Sparse matrix from the rows of one bin. The rows are visited in increasing
# order, so every column is filled in increasing row order and nothing is sorted.
function _sparse_from_rows(rows::Vector{DepositedRows}, N::Int, entries::Int)
    # the number of entries in every column gives the column pointers
    colptr = zeros(Int, N + 1)
    for block in rows
        for c in block.cols
            colptr[c + 1] += 1
        end
    end
    colptr[1] = 1
    for c in 1:N
        colptr[c + 1] += colptr[c]
    end

    next = colptr[1:N]               # where the next entry of every column goes
    rowval = Vector{Int}(undef, entries)
    nzval = Vector{Float64}(undef, entries)
    for block in rows
        position = 0
        @inbounds for i in eachindex(block.count)
            e = block.first_row + i - 1
            for _ in 1:block.count[i]
                position += 1
                c = block.cols[position]
                rowval[next[c]] = e
                nzval[next[c]] = block.vals[position]
                next[c] += 1
            end
        end
    end
    return SparseMatrixCSC(N, N, colptr, rowval, nzval)
end

# The matrix of one bin, dense or sparse by its share of nonzero entries
function _matrix_from_rows(rows::Vector{DepositedRows}, N::Int)
    entries = 0
    for block in rows
        entries += length(block.vals)
    end
    if entries > DENSE_FILL_LIMIT * N^2
        return _dense_from_rows(rows, N)
    end
    return _sparse_from_rows(rows, N, entries)
end

# Exchange factors of every spectral bin from the recorded paths
function _exchange_factors_from_rows(store::RayPathStore, beta_T::Matrix{Float64},
                                     ns::Int, N::Int)
    rows = _deposit_rows(store, beta_T, ns, N)
    F_bins = Vector{AbstractMatrix{Float64}}(undef, length(rows))
    Threads.@threads for k in eachindex(rows)
        F_bins[k] = _matrix_from_rows(rows[k], N)
    end
    return F_bins
end