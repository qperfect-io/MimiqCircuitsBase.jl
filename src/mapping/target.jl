#
# Copyright © 2026 QPerfect. All Rights Reserved.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#

@doc raw"""
    MappingTarget(nsites, edges; positions=nothing, max_arity=2)

A device: its sites and the pairs of sites that can interact.

A site is one physical qubit. Sites are numbered from 1. Edges have no
direction: `(a, b)` and `(b, a)` are the same edge, and repeated edges count
once.

The target may be disconnected. [`map_circuit`](@ref) then places the circuit
in its largest connected part.

See also [`line_target`](@ref), [`ring_target`](@ref), [`grid_target`](@ref)
and `MappingTarget(positions, radius)`.

## Arguments

* `nsites`: number of sites.
* `edges`: pairs of sites that can interact.
* `positions`: optional coordinates of every site, kept for display. All sites
  have the same number of coordinates.
* `max_arity`: number of qubits of the widest operation the device runs
  natively, at least 2 (the default). An operation on `k` qubits runs on `k`
  sites that interact pairwise, so on a neutral-atom array a `CCZ` needs
  three atoms all within the interaction radius of each other.

## Fields

* `nsites`: number of sites.
* `edges`: the edges, each as `(a, b)` with `a < b`, sorted and without
  duplicates.
* `positions`: coordinates of the sites, or `nothing`.
* `max_arity`: number of qubits of the widest native operation.

Throws an `ArgumentError` if `nsites` is negative, an edge joins a site to
itself or names a site outside `1:nsites`, `positions` does not have one entry
per site or its entries differ in length, or `max_arity` is less than 2.

## Examples

Three sites in a row, with a reversed and a repeated edge:

```jldoctest
julia> target = MappingTarget(3, [(2, 1), (2, 3), (1, 2)])
MappingTarget(3 sites, 2 edges)

julia> target.edges
2-element Vector{Tuple{Int64, Int64}}:
 (1, 2)
 (2, 3)
```
"""
struct MappingTarget
    nsites::Int
    _edges::Vector{Tuple{Int,Int}}
    positions::Union{Nothing,Vector{Vector{Float64}}}
    max_arity::Int
    # Neighbours of each site, in increasing order.
    _neighbours::Vector{Vector{Int}}

    function MappingTarget(nsites::Integer, edges; positions=nothing, max_arity::Integer=2)
        nsites < 0 && throw(ArgumentError("nsites must not be negative, got $nsites"))
        max_arity >= 2 || throw(ArgumentError("max_arity must be at least 2, got $max_arity"))

        normalized = Tuple{Int,Int}[]
        for (a, b) in edges
            a == b && throw(ArgumentError("edge ($a, $b) joins a site to itself"))
            (1 <= a <= nsites && 1 <= b <= nsites) ||
                throw(ArgumentError("edge ($a, $b) is outside the sites 1 to $nsites"))
            push!(normalized, minmax(a, b))
        end
        unique!(sort!(normalized))

        if !isnothing(positions)
            positions = _positions(positions)
            length(positions) == nsites ||
                throw(ArgumentError("positions has $(length(positions)) entries, the target has $nsites sites"))
        end

        neighbours = [Int[] for _ in 1:nsites]
        for (a, b) in normalized
            push!(neighbours[a], b)
            push!(neighbours[b], a)
        end
        foreach(sort!, neighbours)

        return new(nsites, normalized, positions, max_arity, neighbours)
    end
end

# Positions as vectors of floats, all with the same number of coordinates.
function _positions(positions)
    positions = [Float64[x for x in p] for p in positions]
    length(unique(length.(positions))) > 1 &&
        throw(ArgumentError("positions must all have the same number of coordinates"))
    return positions
end

# Sites exactly `radius` apart have to interact, as when the radius is set to
# the spacing of a lattice, and the rounding of their coordinates can put them
# on either side of it.
const _RADIUS_TOLERANCE = 1e-9

# `edges` is a copy, so that changing it cannot leave `_neighbours` behind.
Base.getproperty(t::MappingTarget, name::Symbol) =
    name === :edges ? copy(getfield(t, :_edges)) : getfield(t, name)

Base.propertynames(::MappingTarget, private::Bool=false) =
    private ? (:nsites, :edges, :positions, :max_arity, :_edges, :_neighbours) :
    (:nsites, :edges, :positions, :max_arity)

Base.:(==)(a::MappingTarget, b::MappingTarget) =
    a.nsites == b.nsites && a._edges == b._edges && a.positions == b.positions &&
    a.max_arity == b.max_arity

Base.hash(t::MappingTarget, h::UInt) =
    hash(t.nsites, hash(t._edges, hash(t.positions, hash(t.max_arity, h))))

Base.show(io::IO, t::MappingTarget) =
    print(io, "MappingTarget(", t.nsites, " sites, ", length(t._edges), " edges)")

@doc raw"""
    line_target(n; max_arity=2)

A [`MappingTarget`](@ref) of `n` sites in a row, each interacting with the next.
"""
line_target(n::Integer; max_arity=2) =
    MappingTarget(n, [(i, i + 1) for i in 1:n-1]; max_arity=max_arity)

@doc raw"""
    ring_target(n; max_arity=2)

A [`MappingTarget`](@ref) of `n` sites in a closed chain: a line whose ends
also interact.
"""
function ring_target(n::Integer; max_arity=2)
    edges = [(i, i + 1) for i in 1:n-1]
    n > 2 && push!(edges, (n, 1))
    return MappingTarget(n, edges; max_arity=max_arity)
end

@doc raw"""
    grid_target(rows, cols; radius=1, max_arity=2)

A [`MappingTarget`](@ref) for a `rows` x `cols` square array of sites.

Sites are numbered row by row: the site in row `r` and column `c` is
`(r - 1) * cols + c`, at position `[r - 1, c - 1]`. Two sites interact when
their distance, in lattice spacings, is at most `radius`: the 4 nearest
neighbours for 1, 8 for `sqrt(2)`, 12 for 2.

`max_arity` is the widest native operation, as in [`MappingTarget`](@ref).
At radius 1 no three sites interact pairwise, so operations on three qubits
need a radius of at least `sqrt(2)`.

## Examples

```jldoctest
julia> grid_target(3, 3; radius=sqrt(2))
MappingTarget(9 sites, 20 edges)
```
"""
grid_target(rows::Integer, cols::Integer; radius=1, max_arity=2) =
    MappingTarget([(r, c) for r in 0:rows-1 for c in 0:cols-1], radius; max_arity=max_arity)

@doc raw"""
    MappingTarget(positions, radius; max_arity=2)

A [`MappingTarget`](@ref) with one site per position, interacting when at most
`radius` apart.

`max_arity` is the widest native operation, as in [`MappingTarget`](@ref).

`positions` is a vector of coordinates, all of the same length. Site `i` is at
`positions[i]`, and two sites interact when their Euclidean distance is at
most `radius`. To model an array with missing atoms, pass only the occupied
positions.

The comparison allows a relative error of `1e-9`, so that sites exactly
`radius` apart interact however their coordinates are rounded. Setting the
radius to the spacing of a lattice connects nearest neighbours.

Throws an `ArgumentError` if the positions differ in length.

## Examples

A 2 x 2 array with one atom missing:

```jldoctest
julia> target = MappingTarget([(0, 0), (0, 1), (1, 1)], 1)
MappingTarget(3 sites, 2 edges)

julia> target.edges
2-element Vector{Tuple{Int64, Int64}}:
 (1, 2)
 (2, 3)
```
"""
function MappingTarget(positions::AbstractVector, radius::Real; max_arity=2)
    positions = _positions(positions)
    n = length(positions)
    reach = radius * (1 + _RADIUS_TOLERANCE)
    # shortcut: compares every pair of sites, bin the positions in cells when
    # arrays grow past a few thousand sites.
    edges = [(i, j) for i in 1:n for j in i+1:n
             if sqrt(sum(abs2, positions[i] .- positions[j])) <= reach]
    return MappingTarget(n, edges; positions=positions, max_arity=max_arity)
end

# Distance between two sites with no path between them.
const _FAR = typemax(Int32)

# Hop distance between every pair of sites, from one breadth-first search per
# site.
function _distances(t::MappingTarget)
    n = t.nsites
    D = fill(_FAR, n, n)
    queue = Int[]
    for s in 1:n
        D[s, s] = 0
        empty!(queue)
        push!(queue, s)
        head = 1
        while head <= length(queue)
            u = queue[head]
            head += 1
            for v in t._neighbours[u]
                if D[v, s] == _FAR
                    D[v, s] = D[u, s] + Int32(1)
                    push!(queue, v)
                end
            end
        end
    end
    return D
end

# Sites of the largest connected component, in increasing order. Among
# components of the same size, the one holding the lowest site wins.
function _largestcomponent(D::Matrix{Int32})
    n = size(D, 1)
    best = Int[]
    seen = falses(n)
    for s in 1:n
        seen[s] && continue
        comp = [t for t in 1:n if D[t, s] != _FAR]
        seen[comp] .= true
        length(comp) > length(best) && (best = comp)
    end
    return best
end

# Calls `f` on every set of `k` sites that interact pairwise and whose lowest
# site is in `sites` (increasing), as an increasing vector, in lexicographic
# order. Stops at the first call that returns `true`, and then returns `true`.
# The vector passed to `f` is reused.
function _eachclique(f, t::MappingTarget, k::Int, sites)
    set = Int[]
    # `candidates` are the common neighbours of `set` above its last site.
    function extend(candidates)
        length(set) == k && return f(set)
        length(set) + length(candidates) < k && return false
        for (i, v) in enumerate(candidates)
            push!(set, v)
            next = [w for w in view(candidates, i+1:length(candidates)) if insorted(w, t._neighbours[v])]
            extend(next) && return true
            pop!(set)
        end
        return false
    end
    for s in sites
        push!(set, s)
        extend(filter(>(s), t._neighbours[s])) && return true
        pop!(set)
    end
    return false
end

# Sites of the component holding site `s`, in increasing order.
_component(D::Matrix{Int32}, s::Int) = [t for t in 1:size(D, 1) if D[t, s] != _FAR]
