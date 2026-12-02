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

# Routing: emit the instructions of a circuit on the sites of a target, adding
# SWAPs so that every multi-qubit operation acts on adjacent sites.

# The successors of every instruction and its number of predecessors.
#
# An instruction depends on the last one before it that shares a qubit, bit or
# z-variable with it. One with no target at all is ordered against every other
# instruction, so that it keeps its place in the circuit.
function _dependencies(c)
    n = length(c)
    succ = [Int[] for _ in 1:n]
    indeg = zeros(Int, n)
    lastq, lastb, lastz = Int[], Int[], Int[]
    function link!(last, k, i)
        k > length(last) && append!(last, zeros(Int, k - length(last)))
        if last[k] != 0
            push!(succ[last[k]], i)
            indeg[i] += 1
        end
        last[k] = i
    end
    # The last instruction without targets, and the first one after it.
    sync, since = 0, 1
    for (i, inst) in enumerate(c)
        if sync != 0
            push!(succ[sync], i)
            indeg[i] += 1
        end
        if numqubits(inst) + numbits(inst) + numzvars(inst) == 0
            for j in since:i-1
                push!(succ[j], i)
                indeg[i] += 1
            end
            sync, since = i, i + 1
            continue
        end
        foreach(q -> link!(lastq, q, i), getqubits(inst))
        foreach(b -> link!(lastb, b, i), getbits(inst))
        foreach(z -> link!(lastz, z, i), getztargets(inst))
    end
    return succ, indeg
end

# Extended-set size, number of SWAPs between resets of the decay, and stall
# limit per placed qubit.
const _EXTENDED_SIZE = 20
const _DECAY_RESET = 5
const _STALL_FACTOR = 10

# SplitMix64, written out so that every implementation of the router draws the
# same numbers from the same seed.
mutable struct _SplitMix64
    state::UInt64
end

function _next!(rng::_SplitMix64)
    rng.state += 0x9E3779B97F4A7C15
    z = rng.state
    z = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
    return z ⊻ (z >> 31)
end

# A uniform draw in `0:n-1`.
_below!(rng::_SplitMix64, n::Integer) = Int(widemul(_next!(rng), UInt64(n)) >> 64)

function _shuffle!(rng::_SplitMix64, a::AbstractVector)
    for i in length(a):-1:2
        j = _below!(rng, i) + 1
        a[i], a[j] = a[j], a[i]
    end
    return a
end

# The stream of trial `j`, counted from 0: seeded with the `j+1`-th output of
# SplitMix64 from `seed`.
function _stream(seed::Integer, j::Integer)
    rng = _SplitMix64(UInt64(seed))
    for _ in 1:j
        _next!(rng)
    end
    return _SplitMix64(_next!(rng))
end

struct _Router
    target::MappingTarget
    dist::Matrix{Int32}
    layout::Vector{Int}       # site of each logical qubit
    occupant::Vector{Int}     # logical qubit on each site, 0 for a spare site
    out::Vector{Instruction}
    swaps::Vector{Int}        # positions in `out` of the routing SWAPs
    record::Bool              # whether to build `out` and `swaps`
end

function _exchange!(r::_Router, p::Int, q::Int)
    r.occupant[p], r.occupant[q] = r.occupant[q], r.occupant[p]
    for s in (p, q)
        r.occupant[s] != 0 && (r.layout[r.occupant[s]] = s)
    end
    return r
end

function _swap!(r::_Router, p::Int, q::Int)
    _exchange!(r, p, q)
    if r.record
        push!(r.out, Instruction(GateSWAP(), minmax(p, q), (), ()))
        push!(r.swaps, length(r.out))
    end
    return r
end

function _unswap!(r::_Router, p::Int, q::Int)
    _exchange!(r, p, q)
    if r.record
        pop!(r.out)
        pop!(r.swaps)
    end
    return r
end

# Site of logical qubit `x` once the qubits on sites `p` and `q` are exchanged.
function _site(r::_Router, x::Int, p::Int, q::Int)
    s = r.layout[x]
    return s == p ? q : s == q ? p : s
end

# Sum over the pairs of qubits of `inst` of their distance minus one: zero
# exactly when they sit on pairwise adjacent sites. With `p` and `q`, the gap
# once the qubits on those two sites are exchanged.
function _gap(r::_Router, qubits::Vector{Int}, p::Int=0, q::Int=0)
    gap = 0
    for k in 1:length(qubits), l in k+1:length(qubits)
        gap += r.dist[_site(r, qubits[k], p, q), _site(r, qubits[l], p, q)] - 1
    end
    return gap
end

# Bring two qubits together with SWAPs along a shortest path between them,
# meeting in the middle. Among shortest paths, each step takes the
# lowest-numbered site.
function _force!(r::_Router, a::Int, b::Int)
    from, to = r.layout[a], r.layout[b]
    path = [from]
    cur = from
    while cur != to
        d = r.dist[cur, to]
        cur = r.target._neighbours[cur][findfirst(v -> r.dist[v, to] == d - 1, r.target._neighbours[cur])]
        push!(path, cur)
    end
    last = length(path)
    mid = 1 + (last - 2) ÷ 2
    for t in 1:mid-1
        _swap!(r, path[t], path[t+1])
    end
    for t in last:-1:mid+2
        _swap!(r, path[t], path[t-1])
    end
    return r
end

# Bring three or more qubits onto sites that interact pairwise.
#
# The target set `C` is the set of pairwise interacting sites closest to the
# qubits in total, and the hub `h` the site of `C` closest to them. In the
# breadth-first tree from `h`, visiting the rest of `C` first, every other site
# of `C` is a child of `h`. The qubit closest to such a site in its subtree
# keeps it and moves up last; the others move up to `h` one by one, nearest
# first, and each but the last steps on to a site of `C` that no qubit keeps.
# No qubit crosses a settled site, so this ends after at most the sum of the
# qubits' depths, plus `k - 1`, plus one SWAP for every time a qubit passes
# another.
function _forcemany!(r::_Router, operands::Vector{Int})
    k = length(operands)
    dist, neighbours = r.dist, r.target._neighbours
    sites = _component(dist, r.layout[operands[1]])

    clique, bestcost = Int[], typemax(Int)
    _eachclique(r.target, k, sites) do set
        cost = sum(Int(dist[r.layout[x], s]) for x in operands, s in set)
        if cost < bestcost
            clique, bestcost = copy(set), cost
        end
        return false
    end
    hub = clique[argmin([sum(x -> Int(dist[r.layout[x], h]), operands) for h in clique])]
    children = filter(!=(hub), clique)

    parent = zeros(Int, r.target.nsites)
    parent[hub] = hub
    queue = [hub]
    head = 1
    while head <= length(queue)
        u = queue[head]
        head += 1
        for v in (u == hub ? vcat(children, filter(v -> !(v in children), neighbours[u])) : neighbours[u])
            parent[v] == 0 || continue
            parent[v] = u
            push!(queue, v)
        end
    end
    depth(x) = Int(dist[hub, r.layout[x]])
    function branch(s)
        while parent[s] != hub
            s = parent[s]
        end
        return s
    end

    # `argmin` takes the first minimum and the sort is stable, so ties go to
    # the qubit listed first in the instruction.
    keepers = Int[]
    free = Int[]
    for c in children
        mine = [x for x in operands if r.layout[x] != hub && branch(r.layout[x]) == c]
        if isempty(mine)
            push!(free, c)
        else
            push!(keepers, mine[argmin(map(depth, mine))])
        end
    end
    others = [x for x in operands if !(x in keepers)]
    others = others[sortperm(map(depth, others); alg=MergeSort)]

    up!(x) = (here = r.layout[x]; _swap!(r, here, parent[here]))
    for (j, x) in enumerate(others)
        while r.layout[x] != hub
            up!(x)
        end
        j < length(others) && _swap!(r, hub, free[j])
    end
    for x in keepers
        c = branch(r.layout[x])
        while r.layout[x] != c
            up!(x)
        end
    end
    return r
end

# Whether `inst` waits for its qubits to be adjacent.
_needsadjacency(inst::Instruction) = numqubits(inst) > 1 && !(getoperation(inst) isa Barrier)

# What the router reads of a list of instructions, in concrete arrays so that
# the inner loops do not dispatch on the type of each instruction. Built once
# per call for each direction and shared by every pass.
struct _Ops
    insts::Vector{Instruction}
    qubits::Vector{Vector{Int}}
    adjacent::Vector{Bool}    # whether each waits for its qubits to be adjacent
    succ::Vector{Vector{Int}}
    indeg::Vector{Int}
end

function _Ops(insts::Vector{Instruction})
    succ, indeg = _dependencies(insts)
    return _Ops(insts, [collect(Int, getqubits(inst)) for inst in insts], map(_needsadjacency, insts), succ, indeg)
end

# The first multi-qubit operations met breadth-first among the successors of
# `blocked`, passing through the others.
function _extended(ops::_Ops, blocked)
    queue = copy(blocked)
    visited = Set(blocked)
    ext = Int[]
    head = 1
    while head <= length(queue) && length(ext) < _EXTENDED_SIZE
        u = queue[head]
        head += 1
        for v in ops.succ[u]
            v in visited && continue
            push!(visited, v)
            if ops.adjacent[v]
                push!(ext, v)
                length(ext) == _EXTENDED_SIZE && return ext
            end
            push!(queue, v)
        end
    end
    return ext
end

# The front and the extended set as one list, front first, with the gap of
# each member and the sums of the gaps over the front and over the extended
# set, kept up to date as SWAPs are applied.
mutable struct _Front
    members::Vector{Int}
    nfront::Int
    touching::Vector{Vector{Int}}  # for each logical qubit, the positions of the members on it
    gaps::Vector{Int}
    sumfront::Int
    sumnext::Int
end

# `touching` is reused storage, one vector per logical qubit.
function _Front(r::_Router, ops::_Ops, blocked, touching=[Int[] for _ in r.layout])
    members = vcat(blocked, _extended(ops, blocked))
    foreach(empty!, touching)
    for (k, i) in enumerate(members), x in ops.qubits[i]
        push!(touching[x], k)
    end
    gaps = [_gap(r, ops.qubits[i]) for i in members]
    nfront = length(blocked)
    return _Front(members, nfront, touching, gaps, sum(view(gaps, 1:nfront)), sum(view(gaps, nfront+1:length(gaps)); init=0))
end

# The two sums of `f` once the qubits on sites `p` and `q` are exchanged, and
# with `update` the new gaps stored in `f`. Only the operations on the two
# qubits change their gap, so only those are looked at.
function _shifted!(f::_Front, r::_Router, ops::_Ops, p::Int, q::Int, update::Bool)
    a, b = r.occupant[p], r.occupant[q]
    sf, se = f.sumfront, f.sumnext
    for x in (a, b)
        x == 0 && continue
        for k in f.touching[x]
            qubits = ops.qubits[f.members[k]]
            x == b && a != 0 && a in qubits && continue
            gap = _gap(r, qubits, p, q)
            k <= f.nfront ? (sf += gap - f.gaps[k]) : (se += gap - f.gaps[k])
            update && (f.gaps[k] = gap)
        end
    end
    update && ((f.sumfront, f.sumnext) = (sf, se))
    return sf, se
end

# Score of the SWAP on sites `p` and `q`, lower is better.
function _score(f::_Front, r::_Router, ops::_Ops, decay, p::Int, q::Int)
    sf, se = _shifted!(f, r, ops, p, q, false)
    next = length(f.members) - f.nfront
    return (1000 + max(decay[p], decay[q])) * (next == 0 ? sf : 2 * next * sf + f.nfront * se)
end

# Route `ops` from `layout`, which gives the site of every logical qubit, with
# SABRE (Li, Ding and Xie; Zou et al.).
#
# Instructions are emitted as soon as the ones they depend on are and their
# qubits are adjacent; one-qubit instructions and barriers need no adjacency.
# When none can be emitted, the SWAP with the lowest score is applied, ties
# drawn from `rng`. After `stall` SWAPs without an emission they are undone and
# the waiting operation whose qubits are closest is forced.
#
# Returns the instructions of the mapped circuit and the positions of the
# routing SWAPs among them, both empty unless `record`, the final layout, and
# the number of forced operations.
function _route(target::MappingTarget, dist::Matrix{Int32}, ops::_Ops,
                layout::Vector{Int}, rng::_SplitMix64, stall::Int; record::Bool=true)
    succ, indeg = ops.succ, copy(ops.indeg)
    occupant = zeros(Int, target.nsites)
    for (q, s) in enumerate(layout)
        occupant[s] = q
    end
    r = _Router(target, dist, copy(layout), occupant, Instruction[], Int[], record)

    decay = zeros(Int, target.nsites)
    sincereset = 0
    trail = Tuple{Int,Int}[]   # the SWAPs since the last emission
    forced = 0

    front = nothing           # rebuilt only when an instruction is emitted
    candidates = Tuple{Int,Int}[]
    touching = [Int[] for _ in layout]
    best = Tuple{Int,Int}[]

    # The front layer: `ready` still has to be looked at, from `head` on, and
    # `blocked` waits for a SWAP.
    ready = findall(iszero, indeg)
    head = 1
    blocked = Int[]
    while true
        emitted = false
        while head <= length(ready)
            i = ready[head]
            head += 1
            if ops.adjacent[i] && _gap(r, ops.qubits[i]) > 0
                push!(blocked, i)
                continue
            end
            emitted = true
            if record
                inst = ops.insts[i]
                sites = map(q -> r.layout[q], getqubits(inst))
                push!(r.out, sites == getqubits(inst) ? inst :
                             Instruction(getoperation(inst), sites, getbits(inst), getztargets(inst)))
            end
            for s in succ[i]
                indeg[s] -= 1
                indeg[s] == 0 && push!(ready, s)
            end
        end
        if emitted
            fill!(decay, 0)
            sincereset = 0
            empty!(trail)
            front = nothing
        end
        isempty(blocked) && break

        if length(trail) >= stall
            for (p, q) in Iterators.reverse(trail)
                _unswap!(r, p, q)
            end
            empty!(trail)
            fill!(decay, 0)
            sincereset = 0
            # The first of the blocked operations with the smallest gap.
            i = blocked[argmin(map(k -> _gap(r, ops.qubits[k]), blocked))]
            qubits = ops.qubits[i]
            length(qubits) == 2 ? _force!(r, qubits[1], qubits[2]) : _forcemany!(r, qubits)
            forced += 1
        else
            isnothing(front) && (front = _Front(r, ops, blocked, touching))
            # The edges with an end holding a qubit of the front, in sorted order.
            empty!(candidates)
            for k in 1:front.nfront, x in ops.qubits[front.members[k]]
                s = r.layout[x]
                for v in target._neighbours[s]
                    push!(candidates, minmax(s, v))
                end
            end
            # The default sort allocates scratch space, and `unique!` a set.
            sort!(candidates; alg=QuickSort)
            empty!(best)
            bestscore = typemax(Int)
            for (k, (p, q)) in enumerate(candidates)
                k > 1 && candidates[k-1] == (p, q) && continue
                score = _score(front, r, ops, decay, p, q)
                if score < bestscore
                    bestscore = score
                    empty!(best)
                end
                score == bestscore && push!(best, (p, q))
            end
            p, q = best[_below!(rng, length(best))+1]
            _shifted!(front, r, ops, p, q, true)
            _swap!(r, p, q)
            push!(trail, (p, q))
            decay[p] += 1
            decay[q] += 1
            sincereset += 1
            if sincereset == _DECAY_RESET
                fill!(decay, 0)
                sincereset = 0
            end
        end
        # `ready` has been looked at in full.
        empty!(ready)
        head = 1
        append!(ready, blocked)
        empty!(blocked)
    end
    return r.out, r.swaps, r.layout, forced
end

# Two-qubit depth of a mapped circuit: the number of layers of operations on
# two or more sites, barriers left out, routing SWAPs counted.
function _depth(out::Vector{Instruction}, nsites::Int)
    level = zeros(Int, nsites)
    depth = 0
    for inst in out
        _needsadjacency(inst) || continue
        l = 1 + maximum(s -> level[s], getqubits(inst))
        foreach(s -> level[s] = l, getqubits(inst))
        depth = max(depth, l)
    end
    return depth
end
