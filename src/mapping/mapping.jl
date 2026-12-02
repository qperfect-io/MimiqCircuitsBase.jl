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

# Mapping of a circuit to a device with limited connectivity. The router sees
# only the qubits, bits and z-variables each instruction touches: operations
# are never opened or changed, so symbolic parameters stay symbolic.

# An instruction as error messages show it.
_showinst(inst::Instruction) = sprint(show, MIME("text/plain"), inst)

include("target.jl")
include("route.jl")
include("layout.jl")
include("embed.jl")

# Operations whose value depends on the order of the qubits in the register.
const _OrderDependent = Union{Amplitude,BondDim,SchmidtRank,VonNeumannEntropy}

_orderdependent(op::Operation) = iswrapper(op) ? _orderdependent(getoperation(op)) : op isa _OrderDependent
_orderdependent(op::Block) = any(inst -> _orderdependent(getoperation(inst)), op)

@doc raw"""
    MappingResult

What [`map_circuit`](@ref) returns.

For a circuit of gates, the mapped circuit does on the device what the
original does on its qubits. Put a state of the logical qubits on the sites
given by `initial_layout`, with every other site in `|0⟩`, and run `circuit`:
the result is the state the original circuit gives, on the sites given by
`final_layout`, with every other site in `|0⟩`. The two agree exactly, global
phase included.

The layouts differ whenever SWAPs were inserted: no SWAPs are added at the end
to bring the qubits back. Classical bits and z-variables are never renamed, so
measurements write where they did in the original circuit.

## Fields

* `circuit`: the mapped circuit. Its qubit indices are sites.
* `nsites`: number of sites of the target. The circuit alone does not tell it
  when the last sites are idle.
* `initial_layout`: `initial_layout[q]` is the site that holds logical qubit
  `q` before the first instruction. All different.
* `final_layout`: the same after the last instruction.
* `inserted_swaps`: positions in `circuit` of the SWAP gates added by the
  mapping. A `GateSWAP` of the original circuit is not listed.
* `seed`: the seed the mapping used, also when it was drawn at random. Passing
  it back to [`map_circuit`](@ref) with the same arguments gives the same
  result.
* `trials`: the number of trials asked for.
* `forced`: the number of operations of the returned pass that the router
  could not bring together by its scoring within its step limit and moved
  along a shortest path instead. The limit counts SWAPs, not distance, so a
  single operation on distant qubits can be forced with an optimal SWAP
  count. A count that is high relative to the circuit means the search is
  doing badly on this circuit and target.

Two results are equal when all their fields are.
"""
struct MappingResult
    circuit::Circuit
    nsites::Int
    initial_layout::Vector{Int}
    final_layout::Vector{Int}
    inserted_swaps::Vector{Int}
    seed::Int
    trials::Int
    forced::Int
end

Base.:(==)(a::MappingResult, b::MappingResult) =
    all(getfield(a, f) == getfield(b, f) for f in fieldnames(MappingResult))

# The circuit is left out: `hash` of a `Circuit` does not follow its `==`.
Base.hash(r::MappingResult, h::UInt) =
    hash((r.nsites, r.initial_layout, r.final_layout, r.inserted_swaps, r.seed, r.trials, r.forced), h)

# Index of the first instruction that is not local on `target` and why, or
# `nothing` if there is none.
function _nonlocal(c::Circuit, target::MappingTarget)
    for (i, inst) in enumerate(c)
        qubits = getqubits(inst)
        for q in qubits
            q > target.nsites && return i, "acts on site $q, the target has $(target.nsites) sites"
        end
        (length(qubits) < 2 || getoperation(inst) isa Barrier) && continue
        length(qubits) > target.max_arity &&
            return i, "acts on $(length(qubits)) qubits, the target runs at most $(target.max_arity)"
        for k in 1:length(qubits), l in k+1:length(qubits)
            a, b = qubits[k], qubits[l]
            insorted(a, target._neighbours[b]) ||
                return i, "acts on sites $a and $b, which do not interact"
        end
    end
    return nothing
end

@doc raw"""
    check_mapped(circuit, target)

Check that every instruction of `circuit` is local on `target`.

The qubit indices of `circuit` are read as sites. An instruction is local when
its sites exist and, if it acts on two or more of them, when they interact
pairwise and are not more than `target.max_arity`. A [`Barrier`](@ref) may
span any sites.

Throws an `ArgumentError` at the first instruction that is not local, with its
index and the reason. Returns `nothing` otherwise.

## Examples

```jldoctest
julia> c = push!(Circuit(), GateCX(), 1, 2);

julia> push!(c, GateCX(), 1, 3);

julia> check_mapped(c, line_target(3))
ERROR: ArgumentError: instruction 2 (CX @ q[1], q[3]) acts on sites 1 and 3, which do not interact
[...]
```
"""
function check_mapped(c::Circuit, target::MappingTarget)
    found = _nonlocal(c, target)
    isnothing(found) && return nothing
    i, why = found
    throw(ArgumentError("instruction $i ($(_showinst(c[i]))) $why"))
end

@doc raw"""
    map_circuit(circuit, target; initial_layout=nothing, trials=10, seed=nothing) -> MappingResult

Map `circuit` to `target`.

Returns a circuit on the sites of the target in which every operation on two
or more qubits acts on sites that interact pairwise, together with the
position of every logical qubit before and after. See [`MappingResult`](@ref)
for the exact relation between the two circuits.

Instructions are kept whole and only moved to the sites of their qubits.
Operations on up to `target.max_arity` qubits are native: a `CCZ` on a target
with `max_arity = 3` stays one instruction, placed on three sites that all
interact.
Where the qubits of an operation are apart, SWAP gates bring them together,
chosen with SABRE (Li, Ding and Xie, arXiv:1809.02573, with the refinements of
Zou et al., arXiv:2409.08368): each SWAP is the one that brings the waiting
operations, and the next ones, closest together. When that makes no progress,
the waiting operation whose qubits are closest is brought together directly.
Instructions that share no
qubit, bit or z-variable may come out in a different order.

If the circuit is already local on the target, with qubit `q` on site `q`, it
is returned as it is. Otherwise the starting layout is searched for in the
largest connected part of the target.

A circuit whose interactions fit the target is placed without SWAPs, its
instructions in their original order: a bounded backtracking search, in the
style of VF2 (Cordella et al.), looks for a layout under which every operation
is already local. If it finds none within its budget, each of `trials` layout
trials starts from a layout (qubit `q` on the `q`-th site of that part, then a
greedy one placing qubits that share many operations close together, then
random ones around its centre), routes the circuit forward and backward five
times, then forward once more, and keeps that last pass. From the starting
layout of the best trial, `trials` more routing passes run. The result is the
best pass seen: the fewest inserted SWAPs, then the smallest depth counting
only operations on two or more qubits, then the earliest.

The search is random, but the same `seed` gives the same result.

Run [`remove_swaps`](@ref) and other passes that reorder qubits before
mapping, never after: they would undo it.

## Arguments

* `circuit`: the circuit to map. It is not modified.
* `target`: the device, a [`MappingTarget`](@ref).
* `initial_layout`: the site of every logical qubit at the start, all
  different. It may be longer than the circuit is wide, to place qubits the
  circuit does not use. When given it is used as it is, also if the circuit is
  already local, and only the routing passes run.
* `trials`: the number of layout trials and of routing passes, at least 1.
  More trials take longer and may insert fewer SWAPs.
* `seed`: an integer in `0:typemax(Int64)`. Without one, a seed is drawn from
  the system's random source. The seed used is stored in the result.

Throws an `ArgumentError`, naming the instruction, if an operation other than
a barrier acts on more than `target.max_arity` qubits (decompose it first), or
if the circuit holds an `Amplitude`, `BondDim`, `SchmidtRank` or
`VonNeumannEntropy`, directly or inside another operation such as an
`IfStatement`, a `Repeat` or a `Block`, whose meaning depends on the order of
the qubits. It also
throws if the circuit has more qubits than the largest connected part of the
target has sites, if `initial_layout` is not valid or puts the qubits of an
operation on sites that no path joins, if an operation acts on `k >= 3` qubits
and the connected part of the target its qubits start in has no `k` sites
that all interact, and if `trials` or `seed` is out of range.

## Examples

A CX between the two ends of a three-site line. The search places the two
qubits on neighbouring sites, so no SWAP is needed, and the idle qubit 2 takes
the site left free:

```jldoctest
julia> c = push!(Circuit(), GateCX(), 1, 3);

julia> result = map_circuit(c, line_target(3); seed=1);

julia> result.circuit
2-qubit circuit with 1 instruction:
└── CX @ q[1], q[2]

julia> result.initial_layout, result.final_layout
([1, 3, 2], [1, 3, 2])

julia> result.seed, result.trials, result.forced
(1, 10, 0)
```

With qubit `q` held on site `q`, one SWAP brings them together, and the qubits
end on other sites than they started:

```jldoctest
julia> c = push!(Circuit(), GateCX(), 1, 3);

julia> result = map_circuit(c, line_target(3); initial_layout=[1, 2, 3], seed=1);

julia> result.circuit
3-qubit circuit with 2 instructions:
├── SWAP @ q[2:3]
└── CX @ q[1], q[2]

julia> result.initial_layout, result.final_layout
([1, 2, 3], [1, 3, 2])

julia> result.inserted_swaps
1-element Vector{Int64}:
 1
```

A Toffoli on a target that runs three-qubit gates natively. With diagonal
neighbours, sites 1, 2 and 5 interact pairwise, so one SWAP brings the third
qubit next to the other two and the gate is emitted whole:

```jldoctest
julia> c = push!(Circuit(), GateCCX(), 1, 2, 3);

julia> target = grid_target(2, 3; radius=sqrt(2), max_arity=3);

julia> map_circuit(c, target; initial_layout=[1, 2, 3], seed=1).circuit
5-qubit circuit with 2 instructions:
├── SWAP @ q[3,5]
└── C₂X @ q[1:2], q[5]
```

At radius 1 no three sites interact pairwise, so the gate cannot run:

```jldoctest
julia> c = push!(Circuit(), GateCCX(), 1, 2, 3);

julia> map_circuit(c, grid_target(2, 3; max_arity=3); seed=1)
ERROR: ArgumentError: instruction 1 (C₂X @ q[1:2], q[3]) acts on 3 qubits, the target has no 3 sites that all interact
[...]
```
"""
function map_circuit(c::Circuit, target::MappingTarget; initial_layout=nothing, trials=10, seed=nothing)
    (trials isa Integer && !(trials isa Bool) && trials >= 1) ||
        throw(ArgumentError("trials must be an integer of at least 1, got $trials"))
    isnothing(seed) || (seed isa Integer && !(seed isa Bool) && 0 <= seed <= typemax(Int64)) ||
        throw(ArgumentError("seed must be an integer from 0 to $(typemax(Int64)), got $seed"))
    return _map_circuit(c, target; initial_layout=initial_layout, trials=Int(trials), seed=seed)
end

# `map_circuit` with two more settings for tests. `stall` is the number of
# SWAPs without an emission after which the router forces an operation,
# `10 * n` for `n` placed qubits when `nothing`; 0 leaves only forced routing.
# `trials = 0` runs a single pass from `initial_layout`, or qubit `q` on the
# `q`-th site of the largest part of the target, without the embedding search.
function _map_circuit(c::Circuit, target::MappingTarget; initial_layout=nothing, trials::Int=10,
                      seed=nothing, stall=nothing)
    seed = isnothing(seed) ? rand(RandomDevice(), 0:typemax(Int64)) : Int(seed)
    n = numqubits(c)
    if !isnothing(initial_layout)
        layout = collect(Int, initial_layout)
        length(layout) < n && throw(ArgumentError(
            "initial_layout places $(length(layout)) qubits, the circuit has $n"))
        allunique(layout) || throw(ArgumentError("initial_layout uses a site more than once"))
        for s in layout
            1 <= s <= target.nsites || throw(ArgumentError(
                "initial_layout uses site $s, outside the sites 1 to $(target.nsites)"))
        end
        n = length(layout)
    end

    for (i, inst) in enumerate(c)
        op = getoperation(inst)
        _orderdependent(op) && throw(ArgumentError(
            "instruction $i ($(_showinst(inst))) depends on the order of the qubits and cannot be mapped"))
        numqubits(inst) > target.max_arity && !(op isa Barrier) && throw(ArgumentError(
            "instruction $i ($(_showinst(inst))) acts on $(numqubits(inst)) qubits, " *
            "the target runs at most $(target.max_arity); decompose it first"))
    end

    if isnothing(initial_layout) && isnothing(_nonlocal(c, target))
        return MappingResult(Circuit(collect(Instruction, c)), target.nsites, collect(1:n), collect(1:n), Int[],
                             seed, trials, 0)
    end

    dist = _distances(target)
    ops = _Ops(collect(Instruction, c))
    comp = nothing
    if isnothing(initial_layout)
        comp = _largestcomponent(dist)
        length(comp) < n && throw(ArgumentError(
            "the circuit has $n qubits, the largest connected part of the target has $(length(comp)) sites"))
        layout = comp[1:n]
    else
        # SWAPs never move a qubit to another component, so this keeps every
        # gap finite.
        for i in eachindex(ops.insts)
            ops.adjacent[i] || continue
            sites = map(q -> layout[q], ops.qubits[i])
            all(s -> dist[s, sites[1]] != _FAR, sites) || throw(ArgumentError(
                "instruction $i ($(_showinst(ops.insts[i]))) acts on qubits placed on sites that no path joins"))
        end
    end
    # Whether the component of each starting site has `k` pairwise interacting
    # sites, by `k` and the lowest site of the component.
    found = Dict{Tuple{Int,Int},Bool}()
    for (i, qubits) in enumerate(ops.qubits)
        k = length(qubits)
        (ops.adjacent[i] && k >= 3) || continue
        sites = _component(dist, layout[qubits[1]])
        get!(() -> _eachclique(_ -> true, target, k, sites), found, (k, sites[1])) || throw(ArgumentError(
            "instruction $i ($(_showinst(ops.insts[i]))) acts on $k qubits, the target has no $k sites that all interact"))
    end
    if trials >= 1 && isnothing(initial_layout)
        f = _embed(ops, n, target, comp, _EMBED_BUDGET)
        if !isnothing(f)
            out = map(ops.insts) do inst
                Instruction(getoperation(inst), map(q -> f[q], getqubits(inst)), getbits(inst), getztargets(inst))
            end
            mapped = Circuit(out)
            check_mapped(mapped, target)
            return MappingResult(mapped, target.nsites, f, copy(f), Int[], seed, trials, 0)
        end
    end
    stall = something(stall, _STALL_FACTOR * length(layout))

    if trials == 0
        out, swaps, final, forced = _route(target, dist, ops, layout, _stream(seed, 0), stall)
    else
        layout, (out, swaps, final, forced) = _trials(target, dist, ops, comp, layout, trials, seed, stall)
    end
    mapped = Circuit(out)
    check_mapped(mapped, target)
    return MappingResult(mapped, target.nsites, layout, final, swaps, seed, trials, forced)
end
