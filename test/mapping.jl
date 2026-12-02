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

using MimiqCircuitsBase
using LinearAlgebra
using Random
using Test
using Symbolics

# The embeddings and the simulation below are written here on purpose: they
# know nothing of how the router works. Qubit 1 is the most significant bit of
# a basis state.

_mapmatrix(inst, nq) = ComplexF64.(MimiqCircuitsBase.unwrapvalue.(matrix(inst, nq)))

# Unitary of a circuit of gates on `nq` qubits.
_mapunitary(c, nq) = foldl((u, inst) -> _mapmatrix(inst, nq) * u, c; init=Matrix{ComplexF64}(I, 2^nq, 2^nq))

# Isometry that puts logical qubit `q` on site `layout[q]` and |0⟩ on every
# other site.
function _embedding(layout, nsites)
    n = length(layout)
    E = zeros(2^nsites, 2^n)
    for x in 0:2^n-1
        y = sum(((x >> (n - q)) & 1) << (nsites - s) for (q, s) in enumerate(layout))
        E[y+1, x+1] = 1
    end
    return E
end

# `U_mapped · E_initial == E_final · U_logical`.
function _contract(c, r)
    n, nsites = length(r.initial_layout), r.nsites
    lhs = _mapunitary(r.circuit, nsites) * _embedding(r.initial_layout, nsites)
    rhs = _embedding(r.final_layout, nsites) * _mapunitary(c, n)
    return isapprox(lhs, rhs; atol=1e-12)
end

# Exact probability of every final value of the bits of `c`, run from |0...0⟩.
# Gates and measurements only.
function _distribution(c, nq)
    psi = zeros(ComplexF64, 2^nq)
    psi[1] = 1
    branches = [(1.0, psi, zeros(Int, numbits(c)))]
    for inst in c
        if !(getoperation(inst) isa Measure)
            M = _mapmatrix(inst, nq)
            branches = [(p, M * s, b) for (p, s, b) in branches]
            continue
        end
        q, bit = getqubit(inst, 1), getbit(inst, 1)
        split = empty(branches)
        for (p, s, b) in branches, value in 0:1
            part = [((x >> (nq - q)) & 1) == value ? s[x+1] : zero(ComplexF64) for x in 0:2^nq-1]
            w = real(part' * part)
            w > 1e-12 || continue
            b2 = copy(b)
            b2[bit] = value
            push!(split, (p * w, part / sqrt(w), b2))
        end
        branches = split
    end
    dist = Dict{Vector{Int},Float64}()
    for (p, _, b) in branches
        dist[b] = get(dist, b, 0.0) + p
    end
    return dist
end

function _maprandcircuit(rng, nq, n; measure=false)
    c = Circuit()
    for _ in 1:n
        r = rand(rng)
        a, b = randperm(rng, nq)[1:2]
        if r < 0.55
            push!(c, rand(rng, [GateCX(), GateCZ(), GateSWAP(), GateCRZ(0.3), GateRZZ(-0.3)]), a, b)
        elseif measure && r < 0.7
            push!(c, Measure(), a, rand(rng, 1:3))
        else
            push!(c, rand(rng, [GateH(), GateT(), GateRX(0.4), GateSX()]), a)
        end
    end
    return c
end

# Forced routing alone, from the identity layout: deterministic and
# independent of the scoring.
_forced(c, target; kwargs...) = MimiqCircuitsBase._map_circuit(c, target; trials=0, seed=0, stall=0, kwargs...)

_kinds(c) = [typeof(getoperation(inst)) for inst in c]
_sites(c) = [getqubits(inst) for inst in c]

# Site 1 of "two parts" is not in the largest part, so the default layout is
# not the identity there.
const _MAPTARGETS = [
    "line" => line_target(5),
    "ring" => ring_target(6),
    "grid" => grid_target(2, 3),
    "diagonals" => grid_target(2, 3; radius=sqrt(2)),
    "star" => MappingTarget(5, [(1, 2), (1, 3), (1, 4), (1, 5)]),
    "two parts" => MappingTarget(6, [(1, 2), (3, 4), (4, 5), (5, 6)]),
]

@testset "contract and locality: $name" for (name, target) in _MAPTARGETS
    rng = MersenneTwister(1)
    for seed in 1:3, _ in 1:20
        c = _maprandcircuit(rng, rand(rng, 2:4), rand(rng, 1:25))
        for r in (map_circuit(c, target; seed=seed), map_circuit(c, target; seed=seed, trials=1), _forced(c, target))
            @test isnothing(check_mapped(r.circuit, target))
            @test _contract(c, r)
            @test r.nsites == target.nsites
            @test length(r.circuit) == length(c) + length(r.inserted_swaps)
            @test all(k -> getoperation(r.circuit[k]) isa GateSWAP, r.inserted_swaps)
        end
    end
end

@testset "contract with a layout: $name" for (name, target) in _MAPTARGETS[[1, 2, 3, 5]]
    rng = MersenneTwister(2)
    for _ in 1:20
        nq = rand(rng, 2:4)
        c = _maprandcircuit(rng, nq, rand(rng, 1:25))
        layout = randperm(rng, target.nsites)[1:nq]
        for r in (map_circuit(c, target; initial_layout=layout, seed=4), _forced(c, target; initial_layout=layout))
            @test r.initial_layout == layout
            @test _contract(c, r)
        end
    end
end

@testset "forced routing" begin
    r = _forced(push!(Circuit(), GateCX(), 1, 3), line_target(3))
    @test _kinds(r.circuit) == [GateSWAP, GateCX]
    @test _sites(r.circuit) == [(2, 3), (1, 2)]
    @test r.initial_layout == [1, 2, 3]
    @test r.final_layout == [1, 3, 2]
    @test r.inserted_swaps == [1]

    # Five sites apart: three SWAPs, the first qubit moves one site and the
    # second two.
    r = _forced(push!(Circuit(), GateCZ(), 1, 5), line_target(5))
    @test _sites(r.circuit) == [(1, 2), (4, 5), (3, 4), (2, 3)]
    @test r.final_layout == [2, 1, 4, 5, 3]
    @test r.forced == 1
end

@testset "local circuit is returned unchanged" begin
    c = Circuit()
    push!(c, GateH(), 1)
    push!(c, GateCX(), 1, 2)
    push!(c, GateCX(), 2, 3)
    r = map_circuit(c, line_target(4); seed=5, trials=3)
    @test r.circuit !== c
    @test all(r.circuit[k] === c[k] for k in 1:length(c)) && length(r.circuit) == length(c)
    @test r.initial_layout == r.final_layout == [1, 2, 3]
    @test isempty(r.inserted_swaps)
    @test r.nsites == 4
    @test (r.seed, r.trials, r.forced) == (5, 3, 0)
    @test 0 <= map_circuit(c, line_target(4)).seed <= typemax(Int64)

    # The qubits start at the two ends and in the middle of a longer line, so
    # the SWAPs go through idle sites. The contract has them back in |0⟩.
    r = map_circuit(c, line_target(6); initial_layout=[1, 6, 3], seed=1)
    @test !isempty(r.inserted_swaps)
    @test _contract(c, r)
end

@testset "check_mapped names the instruction" begin
    target = line_target(3)
    c = push!(Circuit(), GateCX(), 1, 2)
    push!(c, GateCX(), 1, 3)
    @test_throws ArgumentError("instruction 2 (CX @ q[1], q[3]) acts on sites 1 and 3, which do not interact") check_mapped(c, target)
    @test_throws ArgumentError("instruction 1 (H @ q[4]) acts on site 4, the target has 3 sites") check_mapped(push!(Circuit(), GateH(), 4), target)
    @test_throws ArgumentError check_mapped(push!(Circuit(), GateCCX(), 1, 2, 3), target)
    # A barrier may span sites that do not interact.
    @test isnothing(check_mapped(push!(Circuit(), Barrier(2), 1, 3), target))
end

@testset "measurements keep their bits" begin
    target = line_target(5)
    rng = MersenneTwister(3)
    measures(c) = sort([getbits(inst) for inst in c if getoperation(inst) isa Measure])
    for _ in 1:20
        c = _maprandcircuit(rng, 4, rand(rng, 5:25); measure=true)
        push!(c, Measure(), 1:4, 1:4)
        r = map_circuit(c, target; seed=1)
        @test measures(r.circuit) == measures(c)
        expected = _distribution(c, 4)
        got = _distribution(r.circuit, 5)
        @test keys(got) == keys(expected)
        @test all(isapprox(got[b], p; atol=1e-12) for (b, p) in expected)
    end
end

@testset "what is routed" begin
    # A SWAP of the circuit is kept and not listed.
    c = push!(Circuit(), GateSWAP(), 1, 2)
    push!(c, GateSWAP(), 1, 4)
    r = map_circuit(c, line_target(4); seed=1)
    @test count(==(GateSWAP), _kinds(r.circuit)) == 2 + length(r.inserted_swaps)
    @test !(1 in r.inserted_swaps)
    @test _contract(c, r)

    # Symbolic parameters come out untouched.
    @variables x
    c = push!(Circuit(), GateRX(2x), 1)
    push!(c, GateRZZ(x), 1, 4)
    r = map_circuit(c, line_target(4); seed=1)
    @test all(k -> count(inst -> getoperation(inst) === getoperation(c[k]), r.circuit) == 1, 1:2)

    # Barriers need no adjacency.
    c = push!(Circuit(), Barrier(4), 1, 2, 3, 4)
    push!(c, GateCX(), 1, 4)
    r = _forced(c, line_target(4))
    @test r.circuit[1] === c[1]
    @test length(r.inserted_swaps) == 2

    # Instructions without targets keep their place.
    c = push!(Circuit(), GateCX(), 1, 4)
    push!(c, Tick())
    push!(c, GateH(), 2)
    push!(c, Tick())
    @test _kinds(_forced(c, line_target(4)).circuit) == [GateSWAP, GateSWAP, GateCX, Tick, GateH, Tick]
    push!(c, GateCX(), 2, 3)
    push!(c, GateCX(), 1, 3)
    for seed in 1:5
        kinds = _kinds(map_circuit(c, line_target(4); initial_layout=1:4, seed=seed).circuit)
        @test filter(k -> k != GateSWAP, kinds)[1:5] == [GateCX, Tick, GateH, Tick, GateCX]
        @test findfirst(==(Tick), kinds) < findfirst(==(GateH), kinds) < findlast(==(Tick), kinds) <
              findlast(k -> k != GateSWAP, kinds)
    end
end

@testset "fixed layout" begin
    c = push!(Circuit(), GateCX(), 1, 2)
    push!(c, GateCX(), 2, 3)
    target = line_target(5)
    r = map_circuit(c, target; initial_layout=[5, 4, 3, 1], seed=1)
    @test r.initial_layout == r.final_layout == [5, 4, 3, 1]
    @test _sites(r.circuit) == [(5, 4), (4, 3)]
    # The layout is used even when the circuit is local as written.
    for seed in 1:5
        r = map_circuit(c, target; initial_layout=[1, 3, 5], seed=seed)
        @test r.initial_layout == [1, 3, 5]
        @test !isempty(r.inserted_swaps)
        @test _contract(c, r)
    end
    @test length(_forced(c, target; initial_layout=[1, 3, 5]).inserted_swaps) == 3

    c = push!(Circuit(), GateCX(), 1, 3)
    @test_throws ArgumentError("initial_layout places 2 qubits, the circuit has 3") map_circuit(c, target; initial_layout=[1, 2])
    @test_throws ArgumentError("initial_layout uses a site more than once") map_circuit(c, target; initial_layout=[1, 2, 2])
    @test_throws ArgumentError("initial_layout uses site 6, outside the sites 1 to 5") map_circuit(c, target; initial_layout=[1, 2, 6])
end

@testset "rejections name the instruction" begin
    for (op, targets, message) in [
        (GateCCX(), (1, 2, 3), "instruction 2 (C₂X @ q[1:2], q[3]) acts on 3 qubits, the target runs at most 2; decompose it first"),
        (Amplitude(bs"000"), (1,), "instruction 2 (Amplitude(bs\"000\") @ z[1]) depends on the order of the qubits and cannot be mapped"),
        (BondDim(), (2, 1), "instruction 2 (BondDim @ q[2], z[1]) depends on the order of the qubits and cannot be mapped"),
        (SchmidtRank(), (2, 1), "instruction 2 (SchmidtRank @ q[2], z[1]) depends on the order of the qubits and cannot be mapped"),
        (VonNeumannEntropy(), (2, 1), "instruction 2 (VonNeumannEntropy @ q[2], z[1]) depends on the order of the qubits and cannot be mapped"),
    ]
        c = push!(Circuit(), GateCX(), 1, 3)
        push!(c, op, targets...)
        before = collect(c)
        @test_throws ArgumentError(message) map_circuit(c, line_target(3))
        @test length(c) == length(before) && all(c[k] === before[k] for k in 1:length(c))
    end
    # Inside another operation, they are refused as well.
    for (op, targets) in [
        (IfStatement(Amplitude(bs"000"), bs"1"), (1, 1)),
        (WhileStatement(Amplitude(bs"000"), bs"1"), (1, 1)),
        (Repeat(2, Amplitude(bs"000")), (1,)),
        (Block(push!(Circuit(), BondDim(), 2, 1)), (2, 1, 1)),
    ]
        c = push!(Circuit(), GateCX(), 1, 3)
        push!(c, op, targets...)
        err = try
            map_circuit(c, line_target(3))
        catch e
            e
        end
        @test err isa ArgumentError && occursin("instruction 2", err.msg) && occursin("depends on the order of the qubits", err.msg)
    end
    @test_throws ArgumentError("the circuit has 5 qubits, the largest connected part of the target has 4 sites") map_circuit(push!(Circuit(), GateCX(), 1, 5), line_target(4))
end

@testset "targets" begin
    target = MappingTarget(4, [(3, 2), (1, 2), (2, 3), (2, 1), (4, 3)])
    @test target.edges == [(1, 2), (2, 3), (3, 4)]
    @test target == line_target(4)
    # `edges` is a copy.
    push!(target.edges, (1, 4))
    @test target == line_target(4)
    @test :edges in propertynames(target) && :_edges ∉ propertynames(target)
    @test target != ring_target(4)

    @test_throws ArgumentError MappingTarget(3, [(2, 2)])
    @test_throws ArgumentError MappingTarget(3, [(1, 4)])
    @test_throws ArgumentError MappingTarget(3, [(0, 1)])
    @test_throws ArgumentError MappingTarget(3, []; positions=[(0, 0)])
    @test_throws ArgumentError("max_arity must be at least 2, got 1") MappingTarget(3, [(1, 2)]; max_arity=1)
    @test grid_target(2, 2; radius=sqrt(2), max_arity=4).max_arity == 4
    @test MappingTarget([(0, 0), (0, 1)], 1; max_arity=3).max_arity == 3
    @test line_target(3; max_arity=3) != line_target(3)

    @test isempty(line_target(1).edges)
    @test ring_target(2).edges == [(1, 2)]
    @test ring_target(4).edges == [(1, 2), (1, 4), (2, 3), (3, 4)]
    grid = grid_target(2, 3)
    @test grid.edges == [(1, 2), (1, 4), (2, 3), (2, 5), (3, 6), (4, 5), (5, 6)]
    @test grid.positions[5] == [1.0, 1.0]
    # 4, 8 and 12 neighbours for an atom inside the array.
    for (radius, neighbours) in [(1, 4), (sqrt(2), 8), (2, 12)]
        @test count(e -> 13 in e, grid_target(5, 5; radius=radius).edges) == neighbours
    end
    # An array with a missing atom is the positions that are left.
    holed = MappingTarget([(0, 0), (0, 1), (1, 1), (2, 0), (2, 1)], 1)
    @test holed.edges == [(1, 2), (2, 3), (3, 5), (4, 5)]
    @test holed.positions[4] == [2.0, 0.0]

    # Sites exactly one radius apart interact, however their coordinates round.
    triangular = [(c + r % 2 / 2, r * sqrt(3) / 2) for r in 0:5 for c in 0:5]
    @test length(MappingTarget(triangular, 1.0).edges) == 85
    for spacing in (5.3, 0.1)
        square = [(spacing * r, spacing * c) for r in 0:4 for c in 0:4]
        @test length(MappingTarget(square, spacing).edges) == 40
    end
    # The tolerance does not reach the next shell of neighbours.
    @test length(grid_target(5, 5; radius=1.41).edges) == 40

    @test_throws ArgumentError MappingTarget([(0, 0), (1,)], 1)
    @test_throws ArgumentError MappingTarget(2, [(1, 2)]; positions=[(0, 0), (1,)])
    @test_throws MethodError MappingTarget(3.0, [(1, 2)])
end

@testset "disconnected target uses the largest part" begin
    target = MappingTarget(6, [(1, 2), (3, 4), (4, 5), (5, 6)])
    c = push!(Circuit(), GateCX(), 1, 3)
    @test _forced(c, target).initial_layout == [3, 4, 5]
    r = map_circuit(c, target; seed=1)
    @test all(in(3:6), r.initial_layout)
    @test _contract(c, r)
    # A circuit that is local as written stays where it is, across parts.
    c = push!(Circuit(), GateCX(), 1, 2)
    push!(c, GateCX(), 3, 4)
    @test map_circuit(c, target).initial_layout == [1, 2, 3, 4]
    @test_throws ArgumentError("the circuit has 5 qubits, the largest connected part of the target has 4 sites") map_circuit(push!(Circuit(), GateCX(), 1, 5), target)
    @test_throws ArgumentError("instruction 1 (CX @ q[1], q[2]) acts on qubits placed on sites that no path joins") map_circuit(push!(Circuit(), GateCX(), 1, 2), target; initial_layout=[1, 3])
    # The first such instruction in circuit order, wherever routing would meet it.
    c = push!(Circuit(), GateCX(), 1, 2)
    push!(c, GateCX(), 2, 3)
    @test_throws ArgumentError("instruction 2 (CX @ q[2], q[3]) acts on qubits placed on sites that no path joins") map_circuit(c, target; initial_layout=[3, 6, 1])
end

@testset "seeds and trials" begin
    rng = MersenneTwister(5)
    target = grid_target(3, 3)
    for _ in 1:10
        c = _maprandcircuit(rng, 9, 40)
        r = map_circuit(c, target; seed=11)
        again = map_circuit(c, target; seed=11)
        @test again.circuit == r.circuit && again.initial_layout == r.initial_layout
        @test (again.final_layout, again.inserted_swaps) == (r.final_layout, r.inserted_swaps)
        @test again == r && hash(again) == hash(r)
        @test (r.seed, r.trials) == (11, 10)
        # The seed stored by a call without one reproduces it.
        free = map_circuit(c, target; trials=3)
        replay = map_circuit(c, target; trials=3, seed=free.seed)
        @test replay.circuit == free.circuit && replay.initial_layout == free.initial_layout
    end

    c = push!(Circuit(), GateCX(), 1, 3)
    for trials in (0, -1, 1.5, true, nothing)
        @test_throws ArgumentError map_circuit(c, line_target(3); trials=trials)
    end
    @test_throws ArgumentError("trials must be an integer of at least 1, got 0") map_circuit(c, line_target(3); trials=0)
    for seed in (-1, big(2)^63, UInt64(2)^63, 1.0, false, "1")
        @test_throws ArgumentError map_circuit(c, line_target(3); seed=seed)
    end
    @test_throws ArgumentError("seed must be an integer from 0 to 9223372036854775807, got -1") map_circuit(c, line_target(3); seed=-1)
    @test map_circuit(c, line_target(3); seed=typemax(Int64)).seed == typemax(Int64)
    @test map_circuit(c, line_target(3); seed=UInt8(3)).seed === 3
end

@testset "SplitMix64" begin
    rng = MimiqCircuitsBase._SplitMix64(0)
    @test [MimiqCircuitsBase._next!(rng) for _ in 1:3] == [0xE220A8397B1DCDAF, 0x6E789E6AA1B965F4, 0x06C45D188009454F]
    # Trial `j` is seeded with output `j + 1`.
    rng = MimiqCircuitsBase._SplitMix64(0)
    outputs = [MimiqCircuitsBase._next!(rng) for _ in 1:3]
    @test [MimiqCircuitsBase._stream(0, j).state for j in 0:2] == outputs
    # A draw below n is the high word of next() * n.
    rng = MimiqCircuitsBase._SplitMix64(0)
    @test [MimiqCircuitsBase._below!(rng, n) for n in (1, 10, 1 << 40)] ==
          [0, Int((0x6E789E6AA1B965F4 * UInt128(10)) >> 64), Int((0x06C45D188009454F * UInt128(1 << 40)) >> 64)]
    @test MimiqCircuitsBase._shuffle!(MimiqCircuitsBase._SplitMix64(1), collect(1:8)) |> sort == 1:8
end

@testset "relative scoring" begin
    M = MimiqCircuitsBase
    rng = MersenneTwister(6)
    for target in (grid_target(3, 3), grid_target(3, 3; radius=sqrt(2)), line_target(7), ring_target(8))
        dist = M._distances(target)
        for _ in 1:20
            nq = rand(rng, 2:target.nsites)
            ops = M._Ops(collect(Instruction, _maprandcircuit(rng, nq, 40)))
            layout = randperm(rng, target.nsites)[1:nq]
            occupant = zeros(Int, target.nsites)
            occupant[layout] = 1:nq
            r = M._Router(target, dist, layout, occupant, Instruction[], Int[], false)
            blocked = [i for i in findall(iszero, ops.indeg) if ops.adjacent[i]]
            isempty(blocked) && continue
            front = M._Front(r, ops, blocked)
            nfront, next = front.nfront, length(front.members) - front.nfront
            # The plain definition: add up every gap of the front and of the
            # extended set.
            function sums()
                gaps = [M._gap(r, ops.qubits[i]) for i in front.members]
                return sum(gaps[1:nfront]), sum(gaps[nfront+1:end]; init=0), gaps
            end
            for step in 1:5
                decay = rand(rng, 0:4, target.nsites)
                for (p, q) in target.edges
                    M._exchange!(r, p, q)
                    sf, se, _ = sums()
                    M._exchange!(r, p, q)
                    plain = (1000 + max(decay[p], decay[q])) * (next == 0 ? sf : 2 * next * sf + nfront * se)
                    @test M._score(front, r, ops, decay, p, q) == plain
                end
                # Applying a SWAP keeps the stored gaps and sums up to date.
                p, q = rand(rng, target.edges)
                M._shifted!(front, r, ops, p, q, true)
                M._exchange!(r, p, q)
                @test (front.sumfront, front.sumnext, front.gaps) == sums()
            end
        end
    end
end

@testset "stalls end through forced routing" begin
    # A star ties every SWAP of a leaf with the centre, and a stall limit of
    # one undoes every SWAP that does not emit at once.
    star = MappingTarget(6, [(1, k) for k in 2:6])
    rng = MersenneTwister(8)
    forced = 0
    for target in (star, grid_target(3, 3), line_target(6)), seed in 1:5
        c = _maprandcircuit(rng, 6, 30)
        r = MimiqCircuitsBase._map_circuit(c, target; seed=seed, trials=3, stall=1)
        @test isnothing(check_mapped(r.circuit, target))
        @test _contract(c, r)
        forced += r.forced
    end
    @test forced > 0
end

@testset "fewer SWAPs than forced routing" begin
    rng = MersenneTwister(9)
    sabre = baseline = 0
    for target in (line_target(8), grid_target(3, 3), grid_target(3, 4; radius=sqrt(2)), ring_target(8)), _ in 1:10
        c = _maprandcircuit(rng, target.nsites, 40)
        sabre += length(map_circuit(c, target; seed=1).inserted_swaps)
        baseline += length(_forced(c, target).inserted_swaps)
    end
    @test sabre < baseline
end

# Random circuit with gates on one to `maxk` qubits.
function _widecircuit(rng, nq, n, maxk)
    gates = [[GateH(), GateT(), GateRX(0.4)], [GateCX(), GateCZ(), GateRZZ(-0.3)],
             [GateCCX(), GateCSWAP(), GateCCP(0.75)], [GateC3X()]]
    c = Circuit()
    for _ in 1:n
        k = rand(rng, 1:min(maxk, nq))
        push!(c, rand(rng, gates[k]), randperm(rng, nq)[1:k]...)
    end
    return c
end

_triangular(rows, cols) = MappingTarget([(c + r % 2 / 2, r * sqrt(3) / 2) for r in 0:rows-1 for c in 0:cols-1], 1.0; max_arity=3)

@testset "multi-qubit operations: $name" for (name, target) in [
    "grid radius sqrt(2)" => grid_target(2, 3; radius=sqrt(2), max_arity=4),
    "grid radius 2" => grid_target(2, 3; radius=2, max_arity=4),
    "triangular" => _triangular(2, 3),
    "grid 3x3" => grid_target(3, 3; radius=sqrt(2), max_arity=4),
]
    rng = MersenneTwister(10)
    for _ in 1:(target.nsites > 6 ? 3 : 10)
        c = _widecircuit(rng, rand(rng, 3:min(5, target.nsites)), rand(rng, 1:15), target.max_arity)
        for r in (map_circuit(c, target; seed=2), _forced(c, target))
            @test isnothing(check_mapped(r.circuit, target))
            @test _contract(c, r)
            @test length(r.circuit) == length(c) + length(r.inserted_swaps)
        end
    end
end

@testset "multi-qubit operations are emitted whole" begin
    c = push!(Circuit(), GateCCX(), 1, 2, 3)
    r = map_circuit(c, grid_target(3, 3; radius=sqrt(2), max_arity=3); seed=1)
    @test count(inst -> getoperation(inst) isa typeof(GateCCX()), r.circuit) == 1
    @test _contract(c, r)
    message = "instruction 1 (C₂X @ q[1:2], q[3]) acts on 3 qubits, the target has no 3 sites that all interact"
    @test_throws ArgumentError(message) map_circuit(c, grid_target(3, 3; max_arity=3))
    @test_throws ArgumentError(message) _forced(c, grid_target(3, 3; max_arity=3))
    # Wider than max_arity is still refused.
    @test_throws ArgumentError("instruction 1 (C₃X @ q[1:3], q[4]) acts on 4 qubits, the target runs at most 3; decompose it first") map_circuit(push!(Circuit(), GateC3X(), 1, 2, 3, 4), grid_target(3, 3; radius=2, max_arity=3))

    # A triangle in one part of the target only: the check follows the part
    # the qubits start in.
    target = MappingTarget(7, [(1, 2), (1, 3), (2, 3), (4, 5), (5, 6), (6, 7)]; max_arity=3)
    c = push!(Circuit(), GateCCX(), 1, 2, 4)
    r = map_circuit(c, target; initial_layout=[1, 3, 4, 2], seed=1)
    @test _contract(c, r)
    @test_throws ArgumentError("instruction 1 (C₂X @ q[1:2], q[4]) acts on 3 qubits, the target has no 3 sites that all interact") map_circuit(c, target; initial_layout=[4, 5, 1, 7])
    # Without a layout the circuit goes in the larger part, which has none.
    @test_throws ArgumentError map_circuit(c, target)
    # A circuit already local as written stays where it is.
    @test isempty(map_circuit(push!(Circuit(), GateCCX(), 1, 2, 3), target).inserted_swaps)
end

# Sets of `k` sites that interact pairwise, from every subset in lexicographic
# order, independently of the enumeration in the package.
function _cliques(target, k, sites)
    found = Vector{Int}[]
    choose(start, set) = if length(set) == k
        all(insorted(b, target._neighbours[a]) for a in set for b in set if a < b) && push!(found, copy(set))
    else
        for i in start:length(sites)
            choose(i + 1, push!(set, sites[i]))
            pop!(set)
        end
    end
    choose(1, Int[])
    return found
end

@testset "forced routing of multi-qubit operations" begin
    M = MimiqCircuitsBase
    rng = MersenneTwister(11)
    targets = [grid_target(3, 3; radius=sqrt(2), max_arity=4), grid_target(3, 4; radius=2, max_arity=5),
               _triangular(3, 3), MappingTarget(9, [(a, b) for a in 1:9 for b in a+1:9 if rand(rng) < 0.5]; max_arity=4)]
    for target in targets, _ in 1:40
        dist = M._distances(target)
        nq = rand(rng, 3:target.nsites)
        layout = randperm(rng, target.nsites)[1:nq]
        k = rand(rng, 3:min(target.max_arity, nq))
        operands = randperm(rng, nq)[1:k]
        sites = M._component(dist, layout[operands[1]])
        all(x -> layout[x] in sites, operands) || continue
        cliques = _cliques(target, k, sites)
        isempty(cliques) && continue

        # The set closest to the operands, the first on ties, and its hub.
        costs = [sum(dist[layout[x], s] for x in operands, s in C) for C in cliques]
        C = cliques[argmin(costs)]
        hub = C[argmin([sum(dist[layout[x], h] for x in operands) for h in C])]

        occupant = zeros(Int, target.nsites)
        occupant[layout] = 1:nq
        r = M._Router(target, dist, copy(layout), occupant, Instruction[], Int[], true)
        M._forcemany!(r, operands)
        @test sort(r.layout[operands]) == C
        @test all(dist[r.layout[a], r.layout[b]] == 1 for a in operands for b in operands if a != b)

        # Replay the SWAPs to count those that exchange two operands.
        on = zeros(Int, target.nsites)
        on[layout[operands]] .= 1
        exchanges = 0
        for inst in r.out
            a, b = getqubits(inst)
            exchanges += on[a] & on[b]
            on[a], on[b] = on[b], on[a]
        end
        @test length(r.out) <= sum(x -> dist[hub, layout[x]], operands) + k - 1 + exchanges
    end
end

# A CX on every edge of `target`, with site `s` played by qubit `perm[s]`.
function _native(target, perm)
    c = Circuit()
    foreach(q -> push!(c, GateH(), q), 1:target.nsites)
    foreach(((a, b),) -> push!(c, GateCX(), perm[a], perm[b]), target.edges)
    return c
end

_cxs(pairs) = foldl((c, (a, b)) -> push!(c, GateCX(), a, b), pairs; init=Circuit())

# Placed without SWAPs, each instruction where `r.initial_layout` puts its
# qubits, in the original order.
function _isembedded(c, target, r)
    f = r.initial_layout
    return isempty(r.inserted_swaps) && r.final_layout == f && r.forced == 0 &&
           isnothing(check_mapped(r.circuit, target)) && length(r.circuit) == length(c) &&
           all(getoperation(r.circuit[k]) === getoperation(c[k]) &&
               getqubits(r.circuit[k]) == map(q -> f[q], getqubits(c[k])) for k in 1:length(c))
end

@testset "exact embedding" begin
    M = MimiqCircuitsBase
    rng = MersenneTwister(12)
    for target in (line_target(5), ring_target(6), grid_target(3, 3)), _ in 1:3
        c = _native(target, randperm(rng, target.nsites))
        @test !isnothing(M._nonlocal(c, target))
        r = map_circuit(c, target; seed=1)
        @test _isembedded(c, target, r)
        @test _contract(c, r)
        @test r.trials == 10
    end

    # Spare sites.
    c = _native(grid_target(3, 3), randperm(rng, 9))
    @test _isembedded(c, grid_target(5, 5), map_circuit(c, grid_target(5, 5); seed=1))

    # Qubits 2 and 4 take sites 1 and 2, the idle ones the lowest free sites.
    c = push!(Circuit(), GateCX(), 2, 4)
    r = map_circuit(c, line_target(5); seed=1)
    @test r.initial_layout == [3, 1, 4, 2]
    @test _isembedded(c, line_target(5), r)

    # A triangle with a tail.
    target = MappingTarget(4, [(1, 2), (2, 3), (1, 3), (3, 4)]; max_arity=3)
    c = push!(Circuit(), GateCCX(), 2, 3, 4)
    r = map_circuit(c, target; seed=1)
    @test r.initial_layout == [4, 1, 2, 3]
    @test _isembedded(c, target, r)
    @test _contract(c, r)

    # The embedding stays in the largest part of a disconnected target.
    target = MappingTarget(6, [(1, 2), (3, 4), (4, 5), (5, 6)])
    c = push!(Circuit(), GateCX(), 1, 3)
    r = map_circuit(c, target; seed=1)
    @test r.initial_layout == [3, 5, 4]
    @test _isembedded(c, target, r)

    # A supplied layout and a single pass skip the search.
    c = push!(Circuit(), GateCX(), 1, 3)
    @test M._embed(c, line_target(3), 10) == [1, 3, 2]
    @test length(map_circuit(c, line_target(3); initial_layout=[1, 2, 3], seed=1).inserted_swaps) == 1
    @test length(_forced(c, line_target(3)).inserted_swaps) == 1
end

@testset "embedding a chain through a full grid" begin
    M = MimiqCircuitsBase
    rng = MersenneTwister(3)
    target = grid_target(10, 10)
    for perm in (1:100, randperm(rng, 100))
        c = _cxs((perm[k], perm[k+1]) for k in 1:99)
        layout = M._embed(c, target, M._EMBED_BUDGET)
        @test !isnothing(layout)
        @test all(k -> layout[perm[k+1]] in target._neighbours[layout[perm[k]]], 1:99)
    end
end

@testset "no exact embedding" begin
    M = MimiqCircuitsBase
    cases = [
        # A qubit with five partners, on a grid of degree at most four.
        (_cxs((1, k) for k in 2:6), grid_target(3, 3)),
        # Four interactions on a line with three edges.
        (_cxs([(1, 2), (2, 3), (3, 4), (4, 1)]), line_target(4)),
        # A triangle passes both filters, but a grid has none.
        (_cxs([(1, 2), (2, 3), (1, 3)]), grid_target(2, 3)),
    ]
    for (c, target) in cases
        @test isnothing(M._embed(c, target, M._EMBED_BUDGET))
        r = map_circuit(c, target; seed=1)
        @test !isempty(r.inserted_swaps)
        @test isnothing(check_mapped(r.circuit, target))
        @test _contract(c, r)
    end
end

@testset "embedding budget" begin
    M = MimiqCircuitsBase
    # The cycle 1-3-2-4 on a 2×3 grid: qubit 2 first goes to site 3, from
    # where qubit 4 cannot close the cycle, then to site 5. Five assignments.
    c = _cxs([(1, 3), (3, 2), (2, 4), (4, 1)])
    target = grid_target(2, 3)
    @test isnothing(M._embed(c, target, 4))
    @test M._embed(c, target, 5) == [1, 5, 2, 4]
    @test M._embed(c, target, M._EMBED_BUDGET) == [1, 5, 2, 4]
end
