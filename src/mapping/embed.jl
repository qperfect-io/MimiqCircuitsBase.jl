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

# Exact embedding: a layout under which every operation is already local, found
# by a bounded backtracking search in the style of VF2 (Cordella et al.).

# Assignments the search may make before it gives up. The same for every
# circuit, so that the result does not depend on the machine.
const _EMBED_BUDGET = 100_000

# A layout of the `n` qubits on sites of `comp` that puts the qubits of every
# operation of `ops` on sites that interact pairwise, or `nothing` if there is
# none or the search makes `budget` assignments without finding one.
function _embed(ops::_Ops, n::Int, target::MappingTarget, comp::Vector{Int}, budget::Integer)
    partners = [Int[] for _ in 1:n]
    for (qubits, adjacent) in zip(ops.qubits, ops.adjacent)
        adjacent || continue
        for a in qubits, b in qubits
            a == b || push!(partners[a], b)
        end
    end
    foreach(p -> unique!(sort!(p)), partners)
    degG = length.(partners)
    V = findall(>(0), degG)
    m = length(V)

    degH = zeros(Int, target.nsites)
    for s in comp
        degH[s] = length(target._neighbours[s])
    end
    # Necessary conditions, cheap enough to spare most failing circuits the
    # search: no more interactions than edges (each counted twice), and the
    # degrees of the component, sorted, at least those of the qubits.
    sum(degG) > sum(degH) && return nothing
    for (g, h) in zip(sort(degG[V]; rev=true), sort(degH[comp]; rev=true))
        g > h && return nothing
    end

    # The order starts at a qubit of smallest degree, the end of a chain rather
    # than its middle, so that a chain is laid out from one end. Each next
    # qubit is the one most tied to those already ordered, so that its
    # candidates are constrained as early as possible.
    order = Int[]
    rank = zeros(Int, n)
    tied = zeros(Int, n)
    for i in 1:m
        q = 0
        for x in V
            rank[x] == 0 || continue
            (q == 0 || (i == 1 ? degG[x] < degG[q] :
                        (tied[x], degG[x]) > (tied[q], degG[q]))) && (q = x)
        end
        push!(order, q)
        rank[q] = i
        foreach(u -> tied[u] += 1, partners[q])
    end
    before = [filter(u -> rank[u] < rank[q], partners[q]) for q in 1:n]
    # The earliest ordered partner, whose site the candidates must neighbour.
    anchor = [isempty(b) ? 0 : b[findmin(rank[b])[2]] for b in before]

    layout = zeros(Int, n)
    used = falses(target.nsites)
    candidates(q) = anchor[q] == 0 ? comp : target._neighbours[layout[anchor[q]]]
    # The next candidate to try at each depth, as an index into its candidates.
    next = ones(Int, m + 1)
    assignments = 0
    i = 1
    while 1 <= i <= m
        q = order[i]
        cands = candidates(q)
        k = next[i]
        while k <= length(cands)
            s = cands[k]
            !used[s] && degH[s] >= degG[q] &&
                all(u -> insorted(layout[u], target._neighbours[s]), before[q]) && break
            k += 1
        end
        if k <= length(cands)
            assignments == budget && return nothing
            assignments += 1
            layout[q] = cands[k]
            used[cands[k]] = true
            next[i] = k + 1
            i += 1
            next[i] = 1
        else
            i -= 1
            if i >= 1
                used[layout[order[i]]] = false
                layout[order[i]] = 0
            end
        end
    end
    i == 0 && return nothing

    free = Iterators.Stateful(s for s in comp if !used[s])
    for q in 1:n
        degG[q] == 0 && (layout[q] = popfirst!(free))
    end
    return layout
end

# The same for a circuit, on the largest component of `target`. For tests: it
# skips the checks of `map_circuit` and assumes they pass.
_embed(c::Circuit, target::MappingTarget, budget::Integer) =
    _embed(_Ops(collect(Instruction, c)), numqubits(c), target,
           _largestcomponent(_distances(target)), budget)
