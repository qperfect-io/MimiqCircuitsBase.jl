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


# Layout: choose where the logical qubits start, by SABRE layout trials (Li,
# Ding and Xie; Zou et al.), and keep the best routing pass.

# Forward-backward rounds of a layout trial before its recorded pass.
const _ROUNDS = 5

# The site of `comp` with the smallest sum of distances to the others, the
# lowest on ties.
_centre(dist::Matrix{Int32}, comp::Vector{Int}) =
    comp[argmin([sum(t -> Int(dist[s, t]), comp) for s in comp])]

# Qubits weighted by the operations they share, the heaviest on the centre,
# then each the most connected to those placed, on the free site closest to
# them (Baker et al.).
function _greedylayout(ops::_Ops, n::Int, dist::Matrix{Int32}, comp::Vector{Int}, centre::Int)
    w = zeros(Int, n, n)
    for (qubits, adjacent) in zip(ops.qubits, ops.adjacent)
        adjacent || continue
        for k in 1:length(qubits), l in k+1:length(qubits)
            w[qubits[k], qubits[l]] += 1
            w[qubits[l], qubits[k]] += 1
        end
    end
    partners = [findall(!iszero, view(w, :, x)) for x in 1:n]
    layout = zeros(Int, n)
    used = falses(size(dist, 1))
    # Weight each unplaced qubit shares with the placed ones.
    tied = zeros(Int, n)
    function place(a, s)
        layout[a] = s
        used[s] = true
        foreach(b -> tied[b] += w[b, a], partners[a])
    end
    place(argmax(vec(sum(w; dims=2))), centre)
    for _ in 2:n
        a, weight = 0, -1
        for x in 1:n
            layout[x] == 0 && tied[x] > weight && ((a, weight) = (x, tied[x]))
        end
        placed = filter(b -> layout[b] != 0, partners[a])
        best = nothing
        for s in comp
            used[s] && continue
            key = (sum(b -> w[a, b] * Int(dist[s, layout[b]]), placed; init=0), Int(dist[s, centre]), s)
            (isnothing(best) || key < best) && (best = key)
        end
        place(a, best[3])
    end
    return layout
end

# The `n` sites closest to the centre, in an order drawn from `rng`.
function _randomlayout(rng::_SplitMix64, n::Int, dist::Matrix{Int32}, comp::Vector{Int}, centre::Int)
    sites = sort(comp; by=s -> (dist[centre, s], s))[1:n]
    return _shuffle!(rng, sites)
end

# Route `forward` with `trials` seeded passes and return the starting layout and
# the result of the best one, by inserted SWAPs, then two-qubit depth, then
# order.
#
# With `comp`, the component to place the qubits in, layout trials run first:
# from a seed layout (`layout` for the first, greedy for the second, random
# for the rest), `_ROUNDS` times a forward pass and a pass over the reversed
# circuit, then a last forward pass, which is the trial's result. The routing
# trials then start from the layout that last pass of the best trial started
# from. Without `comp`, only the routing trials run, from `layout`.
function _trials(target::MappingTarget, dist::Matrix{Int32}, forward::_Ops,
                 comp, layout::Vector{Int}, trials::Int, seed::Integer, stall::Int)
    best = nothing
    bestkey = (0, 0)
    function consider(pass, start)
        key = (length(pass[2]), _depth(pass[1], target.nsites))
        if isnothing(best) || key < bestkey
            best, bestkey = (start, pass), key
        end
    end

    if !isnothing(comp)
        reversed = _Ops(reverse(forward.insts))
        n = length(layout)
        centre = _centre(dist, comp)
        for t in 0:trials-1
            rng = _stream(seed, t)
            start = t == 0 ? layout :
                    t == 1 ? _greedylayout(forward, n, dist, comp, centre) :
                    _randomlayout(rng, n, dist, comp, centre)
            for _ in 1:_ROUNDS
                start = _route(target, dist, forward, start, rng, stall; record=false)[3]
                start = _route(target, dist, reversed, start, rng, stall; record=false)[3]
            end
            consider(_route(target, dist, forward, start, rng, stall), start)
        end
        layout = best[1]
    end
    for t in 0:trials-1
        consider(_route(target, dist, forward, layout, _stream(seed, trials + t), stall), layout)
    end
    return best
end
