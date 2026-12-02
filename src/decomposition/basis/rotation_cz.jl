#
# Copyright © 2023-2025 QPerfect. All Rights Reserved.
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

"""
    RXRZCZBasis(; borrow=false, max_ancillas=0, allow_measurement=false)

Decomposition basis targeting the gate set `GateRX`, `GateRZ` and `GateCZ`.

Rotations keep any angle, including symbolic ones. `GateID` is kept, so a
circuit padded with it keeps its width. Non-gate operations that are terminal
in [`CanonicalBasis`](@ref) (measurements, resets, barriers, noise,
annotations, classical operations, ...) are terminal here too. An
`IfStatement` is terminal when its body is; otherwise its body is decomposed
into this basis and stays conditional.

Every other operation is first rewritten by [`CanonicalRewrite`](@ref) into
`GateU` and `GateCX`. Then:

- `GateU(θ, ϕ, λ)` becomes `RZ(λ - π/2) · RX(θ) · RZ(ϕ + π/2)` (circuit
  order), or a single `RZ(ϕ + λ)` when `θ = 0`;
- `GateCX` becomes `CZ` with the target conjugated by `RZ(π/2) · RX(π/2)`;
- `MeasureReset` becomes `Measure` followed by `Reset`, which leaves the same
  state and bit as the canonical measurement and conditional `X`.

Global phases are dropped. Adjacent rotations are not merged; run
[`merge_rotations`](@ref) on the result for that.

# Keyword Arguments

- `borrow::Bool = false`: let decompositions borrow qubits of the circuit
  that the operation does not act on. A borrowed qubit can be in any state;
  the decomposition leaves it as it found it.
- `max_ancillas::Integer = 0`: let decompositions add up to this many clean
  ancillas, numbered after the qubits of the circuit and marked with
  [`AncillaAlloc`](@ref) and [`AncillaFree`](@ref). Ancillas freed by one
  operation are reused by the next.
- `allow_measurement::Bool = false`: with `max_ancillas`, let decompositions
  undo steps by measuring an ancilla into one extra bit, numbered after the
  bits of the circuit. A circuit without bits is refused with an
  `ArgumentError`.

The ancilla options only change how multi-controlled X gates are
decomposed, as in [`CanonicalBasis`](@ref). Circuits whose width is unknown,
such as a lone operation, get no ancillas.

# Examples

```julia
decompose(circuit; basis=RXRZCZBasis())

# Fewer CZ gates for multi-controlled X, with up to 2 clean ancillas
decompose(circuit; basis=RXRZCZBasis(max_ancillas=2))
```

See also [`RXRYCZBasis`](@ref), [`CanonicalBasis`](@ref), [`DecompositionBasis`](@ref).
"""
struct RXRZCZBasis <: DecompositionBasis
    ancillas::_AncillaOptions
end

RXRZCZBasis(; borrow::Bool=false, max_ancillas::Integer=0, allow_measurement::Bool=false) =
    RXRZCZBasis(_AncillaOptions(borrow, max_ancillas, allow_measurement))

"""
    RXRYCZBasis(; borrow=false, max_ancillas=0, allow_measurement=false)

Decomposition basis targeting the gate set `GateRX`, `GateRY` and `GateCZ`.

Rotations keep any angle, including symbolic ones. `GateID` is kept, so a
circuit padded with it keeps its width. Non-gate operations that are terminal
in [`CanonicalBasis`](@ref) (measurements, resets, barriers, noise,
annotations, classical operations, ...) are terminal here too. An
`IfStatement` is terminal when its body is; otherwise its body is decomposed
into this basis and stays conditional.

Every other operation is first rewritten by [`CanonicalRewrite`](@ref) into
`GateU` and `GateCX`. Then:

- `GateU(θ, ϕ, λ)` becomes `RY(π/2) · RX(λ) · RY(θ) · RX(ϕ) · RY(-π/2)`
  (circuit order), omitting rotations by zero;
- `GateCX` becomes `CZ` with the target conjugated by `RY(-π/2)`;
- `MeasureReset` becomes `Measure` followed by `Reset`, which leaves the same
  state and bit as the canonical measurement and conditional `X`.

Global phases are dropped. Adjacent rotations are not merged; run
[`merge_rotations`](@ref) on the result for that.

# Keyword Arguments

- `borrow::Bool = false`: let decompositions borrow qubits of the circuit
  that the operation does not act on. A borrowed qubit can be in any state;
  the decomposition leaves it as it found it.
- `max_ancillas::Integer = 0`: let decompositions add up to this many clean
  ancillas, numbered after the qubits of the circuit and marked with
  [`AncillaAlloc`](@ref) and [`AncillaFree`](@ref). Ancillas freed by one
  operation are reused by the next.
- `allow_measurement::Bool = false`: with `max_ancillas`, let decompositions
  undo steps by measuring an ancilla into one extra bit, numbered after the
  bits of the circuit. A circuit without bits is refused with an
  `ArgumentError`.

The ancilla options only change how multi-controlled X gates are
decomposed, as in [`CanonicalBasis`](@ref). Circuits whose width is unknown,
such as a lone operation, get no ancillas.

# Examples

```julia
decompose(circuit; basis=RXRYCZBasis())

# Fewer CZ gates for multi-controlled X, with up to 2 clean ancillas
decompose(circuit; basis=RXRYCZBasis(max_ancillas=2))
```

See also [`RXRZCZBasis`](@ref), [`CanonicalBasis`](@ref), [`DecompositionBasis`](@ref).
"""
struct RXRYCZBasis <: DecompositionBasis
    ancillas::_AncillaOptions
end

RXRYCZBasis(; borrow::Bool=false, max_ancillas::Integer=0, allow_measurement::Bool=false) =
    RXRYCZBasis(_AncillaOptions(borrow, max_ancillas, allow_measurement))

const _RotationCZBasis = Union{RXRZCZBasis,RXRYCZBasis}

_ancillaoptions(basis::_RotationCZBasis) = basis.ancillas

# --- terminal operations ---

# Non-gate terminals follow CanonicalBasis; its two gates are not ours.
isterminal(::_RotationCZBasis, op::Operation) = !(op isa Union{GateU,GateCX}) && isterminal(CanonicalBasis(), op)

# GateID keeps its qubit, so a circuit padded with it keeps its width.
isterminal(::_RotationCZBasis, ::Union{GateRX,GateCZ,GateID}) = true
isterminal(::RXRZCZBasis, ::GateRZ) = true
isterminal(::RXRYCZBasis, ::GateRY) = true

# CanonicalBasis checks the body against itself, so these must recurse here.
isterminal(basis::_RotationCZBasis, op::IfStatement) = isterminal(basis, getoperation(op))
isterminal(basis::_RotationCZBasis, op::WhileStatement) = isterminal(basis, getoperation(op))

# --- decomposition ---

# Only Control and IfStatement rules use the context, which carries the
# borrowed qubits, the clean ancillas and the measurement bit.

function decompose!(builder, basis::_RotationCZBasis, op::IfStatement, qtargets, ctargets, ztargets, ctx::DecompositionContext=_NO_CONTEXT)
    return _decompose_ifstatement!(builder, basis, op, qtargets, ctargets, ztargets, ctx)
end

function decompose!(builder, basis::_RotationCZBasis, op::Control, qtargets, ctargets, ztargets, ctx::DecompositionContext)
    # GateCX is a Control that CanonicalRewrite refuses; it takes the plain path.
    if matches(CanonicalRewrite(), op)
        return decompose_step!(builder, CanonicalRewrite(), op, qtargets, ctargets, ztargets, ctx)
    end
    return decompose!(builder, basis, op, qtargets, ctargets, ztargets)
end

function decompose!(builder, basis::_RotationCZBasis, op::Operation, qtargets, ctargets, ztargets)
    if op isa GateU
        return _decompose_u!(builder, basis, getparam(op, :θ), getparam(op, :ϕ), getparam(op, :λ), qtargets[1])
    end

    if op isa GateCX
        return _decompose_cx!(builder, basis, qtargets...)
    end

    # The canonical conditional X would cost several conditional rotations.
    if op isa MeasureReset
        push!(builder, Measure(), qtargets[1], ctargets[1])
        push!(builder, Reset(), qtargets[1])
        return builder
    end

    # CanonicalRewrite never returns GateU or GateCX unchanged, so this ends.
    if matches(CanonicalRewrite(), op)
        return decompose_step!(builder, CanonicalRewrite(), op, qtargets, ctargets, ztargets)
    end

    throw(DecompositionError("Operation $(opname(op)) cannot be decomposed into $(nameof(typeof(basis)))."))
end

# GateU(θ, ϕ, λ) = RZ(ϕ)·RY(θ)·RZ(λ) up to a global phase, which is dropped.

# Angles mix floats with the exact `_π_2`, so a float `π/2 - _π_2` is a
# constant expression that `iszero` does not recognise as zero. Evaluate
# constants numerically; anything with free variables is never zero.
_iszeroangle(x) = !issymbolic(x) && iszero(unwrapvalue(x))

function _decompose_u!(builder, ::RXRZCZBasis, θ, ϕ, λ, q)
    if _iszeroangle(θ)
        !_iszeroangle(ϕ + λ) && push!(builder, GateRZ(ϕ + λ), q)
        return builder
    end
    # RY(θ) = RZ(π/2)·RX(θ)·RZ(-π/2)
    !_iszeroangle(λ - _π_2) && push!(builder, GateRZ(λ - _π_2), q)
    push!(builder, GateRX(θ), q)
    !_iszeroangle(ϕ + _π_2) && push!(builder, GateRZ(ϕ + _π_2), q)
    return builder
end

# shortcut: 5 rotations per GateU where an XYX Euler form needs 3; the
# XYX angles are nonlinear in (θ, ϕ, λ), so upgrade with a numeric-only path
# if gate count matters.
function _decompose_u!(builder, ::RXRYCZBasis, θ, ϕ, λ, q)
    _iszeroangle(θ) && _iszeroangle(ϕ + λ) && return builder
    # RZ(α) = RY(-π/2)·RX(α)·RY(π/2)
    push!(builder, GateRY(_π_2), q)
    !_iszeroangle(λ) && push!(builder, GateRX(λ), q)
    !_iszeroangle(θ) && push!(builder, GateRY(θ), q)
    !_iszeroangle(ϕ) && push!(builder, GateRX(ϕ), q)
    push!(builder, GateRY(_mπ_2), q)
    return builder
end

# CX = (I⊗V)·CZ·(I⊗V†) for any V with V·Z·V† = X.

function _decompose_cx!(builder, ::RXRZCZBasis, c, t)
    # V = RZ(-π/2)·RX(-π/2); written with RY(π/2) instead, the extra RZs
    # would only commute through CZ and cancel.
    push!(builder, GateRZ(_π_2), t)
    push!(builder, GateRX(_π_2), t)
    push!(builder, GateCZ(), c, t)
    push!(builder, GateRX(_mπ_2), t)
    push!(builder, GateRZ(_mπ_2), t)
    return builder
end

function _decompose_cx!(builder, ::RXRYCZBasis, c, t)
    # V = RY(π/2)
    push!(builder, GateRY(_mπ_2), t)
    push!(builder, GateCZ(), c, t)
    push!(builder, GateRY(_π_2), t)
    return builder
end
