include("abstract_material.jl")

struct NeoHookean <: AbstractMaterial
    λ::Float64
    μ::Float64
end

function stress_update(mat::NeoHookean, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    # For finite-strain: Update F from velocity gradient or dstrain approximation
    # Assume dF provided or derived; here approximate for small dt
    dF = dstrain * state.F  # Approximate
    state.F += dF
    C = state.F' * state.F
    I1 = tr(C)
    J = det(state.F)
    b = state.F * state.F'
    τ = mat.μ * dev(b) + mat.λ * log(J) * one(Tensor{2,3})
    state.σ = τ / J  # Cauchy stress
    return state.σ
end