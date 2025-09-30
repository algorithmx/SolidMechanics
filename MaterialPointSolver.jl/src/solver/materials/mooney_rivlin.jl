include("abstract_material.jl")

struct MooneyRivlin <: AbstractMaterial
    C1::Float64
    C2::Float64
    K::Float64  # Bulk modulus for near-incompressibility
end

function stress_update(mat::MooneyRivlin, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    dF = dstrain * state.F
    state.F += dF
    C = state.F' * state.F
    I1 = tr(C)
    I2 = 0.5 * (I1^2 - tr(C^2))
    J = det(state.F)
    b = state.F * state.F'
    p = mat.K * log(J)  # Volumetric
    τ = 2 * mat.C1 * b + 2 * mat.C2 * (I1 * b - b^2) - p * one(Tensor{2,3})
    state.σ = τ / J
    return state.σ
end