include("abstract_material.jl")

struct LinearElastic <: AbstractMaterial
    E::Float64
    ν::Float64
    λ::Float64
    μ::Float64
    function LinearElastic(E, ν)
        λ, μ = lame_parameters(E, ν)
        new(E, ν, λ, μ)
    end
end

function stress_update(mat::LinearElastic, state::MaterialState, dstrain::SymmetricTensor{2,3,Float64}, dt::Float64)
    dσ = mat.λ * trace(dstrain) * one(SymmetricTensor{2,3}) + 2 * mat.μ * dstrain
    state.σ += dσ
    # Update F if finite-strain, but for linear, assume small-strain
    return state.σ
end