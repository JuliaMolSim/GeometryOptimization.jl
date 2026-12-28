module GeometryOptimizationOptimizationExt
using AtomsCalculators
using Optimization
using GeometryOptimization
import GeometryOptimization: GeoOptProblem, GeoOptConvergence
const GO = GeometryOptimization

function GeometryOptimization.solve_problem(
    prob::GeoOptProblem, solver, cvg::GeoOptConvergence;
    callback, maxiters, maxtime, kwargs...)

    ps = AtomsCalculators.get_parameters(prob.calculator)
    function inner_callback(optim_state, ::Any, geoopt_state)
        geoopt_state.n_iter = optim_state.iter
        GO.commit_evaluation!(prob, ps, optim_state.u)
        geoopt_state.converged = GO.is_converged(cvg, geoopt_state)

        # Callback and possible abortion
        halt = callback(optim_state, geoopt_state)
        halt && return true

        geoopt_state.converged
    end

    optimres = solve(Optimization.OptimizationProblem(prob), solver;
                     maxiters, maxtime, callback=inner_callback, kwargs...)
    (; minimizer=optimres.u, minimum=optimres.objective, optimres)
end


function Optimization.OptimizationProblem(prob::GeoOptProblem; kwargs...)
    f = function(x::AbstractVector{<:Real}, ps)
        GO.eval_objective_gradient!(nothing, prob, ps, x), prob.geoopt_state
    end
    g! = function(G::AbstractVector{<:Real}, x::AbstractVector{<:Real}, ps)
        GO.eval_objective_gradient!(G, prob, ps, x), prob.geoopt_state
        G
    end
    f_opt = OptimizationFunction(f; grad=g!)

    # Note: Some optimisers modify Dofs x0 in-place, so x0 needs to be mutable type.
    x0 = GO.get_dofs(prob.system, prob.dofmgr)
    OptimizationProblem(f_opt, x0, AtomsCalculators.get_parameters(prob.calculator);
                        sense=Optimization.MinSense, kwargs...)
end
end
