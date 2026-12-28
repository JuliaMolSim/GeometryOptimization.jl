using Optim
using NLSolversBase: only_fg!

#
# Solvers with sane defaults
#

"""Use Optim's LBFGS implementation with some good defaults."""
struct OptimLBFGS end
function setup_solver(system, calculator, ::OptimLBFGS; maxstep, kwargs...)
    # TODO Maybe directly specialise the method on ::Optim.LBFGS and don't
    #      provide the GeometryOptimisation.OptimLBFGS() marker struct at all,
    #      similar for CG and SD ?
    linesearch = LineSearches.BackTracking(; order=2, maxstep=austrip(maxstep))
    Optim.LBFGS(; linesearch, alphaguess=LineSearches.InitialHagerZhang())
end

"""Use Optim's ConjugateGradient implementation with some good defaults."""
struct OptimCG end
function setup_solver(system, calculator, ::OptimCG; maxstep, kwargs...)
    linesearch = LineSearches.BackTracking(; order=2, maxstep=austrip(maxstep))
    Optim.ConjugateGradient(; linesearch)
end

"""Use Optim's GradientDescent (Steepest Descent) implementation with some good defaults."""
struct OptimSD end
function setup_solver(system, calculator, ::OptimSD; maxstep, kwargs...)
    linesearch = LineSearches.BackTracking(; order=2, maxstep=austrip(maxstep))
    Optim.GradientDescent(; linesearch)
end

#
# Solve problem
#
function solve_problem(prob::GeoOptProblem, solver::Optim.AbstractOptimizer, cvg::GeoOptConvergence;
                       callback, maxiters, maxtime, kwargs...)
    ps = AC.get_parameters(prob.calculator)
    fg! = function(F, G, x)
        objective = eval_objective_gradient!(G, prob, ps, x)
        if isnothing(F)
            return nothing
        else
            return objective
        end
    end

    geoopt_state = prob.geoopt_state
    n_iter = -1  # Optim's state has no solver-independent iteration counter
    inner_callback = function(optim_state)
        n_iter += 1
        geoopt_state.n_iter = n_iter
        if isnothing(geoopt_state.last_evaluation)
            # Find out if we already added the current state (if optim cannot
            # make progress it keeps printing iterations, but does not run further
            # function evaluations ... in this case we have no new forces and virials).
            # Also it sometimes does an extra call to the callback even though
            # convergence has already been flagged.
            tol = 10eps(typeof(optim_state.f_x))
            is_match = abs(austrip(geoopt_state.history_energy[end]) - optim_state.f_x) < tol
            if !geoopt_state.converged && !is_match
                @warn "Discarding optimisation step of iteration $(n_iter)"
            end
        else
            commit_evaluation!(prob, ps, optim_state.x)
            geoopt_state.converged = is_converged(cvg, geoopt_state)
        end

        # Callback and possible abortion
        halt = callback(optim_state, geoopt_state)
        halt && return true

        geoopt_state.converged
    end

    x0 = get_dofs(prob.system, prob.dofmgr)
    T = eltype(x0)

    options = Optim.Options(;
        allow_f_increases=true,
        successive_f_tol=2,
        callback=inner_callback,
        x_abstol=NaN, f_abstol=NaN, g_tol=10eps(T),
        x_reltol=NaN, f_reltol=NaN,
        iterations=maxiters,
        time_limit=maxtime,
        kwargs...
    )
    optimres = Optim.optimize(only_fg!(fg!), x0, solver, options)

    (; minimizer=Optim.minimizer(optimres), minimum=Optim.minimum(optimres), optimres)
end

function solve_problem(prob, solver::Optim.ZerothOrderOptimizer, cvg;
                       callback, maxiters, maxtime, kwargs...)
    # TODO: Supporting this needs more fiddeling with the callbacks and convergence checks
    #       and it's generally not very useful as forces / stresses are usually available
    throw(ArgumentError("Zeroth-order optimizers are currently not supported."))
end
