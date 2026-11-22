function [V, Vstd] = mb_project_fluxes(V,Vstd,network,flag_project_fluxes)

% [V, Vstd] = mb_project_fluxes(V,Vstd,network,flag_project_fluxes)
%
% V, Vstd: Flux mean and std (matrices)
% flag_project_fluxes: 'all', 'missing', 'none'
%
% The fluxes in each state are projected to stationary fluxes by project_fluxes (method 'euclidean':
% weighted least squares with the flux signs given by the mean signs over all states).
% Changed 2026-11-22: unknown fluxes get a weak prior (normal, mean 0, std 100 times the mean std of the
% known fluxes; option prior_for_unknown_fluxes of project_fluxes). Without it, unknown fluxes were
% unpenalized and unbounded, so the projection was not unique (the result depended on the solver)
% or failed (quadprog exitflag -3, unbounded problem). Known fluxes without a std get the std
% 0.2 * |v| (zero fluxes: 0.01 * max |v|), as when no stds are given at all.

eval(default('flag_project_fluxes','''all'''));

if isempty(Vstd),
  Vstd = nan * V;
end
ind_no_std = find(isfinite(V) & ~(isfinite(Vstd) & Vstd > 0));
Vstd(ind_no_std) = 0.2 * abs(V(ind_no_std));
Vstd(ind_no_std(Vstd(ind_no_std)==0)) = 0.01 * max(abs(V(isfinite(V))));

switch flag_project_fluxes,
  case {'all','missing'},
    display(sprintf('Replacing %s fluxes by projections',flag_project_fluxes));
    %% Complete flux data by using projection (MOVE THIS ELSEWHERE???)
    [nr,ns]  = size(V);
    my_V     = V;
    my_V_std = Vstd;
    v_sign   = sign(mean(sign(my_V),2)+0.1);
    for it = 1:ns,
      [my_V_proj(:,it), ~, my_V_proj_std(:,it)] = project_fluxes(network.N, find(network.external), my_V(:,it), my_V_std(:,it),v_sign,struct('prior_for_unknown_fluxes',1));
    end
end

switch flag_project_fluxes,
  case 'all',
    V = my_V_proj;
    Vstd  = my_V_proj_std;
  case 'missing',
    ind = find(~isfinite(V));
    V(ind) = my_V_proj(ind);
    Vstd(ind)  = my_V_proj_std(ind);
  end
end
