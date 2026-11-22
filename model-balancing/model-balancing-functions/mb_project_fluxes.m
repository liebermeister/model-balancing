function [V, Vstd] = mb_project_fluxes(V,Vstd,network,flag_project_fluxes,project_pars)

% [V, Vstd] = mb_project_fluxes(V,Vstd,network,flag_project_fluxes,project_pars)
%
% V, Vstd: Flux mean and std (matrices)
% flag_project_fluxes: 'all', 'missing', 'none'
% project_pars: (optional) options for project_fluxes, e.g. keq, c_data, c_min, c_max (driving forces); c_data and
%               dmu may be matrices (one column per state)
%
% The fluxes in each state are projected to stationary fluxes by mnt project_fluxes (method 'euclidean':
% weighted least squares with the flux signs given by the mean signs over all states), with its default
% options. Changed 2026-11-22: the procedure (weak prior for unknown fluxes, stds for known fluxes without
% std) is defined in project_fluxes only (options prior_for_unknown_fluxes, complete_missing_std), so that
% all Matlab code projects fluxes in the same way. Vstd of known fluxes is returned as given.

eval(default('flag_project_fluxes','''all''','project_pars','struct'));

if isempty(Vstd),
  Vstd = nan * V;
end

switch flag_project_fluxes,
  case {'all','missing'},
    display(sprintf('Replacing %s fluxes by projections',flag_project_fluxes));
    %% Complete flux data by using projection (MOVE THIS ELSEWHERE???)
    [nr,ns]  = size(V);
    my_V     = V;
    my_V_std = Vstd;
    v_sign   = sign(mean(sign(my_V),2)+0.1);
    for it = 1:ns,
      pars_it = project_pars;
      for fn = {'c_data','c_min','c_max','dmu'}
        if isfield(pars_it, fn{1}) && size(pars_it.(fn{1}),2) > 1, pars_it.(fn{1}) = pars_it.(fn{1})(:,it); end
      end
      [my_V_proj(:,it), ~, my_V_proj_std(:,it)] = project_fluxes(network.N, find(network.external), my_V(:,it), my_V_std(:,it),v_sign,pars_it);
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
