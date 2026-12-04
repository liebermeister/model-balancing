function [init, info] = mb_separate_states_init(network, q_info, bounds, data, prior, mb_options)

% [init, info] = mb_separate_states_init(network, q_info, bounds, data, prior, mb_options)
%
% Initial point for model balancing from separate model balancing runs, one for each metabolic state
% (option mb_options.initial_values_variant = 'separate_states'; called in model_balancing)
%
% 1. For each metabolic state s, model balancing is run with the data of this state only (fluxes,
%    metabolite and enzyme data; the kinetic data and the prior are the same in all runs).
%    The initial point of these runs is set by mb_options.separate_states_initial_values_variant
%    (default 'preposterior_mode').
% 2. The results are combined:
%      q (independent log kinetic constants): average over the runs, i.e. geometric mean of the
%        kinetic constants. Since all dependent constants (e.g. kcat values from the Haldane relationship,
%        equilibrium constants obeying the Wegscheider conditions) are linear functions of q,
%        they are geometric means as well, and the combined constants are consistent.
%        mb_options.separate_states_combination = 'mean' (default): plain average;
%        'precision': average weighted with the curvature of the log posterior with respect to q
%        (diagonal of the Hessian, computed from the analytic gradient by finite differences);
%        states whose data determine a constant well get a larger weight.
%      X (log metabolite concentrations): the result of each run for its own state.
% The combined point can violate constraints (e.g., an averaged equilibrium constant may not allow the
% flux direction of one of the states); in this case mb_estimation projects it onto the feasible region.
%
% Output
%   init   struct with fields q, X (initial point for mb_estimation)
%   info   struct with fields
%            .time      calculation time of each run (vector)
%            .q         results for q of the separate runs (matrix: one column per state)
%            .X         results for X of the separate runs (matrix: one column per state)
%            .weights   weights used for combining q (matrix, same size as .q)

eval(default('mb_options','struct'));
if ~isfield(mb_options,'separate_states_initial_values_variant'),
  mb_options.separate_states_initial_values_variant = 'preposterior_mode';
end
if ~isfield(mb_options,'separate_states_combination'),
  mb_options.separate_states_combination = 'mean';
end

ns = size(data.V.mean, 2);
pp = mb_make_pp(network);

my_mb_options                        = mb_options;
my_mb_options.ns                     = 1;
my_mb_options.initial_values_variant = mb_options.separate_states_initial_values_variant;
my_mb_options.init                   = [];
my_mb_options.show_graphics          = 0;
my_mb_options.verbose                = 0;
my_mb_options.display                = 0;
my_mb_options.save_results           = 0;
my_mb_options.optim_display          = 'off';

nq = length(prior.q.mean);
info.q       = nan(nq, ns);
info.X       = nan(size(data.X.mean));
info.weights = ones(nq, ns);
info.time    = nan(1, ns);

for it = 1:ns,
  my_data  = select_state(data,  it, ns);
  my_prior = select_state(prior, it, ns);
  my_preposterior = mb_prepare_posterior(my_prior, my_data, my_mb_options, q_info);
  my_V = my_data.V.mean;
  tic_run = tic;
  evalc('my_optimal = mb_estimation(network, q_info, bounds, my_data, my_prior, my_preposterior, pp, my_V, my_mb_options);');
  info.q(:,it)   = my_optimal.q;
  info.X(:,it)   = my_optimal.X;
  if strcmp(mb_options.separate_states_combination, 'precision'),
    info.weights(:,it) = q_curvature(my_optimal.q, my_optimal.X, pp, my_preposterior, my_V, my_mb_options, q_info);
  end
  info.time(it)  = toc(tic_run);
end

switch mb_options.separate_states_combination,
  case 'mean',
    init.q = mean(info.q, 2);
  case 'precision',
    init.q = sum(info.weights .* info.q, 2) ./ sum(info.weights, 2);
  otherwise,
    error('Unknown option separate_states_combination: %s', mb_options.separate_states_combination);
end
init.X = info.X;


% --------------------------------------------------------------------------------

function s = select_state(s, it, ns)

% In the fields X, V, lnE (and E, C) with subfields mean and std, keep only the column of state it

for fn = {'X','V','lnE','E','C'},
  if isfield(s, fn{1}) && isstruct(s.(fn{1})),
    for sub = {'mean','std'},
      if isfield(s.(fn{1}), sub{1}) && size(s.(fn{1}).(sub{1}), 2) == ns,
        s.(fn{1}).(sub{1}) = s.(fn{1}).(sub{1})(:, it);
      end
    end
  end
end


% --------------------------------------------------------------------------------

function w = q_curvature(q, X, pp, preposterior, V, mb_options, q_info)

% Diagonal of the Hessian of the negative log posterior with respect to q (at fixed X),
% by central finite differences of the analytic gradient; clipped to positive values

nm = size(X, 1);
y  = mb_qX_to_y(q, X, nm, 1);
iq = nm + (1:length(q));
h  = 1e-4;
w  = nan(length(q), 1);
for k = 1:length(q),
  yp = y; yp(iq(k)) = yp(iq(k)) + h;
  ym = y; ym(iq(k)) = ym(iq(k)) - h;
  [~, gp] = mb_objective(yp, pp, preposterior, V, mb_options, q_info, 0);
  [~, gm] = mb_objective(ym, pp, preposterior, V, mb_options, q_info, 0);
  w(k) = (gp(iq(k)) - gm(iq(k))) / (2*h);
end
w(~isfinite(w) | w <= 0) = min(w(isfinite(w) & w > 0));
if isempty(w) || any(~isfinite(w)), w = ones(length(q),1); end
