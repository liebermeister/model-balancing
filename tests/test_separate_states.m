% Test: initial value variant 'separate_states' (mb_separate_states_init) gives a feasible start
% and the same optimum as the default start (preposterior mode); small model, artificial data with noise

setup_test_path;
models = [mb_resourcedir '/models/branch_point_model/'];
c_init = [1, 1, 0.1, 0.5]';

mb_options                        = mb_default_options(1);
mb_options.ns                     = 3;
mb_options.random_seed            = 2;
mb_options.prior_variant          = 'broad_prior';
mb_options.use_kinetic_data       = 'all';
mb_options.use_artificial_noise   = 1;
mb_options.use_kinetic_data_noise = 1;
mb_options.enzyme_score_alpha     = 0.5;
mb_options.show_graphics = 0; mb_options.save_results = 0; mb_options.save_graphics = 0;
mb_options.verbose = 0; mb_options.display = 0; mb_options.optim_display = 'off';

[~, network, bounds, prior, q_info, data, true_model] = evalc(['mb_model_artificial_data([models ''branch_point_model.tsv''], mb_options, c_init, ' ...
    '[models ''branch_point_model_Position.tsv''], [models ''branch_point_model_ConcentrationConstraint.tsv''])']);
filenames = mb_filenames('branch_point_model', 'test', 'test', tempdir, [models 'branch_point_model.tsv'], 1);

lp = [];
for variant = {{'preposterior_mode',''}, {'separate_states','mean'}, {'separate_states','precision'}}
  o = mb_options;
  o.initial_values_variant = variant{1}{1};
  if ~isempty(variant{1}{2}), o.separate_states_combination = variant{1}{2}; end
  [~, optimal, ~, ~, init, o2, V, ~, preposterior, pp] = evalc('model_balancing(filenames, o, network, q_info, prior, bounds, data, true_model)');
  [nm, ns] = size(optimal.X);
  assert(isequal(size(init.X), [nm, ns]));
  if strcmp(variant{1}{1}, 'separate_states')
    assert(isequal(size(o2.separate_states_info.q), [length(optimal.q), ns]));
  end
  lp(end+1) = mb_log_posterior(mb_qX_to_y(optimal.q, optimal.X, nm, ns), pp, preposterior, V, o2, q_info);
end
fprintf('log posterior at the optimum: %s\n', mat2str(lp, 6));
assert(max(lp) - min(lp) < 1e-2);
