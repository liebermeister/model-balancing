function prior = mb_make_prior(network,q_info,mb_options);

% prior = mb_make_prior(network, q_info, mb_options)
%
% Construct prior distributions for model variables in the model balancing problem
% (from the information in mb_options.quantities, see mb_default_options)
%
% Output variables
%   prior  struct with fields
%     .q            prior for independent log kinetic constants (fields .names, .mean, .std, .prec)
%     .qdep_pseudo  pseudo prior for dependent log kinetic constants (fields .names, .mean, .std, .prec)
%     .X            prior for log metabolite concentrations (fields .mean, .std)
%     .lnE          prior for log enzyme concentrations (fields .mean, .std)
%     .V            prior for fluxes (fields .mean, .std)

% the following distribution can be improved (using the results of kinetic parameter balancing) 
% the variables for KM, KA, KI are vectors containing the relevant components

[nr,nm,nx,KM_ind,KA_ind,KI_ind,nKM,nKA,nKI] = network_numbers(network);


% --------------------------------------------------------------
% Priors for model parameters

prior.q.names = q_info.q.names;

% prior values of Keq: converted, for each reaction, from the standard concentration of the prior
% (mb_options.quantities.Keq.standard_concentration) to 1 mM (used internally)
[keq_shift_all, keq_shift_ind] = mb_keq_standard_concentration_shift(network, q_info, mb_options);

nKeqind = length(q_info.q.index.Keq);
prior.q.mean = [mb_options.quantities.Keq.mean_ln * repmat(1,nKeqind,1) + keq_shift_ind; ...
                mb_options.quantities.KV.mean_ln  * repmat(1,nr,1); ...
                mb_options.quantities.KM.mean_ln  * repmat(1,nKM,1);  ...
                mb_options.quantities.KA.mean_ln  * repmat(1,nKA,1); ...
                mb_options.quantities.KI.mean_ln  * repmat(1,nKI,1)];

prior.q.std  = [mb_options.quantities.Keq.std_ln * repmat(1,nKeqind,1); ...
                mb_options.quantities.KV.std_ln  * repmat(1,nr,1); ...
                mb_options.quantities.KM.std_ln  * repmat(1,nKM,1); ...
                mb_options.quantities.KA.std_ln  * repmat(1,nKA,1); ...
                mb_options.quantities.KI.std_ln  * repmat(1,nKI,1)];

prior.q.prec = diag(1./prior.q.std.^2);

% --------------------------------------------------------------
% Pseudo values for dependent model parameters

prior.qdep_pseudo.names = q_info.qdep.names;

prior.qdep_pseudo.mean = [...
    mb_options.quantities.Keq.mean_ln   * repmat(1,nr,1) + keq_shift_all; ...
    mb_options.quantities.Kcatf.mean_ln * repmat(1,nr,1);  ...
    mb_options.quantities.Kcatr.mean_ln * repmat(1,nr,1)];

prior.qdep_pseudo.std  = [...
    mb_options.quantities.Keq.std_ln   * repmat(1,nr,1); ...
    mb_options.quantities.Kcatf.std_ln * repmat(1,nr,1); ...
    mb_options.quantities.Kcatr.std_ln * repmat(1,nr,1)];

prior.qdep_pseudo.prec = diag(1./prior.qdep_pseudo.std.^2);


% --------------------------------------------------------------
% Priors for metabolic variables

ns = mb_options.ns; 

prior.X.mean = log(mb_options.metabolic_prior_c_geom_mean * ones(nm, ns));
prior.lnE.mean = log(mb_options.metabolic_prior_e_geom_mean * ones(nr, ns));
prior.V.mean = zeros(nr, ns);

prior.X.std  = log(mb_options.metabolic_prior_c_geom_std) * ones(size(prior.X.mean));
prior.lnE.std = log(mb_options.metabolic_prior_e_geom_std) * ones(size(prior.lnE.mean));
prior.V.std  = 1 * ones(size(prior.V.mean)); % not used

% Non-enzymatic reactions (diffusion, spontaneous and pseudo reactions; network.reaction_is_non_enzymatic, read
% from the Boolean column !IsNonEnzymatic of the SBtab Reaction table, see network_non_enzymatic_reactions):
% their "enzyme level" is a formal variable (the rate is kcat * e times the efficiency factors), so the enzyme
% prior is made uninformative (std of ln e: 10, wider than the range allowed by the bounds of e); enzyme data of
% these reactions are ignored (mb_load_and_convert_model_and_data). Since 2026-12-01.
[~, is_non_enzymatic] = network_non_enzymatic_reactions(network);
if any(is_non_enzymatic)
  prior.lnE.std(is_non_enzymatic, :) = 10;
end
