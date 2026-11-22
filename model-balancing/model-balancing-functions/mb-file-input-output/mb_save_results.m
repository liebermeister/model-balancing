function mb_save_results(network, data, bounds, optimal, filenames, mb_options, options, true_model)

% mb_save_results(network, data, bounds, optimal, filenames, mb_options, options, true_model)
%
% save results of model balancing as SBtab files
% 
% filenames: struct with fields:
%   .model_name            string (used in SBtab as "document_name")
%   .true                  SBtab model and data (true)     - basename
%   .balanced              SBtab model and data (balanced) - basename
%   .extension_model_state SBtab model - extension for model file
%   .extension_state_runs  SBtab model - extension for state data file
%   .options_sbtab         options output file (SBtab) 
%
% The model state file (<balanced>_<extension_model_state>.tsv, e.g. balanced_model.tsv) also contains the
% prior table used (table 'PriorTable', from mb_options.parameter_prior_file) and the options (table
% 'ConfigureModelBalancing'). Its table 'Parameter' states the prior table in its attributes PriorTable
% (file name), PriorTableVersion (attribute Version of the prior table) and PriorTableChecksum ('sha256:...',
% SHA-256 checksum of the bytes of the prior file, computed automatically; see mnt_prior_provenance)

eval(default('true_model','[]','options','struct'));

ns = size(optimal.C,2);
  
network_optimal = network;
network_optimal.kinetics = optimal.kinetics;

sbtab_options = struct('use_sbml_ids',0,'verbose',0,'modular_rate_law_kinetics', 0, 'write_concentrations',0,'write_enzyme_concentrations',0,'document_name',filenames.model_name,'flag_minimal_output',0,'value_column_name', 'Value');


% -----------------------------------------
% Save kinetic parameters as SBtab

% Omitted, because redundant with files written below
% quantity_table = modular_rate_law_to_sbtab(network_optimal,[],sbtab_options);
% sbtab_table_save(quantity_table,struct('filename',filenames.parameters_out,'verbose',1));


% -----------------------------------------
% Save parameterised model as SBtab

% Omitted, because redundant with files written below
% sbtab_document = network_to_sbtab(network_optimal, sbtab_options);
% sbtab_document_save_to_one(sbtab_document,[filenames.balanced '_' filenames.extension_model_state]);


% -----------------------------------------
% Save metabolic states as SBtab
% (ecm_save_result_sbtab expects forward affinities, and computes Delta G from them and from the flux signs)
% Equilibrium constants and standard chemical potentials are written for the standard concentration
% mb_options.keq_standard_concentration (the convention of the tool, see model-balancing_Config.tsv)

clear result

for it = 1:ns,
  result.C.(data.samples{it}) = optimal.C(:,it);
  result.E.(data.samples{it}) = optimal.E(:,it);
  result.A_forward.(data.samples{it}) = optimal.A_forward(:,it);
  result.V.(data.samples{it}) = data.V.mean(:,it);
end

ecm_sbtab_options = struct('r', optimal.kinetics,'method','emc4cm','document_name',filenames.model_name, 'save_tolerance_ranges',0,'sbtab_attributes',struct('DocumentName', 'MB result', 'Document', 'MBresult', 'StringencyAlpha', sprintf('%.2f',mb_options.enzyme_score_alpha), 'CalculationTime', sprintf('%f s',options.calculation_time)),'filename_model_state', filenames.extension_model_state, 'filename_state_runs',filenames.extension_state_runs, 'standard_concentration', mb_options.keq_standard_concentration);

ecm_save_result_sbtab(filenames.balanced, network_optimal, result.C, result.E, result.A_forward, ecm_sbtab_options, exp(bounds.x_min), exp(bounds.x_max), [],[],[],[],[],result.V);


% -----------------------------------------
% For artificial data: Save "true" metabolic states as SBtab

if length(true_model),

  network_true = network;
  network_true.kinetics = true_model.kinetics;

  clear result
  
  for it = 1:ns,
    result.C.(data.samples{it}) = exp(true_model.X(:,it));
    result.E.(data.samples{it}) = true_model.E(:,it);
    result.A_forward.(data.samples{it}) = true_model.A_forward(:,it);
    result.V.(data.samples{it}) = true_model.V(:,it);
  end
  
  ecm_sbtab_options = struct('r', true_model.kinetics,'method','emc4cm','document_name',filenames.model_name, 'save_tolerance_ranges',0,'sbtab_attributes',struct('DocumentName', 'MB result', 'Document', 'MBresult', 'CalculationTime', sprintf('%f s',options.calculation_time)),'filename_model_state', filenames.extension_model_state, 'filename_state_runs', filenames.extension_state_runs, 'standard_concentration', mb_options.keq_standard_concentration);

  ecm_save_result_sbtab(filenames.true, network_true, result.C, result.E, result.A_forward, ecm_sbtab_options, exp(bounds.x_min), exp(bounds.x_max),[],[],[],[],[],result.V);

end

% ----------------------------------------
% save mb_options as sbtab file

mb_options_sbtab = options_to_sbtab(mb_options,struct('TableName','Options for convex model balancing','TableID','ConfigureModelBalancing','Method','convex-model-balancing'));

if length(filenames.options_sbtab)
  sbtab_table_save(mb_options_sbtab,struct('filename',filenames.options_sbtab));
end

% ----------------------------------------
% added 2026-11-22: the result document (model state) contains the prior table used ('PriorTable')
% and the options ('ConfigureModelBalancing'); its table 'Parameter' states the prior table in its
% attributes PriorTable, PriorTableVersion, PriorTableChecksum (see mnt_prior_provenance)

model_state_file = [filenames.balanced '_' filenames.extension_model_state '.tsv'];
if exist(model_state_file, 'file') && isfield(mb_options, 'parameter_prior_file') && ~isempty(mb_options.parameter_prior_file)
  [prior_table, provenance] = mnt_prior_provenance(mb_options.parameter_prior_file);
  result_document = sbtab_document_load_from_one(model_state_file);
  if isfield(result_document.tables, 'Parameter')
    parameter_table = result_document.tables.Parameter;
    for fn = fieldnames(provenance)'
      if ~isempty(provenance.(fn{1})), parameter_table = sbtab_table_add_attribute(parameter_table, fn{1}, provenance.(fn{1})); end
    end
    result_document.tables.Parameter = parameter_table;   % (sbtab_document_add_table would add the name a second time)
  end
  result_document = sbtab_document_add_table(result_document, 'PriorTable', prior_table);
  result_document = sbtab_document_add_table(result_document, 'ConfigureModelBalancing', mb_options_sbtab);
  sbtab_document_save_to_one(result_document, model_state_file, 0);
end