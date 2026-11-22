function [network, kinetic_data, state_data, conc_min, conc_max] = mb_load_model_and_data(model_file, kinetic_data_file, state_data_files, replace_ids_in_network, match_data_by, constraint_sbtab_file, parameter_prior_file)

% [network, kinetic_data, state_data, conc_min, conc_max] = mb_load_model_and_data(model_file, kinetic_data_file, state_data_files, replace_ids_in_network, match_data_by, constraint_sbtab_file, parameter_prior_file)
%
% Load model and (kinetic and state) data from (SBML and SBtab) files into matlab data structures
%   1. load a model structure (from sbml or sbtab file) (possibly including default metabolite levels c_init)
%   2. load kinetic data and metabolic data (from sbtab files) and map them to the model via KEGG IDs
%
% Input:
%   model_file:           model file (SBML or SBtab format)
%   kinetic_data_file:    one (filename) or several (list of filenames) kinetic data files (SBtab format)
%                         instead of a filename, one may directly provide a kinetic data structure
%                         from which data will be selected
%   state_data_files:     struct describing the state data files, with subfields .metabolite, .enzyme, .flux
%                         (and optionally .delta_g), each with fields .file, .type, .table
%                         (optional field .samples: names of metabolic states)
%   replace_ids_in_network (default [])
%   match_data_by          'KeggId' (default) or 'ModelElementId'
%   constraint_sbtab_file  (optional) SBtab file with metabolite concentration constraints
%                          (table 'ConcentrationConstraint', columns 'Min' and 'Max')
%   parameter_prior_file   (optional) prior table (default: mb_prior_file); use mb_options.parameter_prior_file
%
% Output:
%   network:        model data structure (as in MNT toolbox)
%   kinetic_data:   kinetic data data structure (as in MNT toolbox, mnt_kinetic_data)
%   state_data:     metabolite, enzyme, and flux data
%   conc_min, conc_max: vectors of concentration bounds (empty if no constraint_sbtab_file is given)

eval(default('kinetic_data_file', '[]', 'state_data_files', '[]', 'replace_ids_in_network','[]','match_data_by','''KeggId''','constraint_sbtab_file','[]','parameter_prior_file','[]'));
if isempty(parameter_prior_file), parameter_prior_file = mb_prior_file; end
  
options.use_sbml_ids         = 0;
options.use_kegg_ids         = 1;
options.parameter_prior_file = parameter_prior_file;
  
display(sprintf('Importing model and data from file %s',model_file));

network          = network_import_model(model_file, struct('load_quantity_table',0));
network.kinetics = set_kinetics(network,'cs');

if ~isfield(network,'metabolite_KEGGID'), network.metabolite_KEGGID = {}; end
if ~isfield(network,'reaction_KEGGID'),   network.reaction_KEGGID = {};   end

if length(kinetic_data_file),
  parameter_prior = parameter_balancing_prior([],options.parameter_prior_file,0); 
  [model_quantities, basic_quantities, data_quantities, pseudo_quantities] = pb_quantities(parameter_prior, network, options);
  if isempty(find(cellfun('length',network.metabolite_KEGGID))), warning('No KEGG species annotations found in model');  end
  if isempty(find(cellfun('length',network.reaction_KEGGID))),   warning('No KEGG reaction annotations found in model');  end
  opt = struct('use_sbml_ids', options.use_sbml_ids, 'use_kegg_ids', options.use_kegg_ids, 'verbose', 0);
  % data files with equilibrium constants must declare their standard concentration (see kinetic_data_load)
  kinetic_data = kinetic_data_load(data_quantities, parameter_prior, network, kinetic_data_file, opt);
else
  kinetic_data = [];
end

metabolite_data = [];
enzyme_data     = [];
flux_data       = [];

if length(state_data_files),
  sdf = state_data_files;
  if isfield(state_data_files,'samples'),
    state_data.samples = state_data_files.samples;
  end
  sdf.metabolite.replace_ids_in_network = replace_ids_in_network;
  sdf.enzyme.replace_ids_in_network     = replace_ids_in_network;
  sdf.flux.replace_ids_in_network       = replace_ids_in_network;
  sdf.metabolite.match_data_by          = match_data_by;
  sdf.enzyme.match_data_by              = match_data_by;
  sdf.flux.match_data_by                = match_data_by;

  state_data.metabolite_data = load_state_data_for_network(network, sdf.metabolite.file, sdf.metabolite.type, sdf.metabolite, sdf.metabolite.table);
  state_data.enzyme_data     = load_state_data_for_network(network, sdf.enzyme.file, sdf.enzyme.type, sdf.enzyme, sdf.enzyme.table);
  state_data.flux_data       = load_state_data_for_network(network, sdf.flux.file, sdf.flux.type, sdf.flux, sdf.flux.table);
  if isfield(sdf,'delta_g'), 
    state_data.delta_g_data  = load_state_data_for_network(network, sdf.delta_g.file, sdf.delta_g.type, sdf.delta_g, sdf.delta_g.table);
  end
end

% concentration bounds
conc_min = [];
conc_max = [];
if length(constraint_sbtab_file),
  constraint_sbtab = sbtab_document_load_from_one(constraint_sbtab_file);
  % bounds matched to the model metabolites by ID (column !Compound); the order of rows does not matter
  conc_min  = sbtab_table_get_values_by_id(constraint_sbtab.tables.ConcentrationConstraint,{'Compound','Compound:SBML:species:id'},network.metabolites,'Min');
  conc_max  = sbtab_table_get_values_by_id(constraint_sbtab.tables.ConcentrationConstraint,{'Compound','Compound:SBML:species:id'},network.metabolites,'Max');
  f = sbtab_table_concentration_factor(constraint_sbtab.tables.ConcentrationConstraint, 'table ConcentrationConstraint');
  conc_min = f * conc_min; conc_max = f * conc_max; % in mM
end

% project fluxes or complete missing fluxes by projections
% (the flux signs used in the projection are the signs of the mean over all states, see mb_project_fluxes)
% changed 2026-11-22 (moved after the concentration bounds): fluxes must not run against driving forces known
% from the Keq data, the metabolite data (mM) and the concentration bounds (options of project_fluxes)

if find(isnan(state_data.flux_data.Mean)),
  display('- (mb_load_model_and_data.m): projecting fluxes to complete missing values');
  flag_project_fluxes = 'missing'; % 'all', 'missing', 'none'
  project_pars = struct;
  if length(kinetic_data) && isfield(kinetic_data, 'Keq'), project_pars.keq = kinetic_data.Keq.median; end
  if isfield(state_data, 'metabolite_data') && strcmp(state_data.metabolite_data.Unit, 'mM')
    project_pars.c_data = state_data.metabolite_data.Mean;
  end
  if length(conc_min), project_pars.c_min = conc_min; project_pars.c_max = conc_max; end
  [state_data.flux_data.Mean, state_data.flux_data.Std] = mb_project_fluxes(state_data.flux_data.Mean,state_data.flux_data.Std,network,flag_project_fluxes,project_pars);
end
