% MINIMAL_REACTOMES
% 
% Executes parallel extraction of minimal reactomes for a batch of metabolic 
% models across specified dietary conditions. Viability failures and 
% extinctions are recorded as NaN.

OverallTimer = tic;
fprintf('\n-----------------------------------------------------\n');
fprintf('GENERATING MINIMAL REACTOMES\n');
fprintf('-----------------------------------------------------\n');

base_dir = 'C:\Users\Avinash Chauhan\agora_2_models';
diet_dir = fullfile(base_dir, 'Diets');
output_dir = fullfile(base_dir, 'minReactModels');

if ~exist(output_dir, 'dir')
    mkdir(output_dir); 
end

changeCobraSolver('gurobi', 'LP', 0);
changeCobraSolver('gurobi', 'MILP', 0);

model_files = dir(fullfile(base_dir, '*.mat'));
model_files = model_files(~[model_files.isdir]);
nModels = numel(model_files);

dietNames = {'high_fiber_vmh', 'Mediterranian', 'Unhealthy', 'vegetarian_diet', 'Western_VMH', 'No_Diet'};
nDiets = numel(dietNames);
DietTables = cell(nDiets-1, 1);

% Load dietary constraints from text files
for d = 1:nDiets-1
    file = fullfile(diet_dir, [dietNames{d} '.txt']);
    T = readtable(file, 'FileType', 'text', 'Delimiter', '\t', 'ReadVariableNames', false);
    DietTables{d}.rxns = strrep(strtrim(string(T{:,1})), '[u]', '(e)');
    DietTables{d}.lbs  = T{:,2};
end

% Initialize output directories for each diet condition
for d = 1:nDiets
    folder = fullfile(output_dir, dietNames{d}); 
    if ~exist(folder, 'dir')
        mkdir(folder); 
    end
end

if isempty(gcp('nocreate'))
    parpool('local'); 
end

ParpoolResults = cell(nModels, 1);
fprintf('\nExecuting parallel reduction across %d models...\n', nModels);

parfor m = 1:nModels
    changeCobraSolver('gurobi', 'all', 0);
    ModelTimer = tic;
    file = model_files(m).name; 
    [~, modelName] = fileparts(file);
    localResults = cell(nDiets, 7); 

    try
        S = load(fullfile(base_dir, file)); 
        fn = fieldnames(S); 
        model = [];
        for k = 1:numel(fn)
            tmp = S.(fn{k}); 
            if isstruct(tmp) && isfield(tmp,'rxns')
                model = tmp; 
                break; 
            end
        end
        if iscell(model)
            model = model{1}; 
        end
        model.rxns = strtrim(model.rxns);
    catch 
        continue;
    end

    for d = 1:nDiets
        dietName = dietNames{d};
        saveFile = fullfile(output_dir, dietName, [modelName '.mat']);
        currentModel = model; 
        
        try
            % Enforce dietary constraints
            if d <= numel(DietTables)
                currentModel = applyDiet(currentModel, DietTables{d}, '(e)', dietName);
            else
                currentModel = applyDiet(currentModel, [], '(e)', dietName);
            end
        catch 
            localResults(d,:) = {modelName, dietName, NaN, NaN, NaN, NaN, 'DIET_FAIL'};
            continue;
        end
        
        WTsol = optimizeCbModel(currentModel, 'max', 'one');
        
        % Assess baseline viability; record extinction failures as NaN
        if isempty(WTsol) || WTsol.stat ~= 1 || WTsol.f < 1e-6
            localResults(d,:) = {modelName, dietName, NaN, NaN, numel(currentModel.rxns), numel(currentModel.rxns), 'WT_Extinction'};
            continue;
        end
        
        WTgrowth = WTsol.f; 
        WTRxns = numel(currentModel.rxns); 
        st = 0.05; 
        
        % Identify Non-Growth Associated Maintenance (NGAM) reaction
        atp_candidates = {'ATPM', 'rxn00062', 'NGAM', 'ATPM_c', 'maintenance', 'DM_atp_c_'};
        found_atpm = intersect(atp_candidates, currentModel.rxns);
        atpRxn = '';
        if ~isempty(found_atpm)
            atpRxn = found_atpm{1}; 
        end
        
        Jmin = [];
        try
            if ~isempty(atpRxn)
                [Jmin_temp, ~] = minReact(currentModel, st, 1e-8, {atpRxn});
            else
                [Jmin_temp, ~] = minReact(currentModel, st, 1e-8); 
            end
            Jmin = double(Jmin_temp);
        catch 
        end
        
        viableFound = false; 
        minimalModel = currentModel; 
        MRMgrowth = WTgrowth; 
        MRMRxns = WTRxns; 
        status = 'Unreducible';
        best_f = -Inf; 
        best_model = []; 
        best_rxns = NaN;

        % Evaluate candidate minimal reactomes — select the SMALLEST viable one
        if ~isempty(Jmin)
            for alt = 1:size(Jmin,1)
                candidateModel = removeRxns(currentModel, currentModel.rxns(~logical(Jmin(alt,:))'));
                if isempty(candidateModel.rxns)
                    continue; 
                end
                
                cSol = optimizeCbModel(candidateModel, 'max', 'one');

                if ~isempty(cSol) && cSol.stat == 1
                    if cSol.f > best_f
                        best_f = cSol.f; 
                        best_model = candidateModel; 
                        best_rxns = numel(candidateModel.rxns);
                    end
                    
                    % Confirm candidate viability against growth cutoff
                    min_threshold = max(st * WTgrowth, 1e-6);
                    
                    if cSol.f >= min_threshold - 1e-9
                        % Accept if viable AND smaller than current best
                        if ~viableFound || numel(candidateModel.rxns) < MRMRxns
                            viableFound = true; 
                            minimalModel = candidateModel;
                            MRMgrowth = cSol.f; 
                            MRMRxns = numel(candidateModel.rxns); 
                            status = 'PASS';
                        end
                        % Do NOT break — continue evaluating remaining candidates
                    end
                end
            end
        end

        if ~viableFound && ~isempty(best_model) && best_f >= 1e-6
            minimalModel = best_model; 
            MRMgrowth = best_f; 
            MRMRxns = best_rxns;
            status = 'SuboptimalMRM';
        end
        
        saveStruct = struct('minimalModel', minimalModel, 'WTgrowth', WTgrowth, 'MRMgrowth', MRMgrowth, ...
            'WTRxns', WTRxns, 'MRMRxns', MRMRxns, 'modelName', modelName, 'dietName', dietName);
        parsave(saveFile, saveStruct);
        
        localResults(d,:) = {modelName, dietName, WTgrowth, MRMgrowth, WTRxns, MRMRxns, status};
    end
    fprintf('%s processed in %.2f mins.\n', modelName, toc(ModelTimer)/60);
    ParpoolResults{m} = localResults;
end

MasterResults = vertcat(ParpoolResults{:});
Elapsed = toc(OverallTimer);

fprintf('\n------------------------------------------------\n');
fprintf('ALL MODELS COMPLETED\nTotal Time : %.2f minutes\n', Elapsed/60);

% Aggregate and export analytical results
if ~isempty(MasterResults)
    ResultTable = cell2table(MasterResults, 'VariableNames', {'Model','Diet','WTGrowth','MRMGrowth','WTRxns','MRMRxns','Status'});
    writetable(ResultTable, fullfile(output_dir, 'minReactModels_Summary.csv'));
    
    models = unique(string(ResultTable.Model), 'stable');
    WideTable = table(models(:), 'VariableNames', {'Model'});
    dietShort = {'HF','MED','UNH','VEG','WES','NOD'};
    
    for d = 1:numel(dietNames)
        wt = nan(height(WideTable),1); 
        mrm = nan(height(WideTable),1);
        for i = 1:height(WideTable)
            idx = strcmp(string(ResultTable.Model), string(WideTable.Model(i))) & strcmp(string(ResultTable.Diet), string(dietNames{d}));
            if any(idx)
                wt(i)  = ResultTable.WTGrowth(idx);
                mrm(i) = ResultTable.MRMGrowth(idx);
            end
        end
        WideTable.([dietShort{d} '_WT'])  = wt;
        WideTable.([dietShort{d} '_MRM']) = mrm;
    end
    wideFile = fullfile(output_dir, 'minReactModels_WideSummary.csv');
    writetable(WideTable, wideFile);
    fprintf('Wide summary saved to %s\n', wideFile);
end

function parsave(fname, dataStruct)
    save(fname, '-struct', 'dataStruct', '-v7.3');
end