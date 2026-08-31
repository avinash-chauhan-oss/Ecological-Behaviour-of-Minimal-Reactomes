% =========================================================================
% PLOT 3: Interaction Composition Across Diets
%
% DESCRIPTION:
% Generates an aggregated grouped-and-stacked bar chart to facilitate 
% direct visual comparison between Wild-Type and Minimal Reactome (Reduced) 
% ecological interaction classifications across all evaluated diets.
% =========================================================================

% --- 1. Initialization and Data Import ---
base_dir = 'C:\Users\Avinash Chauhan\agora_2_models';
comm_csv = fullfile(base_dir, 'Community_Results_Wide_52Models.csv');
min_dir  = fullfile(base_dir, 'minReactModels');
mono_csv = fullfile(min_dir, 'minReactModels_WideSummary.csv'); 

T_comm = readtable(comm_csv, 'PreserveVariableNames', true);
T_mono = readtable(mono_csv, 'PreserveVariableNames', true);

dietNames = {'high_fiber_vmh', 'Mediterranian', 'Unhealthy', 'vegetarian_diet', 'Western_VMH', 'No_Diet'};
dietPrefixes = {'HF', 'MED', 'UNH', 'VEG', 'WES', 'NOD'};
dietLabels = {sprintf('Diet 1\n(HF)'), sprintf('Diet 2\n(MED)'), sprintf('Diet 3\n(UNH)'), sprintf('Diet 4\n(VEG)'), sprintf('Diet 5\n(WES)'), sprintf('Diet 6\n(NOD)')};

nDiets = numel(dietNames);
nPairs = height(T_comm);

if any(strcmp(T_mono.Properties.VariableNames, 'ModelNames'))
    modelList = T_mono.ModelNames;
else
    modelList = T_mono.Model;
end
modelMap = containers.Map(modelList, 1:numel(modelList));

% --- 2. Visualization Parameters ---
customColors = [
    0.17 0.63 0.17;  % 1: Mutualism 
    0.09 0.75 0.81;  % 2: Commensalism 
    0.60 0.60 0.60;  % 3: Neutralism 
    0.95 0.76 0.20;  % 4: Amensalism 
    0.90 0.57 0.22;  % 5: Parasitism 
    0.84 0.15 0.16   % 6: Competition 
];

interactionLabels = {'Mutualism', 'Commensalism', 'Neutralism', 'Amensalism', 'Parasitism', 'Competition'};
threshold = 0.1; 
masterCounts = zeros(nDiets * 2, 6);

% --- 3. Data Processing ---
for d = 1:nDiets
    diet = dietNames{d};
    prefix = dietPrefixes{d};
    
    wt_idx  = (d - 1) * 2 + 1;
    mrm_idx = (d - 1) * 2 + 2;
    
    for p = 1:nPairs
        names = strsplit(T_comm.Community{p}, '_AND_');
        m1 = strrep(names{1}, '.mat', ''); 
        m2 = strrep(names{2}, '.mat', '');
        i1 = modelMap(m1);
        i2 = modelMap(m2);
        
        % Compile WT Metrics
        gm1_wt = T_mono{i1, [prefix '_WT']};
        gm2_wt = T_mono{i2, [prefix '_WT']};
        gc1_wt = T_comm{p, ['WT_M1_Growth_' diet]};
        gc2_wt = T_comm{p, ['WT_M2_Growth_' diet]};
        
        if ~isnan(gc1_wt) && gc1_wt >= 0 && ~isnan(gc2_wt) && gc2_wt >= 0
            a1_wt = calcAlpha(gc1_wt, gm1_wt);
            a2_wt = calcAlpha(gc2_wt, gm2_wt);
            typeWT = classifyInteraction(a1_wt, a2_wt, threshold);
            masterCounts(wt_idx, typeWT) = masterCounts(wt_idx, typeWT) + 1;
        end
        
        % Compile MRM Metrics
        gm1_mrm = T_mono{i1, [prefix '_MRM']};
        gm2_mrm = T_mono{i2, [prefix '_MRM']};
        gc1_mrm = T_comm{p, ['MRM_M1_Growth_' diet]};
        gc2_mrm = T_comm{p, ['MRM_M2_Growth_' diet]};
        
        if ~isnan(gc1_mrm) && gc1_mrm >= 0 && ~isnan(gc2_mrm) && gc2_mrm >= 0
            a1_mrm = calcAlpha(gc1_mrm, gm1_mrm);
            a2_mrm = calcAlpha(gc2_mrm, gm2_mrm);
            typeMRM = classifyInteraction(a1_mrm, a2_mrm, threshold);
            masterCounts(mrm_idx, typeMRM) = masterCounts(mrm_idx, typeMRM) + 1;
        end
    end
end

% --- 4. Plot Generation ---
fig = figure('Name', 'Interaction Composition Across Diets', 'Color', 'w', 'Position', [100, 100, 1000, 500]);

% Configure grouped spatial alignment 
x_pos = zeros(1, nDiets * 2);
current_x = 1;
for d = 1:nDiets
    x_pos((d-1)*2 + 1) = current_x;       
    x_pos((d-1)*2 + 2) = current_x + 0.8; 
    current_x = current_x + 2.5;          
end

b = bar(x_pos, masterCounts, 0.8, 'stacked');

for i = 1:6
    b(i).FaceColor = customColors(i, :);
    b(i).EdgeColor = 'none'; 
end

% Format Axes
tick_positions = zeros(1, nDiets);
for d = 1:nDiets
    tick_positions(d) = (x_pos((d-1)*2 + 1) + x_pos((d-1)*2 + 2)) / 2;
end

set(gca, 'XTick', tick_positions, 'XTickLabel', dietLabels, 'FontName', 'Arial', 'FontSize', 11, 'TickDir', 'out', 'LineWidth', 1);
xlabel('Condition (WT Left | Reduced Right)', 'FontName', 'Arial', 'FontSize', 12, 'FontWeight', 'bold');
ylabel('Number of pairwise communities', 'FontName', 'Arial', 'FontSize', 12);
title('Interaction Composition Across Diets', 'FontName', 'Arial', 'FontSize', 16, 'FontWeight', 'bold');

leg = legend(flip(b), flip(interactionLabels), 'Location', 'northeastoutside');
legend boxoff;

box off;
set(gca, 'YGrid', true, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5);

export_filename = fullfile(base_dir, 'Plot3_Interaction_Composition_AllDiets.png');
print(fig, export_filename, '-dpng', '-r300');

% --- Helper Functions ---
function alpha = calcAlpha(gc, gm)
    if isnan(gm) || gm < 1e-6
        if isnan(gc) || gc < 1e-6
            alpha = 0.0; 
        else
            alpha = 1.0; 
        end
    else
        alpha = (gc - gm) / gm;
    end
end

function type = classifyInteraction(a1, a2, th)
    function c = getCat(a, t)
        if a > t, c = 1; elseif a < -t, c = -1; else, c = 0; end
    end
    c1 = getCat(a1, th); 
    c2 = getCat(a2, th);

    if c1 == 1 && c2 == 1, type = 1;
    elseif (c1 == 1 && c2 == 0) || (c1 == 0 && c2 == 1), type = 2;
    elseif c1 == 0 && c2 == 0, type = 3;
    elseif (c1 == -1 && c2 == 0) || (c1 == 0 && c2 == -1), type = 4;
    elseif (c1 == 1 && c2 == -1) || (c1 == -1 && c2 == 1), type = 5;
    elseif c1 == -1 && c2 == -1, type = 6;
    else, type = 3; 
    end
end