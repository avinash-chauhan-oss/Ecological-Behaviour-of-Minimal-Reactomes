% =========================================================================
% PLOT 1: Interaction Types Across Communities by Diet
%
% DESCRIPTION:
% Calculates the relative growth change (alpha) for pairwise communities, 
% categorizes them into six distinct ecological interaction types based on 
% a specified threshold, and generates a stacked bar chart for each diet.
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
dietTitles = {'High Fiber Diet', 'Mediterranean Diet', 'Unhealthy Diet', 'Vegetarian Diet', 'Western Diet', 'No Diet'};

nDiets = numel(dietNames);
nPairs = height(T_comm);

% Construct a map for efficient monoculture index retrieval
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

% --- 3. Data Processing and Plot Generation ---
for d = 1:nDiets
    diet = dietNames{d};
    prefix = dietPrefixes{d};
    dietCounts = zeros(2, 6); 
    
    for p = 1:nPairs
        names = strsplit(T_comm.Community{p}, '_AND_');
        m1 = strrep(names{1}, '.mat', ''); 
        m2 = strrep(names{2}, '.mat', '');
        
        idx1 = modelMap(m1);
        idx2 = modelMap(m2);
        
        % Process Wild-Type (WT)
        WT_m1_mono = T_mono{idx1, [prefix '_WT']};
        WT_m2_mono = T_mono{idx2, [prefix '_WT']};
        WT_m1_comm = T_comm{p, ['WT_M1_Growth_' diet]};
        WT_m2_comm = T_comm{p, ['WT_M2_Growth_' diet]};
        
        if ~isnan(WT_m1_comm) && WT_m1_comm >= 0 && ~isnan(WT_m2_comm) && WT_m2_comm >= 0
            WT_a1 = calcAlpha(WT_m1_comm, WT_m1_mono);
            WT_a2 = calcAlpha(WT_m2_comm, WT_m2_mono);
            typeWT = classifyInteraction(WT_a1, WT_a2, threshold);
            dietCounts(1, typeWT) = dietCounts(1, typeWT) + 1;
        end
        
        % Process Minimal Reactome (MRM)
        MRM_m1_mono = T_mono{idx1, [prefix '_MRM']};
        MRM_m2_mono = T_mono{idx2, [prefix '_MRM']};
        MRM_m1_comm = T_comm{p, ['MRM_M1_Growth_' diet]};
        MRM_m2_comm = T_comm{p, ['MRM_M2_Growth_' diet]};
        
        if ~isnan(MRM_m1_comm) && MRM_m1_comm >= 0 && ~isnan(MRM_m2_comm) && MRM_m2_comm >= 0
            MRM_a1 = calcAlpha(MRM_m1_comm, MRM_m1_mono);
            MRM_a2 = calcAlpha(MRM_m2_comm, MRM_m2_mono);
            typeMRM = classifyInteraction(MRM_a1, MRM_a2, threshold);
            dietCounts(2, typeMRM) = dietCounts(2, typeMRM) + 1;
        end
    end
    
    % Generate Stacked Bar Figure
    fig = figure('Name', ['Interaction Types: ' diet], 'Color', 'w', 'Position', [100+(d*20), 100+(d*20), 650, 500]);
    b = bar([1, 2], dietCounts, 0.45, 'stacked');
    
    for i = 1:6
        b(i).FaceColor = customColors(i, :);
        b(i).EdgeColor = 'none'; 
    end
    
    % Apply professional formatting
    set(gca, 'XTick', [1, 2], 'XTickLabel', {'WT', 'Reduced'}, 'FontName', 'Arial', 'FontSize', 12, 'TickDir', 'out', 'LineWidth', 1);
    ylabel('Number of pairwise communities', 'FontName', 'Arial', 'FontSize', 12);
    title(sprintf('Interaction Types Across All Communities\n(%s)', dietTitles{d}), 'FontName', 'Arial', 'FontSize', 14, 'FontWeight', 'bold');
    
    leg = legend(flip(b), flip(interactionLabels), 'Location', 'northeastoutside');
    legend boxoff;
    
    box off;
    set(gca, 'YGrid', true, 'GridColor', [0.8 0.8 0.8], 'GridAlpha', 0.5);
    
    export_filename = fullfile(base_dir, sprintf('Plot1_Interactions_%s.png', diet));
    print(fig, export_filename, '-dpng', '-r300');
end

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
        if a > t
            c = 1;
        elseif a < -t
            c = -1;
        else
            c = 0;
        end
    end

    c1 = getCat(a1, th);
    c2 = getCat(a2, th);

    if c1 == 1 && c2 == 1
        type = 1; 
    elseif (c1 == 1 && c2 == 0) || (c1 == 0 && c2 == 1)
        type = 2; 
    elseif c1 == 0 && c2 == 0
        type = 3; 
    elseif (c1 == -1 && c2 == 0) || (c1 == 0 && c2 == -1)
        type = 4; 
    elseif (c1 == 1 && c2 == -1) || (c1 == -1 && c2 == 1)
        type = 5; 
    elseif c1 == -1 && c2 == -1
        type = 6; 
    else
        type = 3; 
    end
end