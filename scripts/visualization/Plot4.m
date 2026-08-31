% =========================================================================
% PLOT 4: Community-Wise Interaction Heatmap (52x52)
%
% DESCRIPTION:
% Generates an asymmetrical 52x52 matrix heatmap for each dietary condition.
% The upper triangle displays Wild-Type (WT) interaction classifications, 
% while the lower triangle displays Minimal Reactome Model (MRM) outcomes.
% =========================================================================

% --- 1. Initialization and Data Import ---
base_dir = 'C:\Users\Avinash Chauhan\agora_2_models';
comm_csv = fullfile(base_dir, 'Community_Results_Wide_52Models.csv');
min_dir  = 'C:\Users\Avinash Chauhan\agora_2_models\minReactModels\';
mono_csv = fullfile(min_dir, 'minReactModels_WideSummary.csv'); 

T_comm = readtable(comm_csv, 'PreserveVariableNames', true);
T_mono = readtable(mono_csv, 'PreserveVariableNames', true);

dietNames = {'high_fiber_vmh', 'Mediterranian', 'Unhealthy', 'vegetarian_diet', 'Western_VMH', 'No_Diet'};
dietPrefixes = {'HF', 'MED', 'UNH', 'VEG', 'WES', 'NOD'};
dietTitles = {'High Fiber Diet', 'Mediterranean Diet', 'Unhealthy Diet', 'Vegetarian Diet', 'Western Diet', 'No Diet'};

nDiets = numel(dietNames);
nPairs = height(T_comm);

% Sort the 52 models alphabetically to guarantee consistent axes mapping
if any(strcmp(T_mono.Properties.VariableNames, 'ModelNames'))
    modelList = sort(T_mono.ModelNames);
else
    modelList = sort(T_mono.Model);
end
nModels = numel(modelList);
modelMap = containers.Map(modelList, 1:nModels);

% --- 2. Visualization Configuration ---
customColors = [
    0.17 0.63 0.17;  
    0.09 0.75 0.81;  
    0.60 0.60 0.60;  
    0.95 0.76 0.20;  
    0.90 0.57 0.22;  
    0.84 0.15 0.16   
];
interactionLabels = {'Mutualism', 'Commensalism', 'Neutralism', 'Amensalism', 'Parasitism', 'Competition'};
threshold = 0.1; 

% --- 3. Matrix Generation and Plotting ---
for d = 1:nDiets
    diet = dietNames{d};
    prefix = dietPrefixes{d};
    
    H = nan(nModels, nModels);
    
    for p = 1:nPairs
        names = strsplit(T_comm.Community{p}, '_AND_');
        m1 = strrep(names{1}, '.mat', ''); 
        m2 = strrep(names{2}, '.mat', '');
        
        idx1 = modelMap(m1);
        idx2 = modelMap(m2);
        
        % Constrain coordinate index logic
        i = min(idx1, idx2);
        j = max(idx1, idx2);
        
        % Extract WT Data (Upper Triangle)
        gm1_wt = T_mono{idx1, [prefix '_WT']};
        gm2_wt = T_mono{idx2, [prefix '_WT']};
        gc1_wt = T_comm{p, ['WT_M1_Growth_' diet]};
        gc2_wt = T_comm{p, ['WT_M2_Growth_' diet]};
        
        if ~isnan(gc1_wt) && gc1_wt >= 0 && ~isnan(gc2_wt) && gc2_wt >= 0
            a1_wt = calcAlpha(gc1_wt, gm1_wt);
            a2_wt = calcAlpha(gc2_wt, gm2_wt);
            typeWT = classifyInteraction(a1_wt, a2_wt, threshold);
            H(i, j) = typeWT; 
        end
        
        % Extract MRM Data (Lower Triangle)
        gm1_mrm = T_mono{idx1, [prefix '_MRM']};
        gm2_mrm = T_mono{idx2, [prefix '_MRM']};
        gc1_mrm = T_comm{p, ['MRM_M1_Growth_' diet]};
        gc2_mrm = T_comm{p, ['MRM_M2_Growth_' diet]};
        
        if ~isnan(gc1_mrm) && gc1_mrm >= 0 && ~isnan(gc2_mrm) && gc2_mrm >= 0
            a1_mrm = calcAlpha(gc1_mrm, gm1_mrm);
            a2_mrm = calcAlpha(gc2_mrm, gm2_mrm);
            typeMRM = classifyInteraction(a1_mrm, a2_mrm, threshold);
            H(j, i) = typeMRM; 
        end
    end
    
    fig = figure('Name', ['Plot 4 Heatmap: ' diet], 'Color', 'w', 'Position', [100, 100, 800, 650]);
    
    h_img = imagesc(H);
    colormap(customColors);
    caxis([0.5 6.5]); 
    
    % Configure NaN values to render as transparent
    set(h_img, 'AlphaData', ~isnan(H));
    
    axis square;
    set(gca, 'XTick', [], 'YTick', [], 'FontName', 'Arial'); 
    
    xlabel('Organism 2', 'FontSize', 12, 'FontWeight', 'bold');
    ylabel('Organism 1', 'FontSize', 12, 'FontWeight', 'bold');
    title(sprintf('Community-Wise Interaction Classification\nUpper Triangle = WT | Lower Triangle = Reduced\n%s', dietTitles{d}), ...
        'FontSize', 14, 'FontWeight', 'bold');
    
    % Generate discrete legend patches
    hold on;
    h_legend_patches = zeros(6, 1);
    for leg_idx = 1:6
        h_legend_patches(leg_idx) = patch(NaN, NaN, customColors(leg_idx, :), 'EdgeColor', 'none');
    end
    hold off;
    
    leg = legend(h_legend_patches, interactionLabels, 'Location', 'northeastoutside', 'FontName', 'Arial');
    legend boxoff;
    
    export_filename = fullfile(base_dir, sprintf('Plot4_Heatmap_%s.png', diet));
    print(fig, export_filename, '-dpng', '-r300');
    close(fig);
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