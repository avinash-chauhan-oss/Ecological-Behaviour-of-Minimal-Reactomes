% =========================================================================
% PLOT 2: Monoculture vs. Pairwise Community Growth 
%
% DESCRIPTION:
% Generates a high-density 2x6 scatter plot matrix comparing theoretical 
% monoculture growth against observed in-community growth. Utilizes the 
% modern tiledlayout class for precise, professional subplot alignment.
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
dietTitles = {'Diet 1 (HF)', 'Diet 2 (MED)', 'Diet 3 (UNH)', 'Diet 4 (VEG)', 'Diet 5 (WES)', 'Diet 6 (NOD)'};

nDiets = numel(dietNames);
nPairs = height(T_comm);

if any(strcmp(T_mono.Properties.VariableNames, 'ModelNames'))
    modelList = T_mono.ModelNames;
else
    modelList = T_mono.Model;
end
modelMap = containers.Map(modelList, 1:numel(modelList));

% --- 2. Figure and Layout Configuration ---
fig = figure('Name', 'Monoculture vs Pair Growth', 'Color', 'w', 'Position', [50, 100, 1600, 600]);
t = tiledlayout(2, nDiets, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- 3. Data Processing and Plot Generation ---
for d = 1:nDiets
    diet = dietNames{d};
    prefix = dietPrefixes{d};
    
    x_wt = zeros(nPairs * 2, 1);  y_wt = zeros(nPairs * 2, 1);
    x_mrm = zeros(nPairs * 2, 1); y_mrm = zeros(nPairs * 2, 1);
    idx_wt = 1; idx_mrm = 1;
    
    for p = 1:nPairs
        names = strsplit(T_comm.Community{p}, '_AND_');
        m1 = strrep(names{1}, '.mat', ''); 
        m2 = strrep(names{2}, '.mat', '');
        i1 = modelMap(m1);
        i2 = modelMap(m2);
        
        % Extract Wild-Type (WT) data
        gm1_wt = T_mono{i1, [prefix '_WT']};
        gm2_wt = T_mono{i2, [prefix '_WT']};
        gc1_wt = T_comm{p, ['WT_M1_Growth_' diet]};
        gc2_wt = T_comm{p, ['WT_M2_Growth_' diet]};
        
        if ~isnan(gm1_wt) && ~isnan(gc1_wt) && gc1_wt >= 0
            x_wt(idx_wt) = gm1_wt; y_wt(idx_wt) = gc1_wt; idx_wt = idx_wt + 1;
        end
        if ~isnan(gm2_wt) && ~isnan(gc2_wt) && gc2_wt >= 0
            x_wt(idx_wt) = gm2_wt; y_wt(idx_wt) = gc2_wt; idx_wt = idx_wt + 1;
        end
        
        % Extract Minimal Reactome (MRM) data
        gm1_mrm = T_mono{i1, [prefix '_MRM']};
        gm2_mrm = T_mono{i2, [prefix '_MRM']};
        gc1_mrm = T_comm{p, ['MRM_M1_Growth_' diet]};
        gc2_mrm = T_comm{p, ['MRM_M2_Growth_' diet]};
        
        if ~isnan(gm1_mrm) && ~isnan(gc1_mrm) && gc1_mrm >= 0
            x_mrm(idx_mrm) = gm1_mrm; y_mrm(idx_mrm) = gc1_mrm; idx_mrm = idx_mrm + 1;
        end
        if ~isnan(gm2_mrm) && ~isnan(gc2_mrm) && gc2_mrm >= 0
            x_mrm(idx_mrm) = gm2_mrm; y_mrm(idx_mrm) = gc2_mrm; idx_mrm = idx_mrm + 1;
        end
    end
    
    x_wt = x_wt(1:idx_wt-1);   y_wt = y_wt(1:idx_wt-1);
    x_mrm = x_mrm(1:idx_mrm-1); y_mrm = y_mrm(1:idx_mrm-1);
    
    % --- Plot Top Row (WT) ---
    nexttile(d);
    scatter(x_wt, y_wt, 10, [0.15 0.35 0.65], 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.5);
    hold on;
    max_val_wt = max([x_wt; y_wt; 0.1]);
    plot([0 max_val_wt*1.05], [0 max_val_wt*1.05], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
    hold off;
    
    title(dietTitles{d}, 'FontName', 'Arial', 'FontSize', 12, 'FontWeight', 'bold');
    if d == 1
        ylabel('WT Pair Growth', 'FontName', 'Arial', 'FontSize', 11, 'FontWeight', 'bold');
    end
    
    axis equal;
    xlim([0 max_val_wt*1.05]); 
    ylim([0 max_val_wt*1.05]);
    set(gca, 'FontName', 'Arial', 'TickDir', 'out', 'box', 'off', 'LineWidth', 1);
    
    % --- Plot Bottom Row (MRM) ---
    nexttile(d + nDiets);
    scatter(x_mrm, y_mrm, 10, [0.85 0.30 0.20], 'filled', 'MarkerEdgeColor', 'none', 'MarkerFaceAlpha', 0.5);
    hold on;
    max_val_mrm = max([x_mrm; y_mrm; 0.1]);
    plot([0 max_val_mrm*1.05], [0 max_val_mrm*1.05], ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
    hold off;
    
    if d == 1
        ylabel('Reduced Pair Growth', 'FontName', 'Arial', 'FontSize', 11, 'FontWeight', 'bold');
    end
    xlabel('Mono Growth', 'FontName', 'Arial', 'FontSize', 11);
    
    axis equal;
    xlim([0 max_val_mrm*1.05]); 
    ylim([0 max_val_mrm*1.05]);
    set(gca, 'FontName', 'Arial', 'TickDir', 'out', 'box', 'off', 'LineWidth', 1);
end

% --- 4. Final Formatting and Export ---
% Replaced 'subtitle' with a multi-line cell array and inline TeX to ensure broad version compatibility
titleText = {
    'Monoculture vs. Pairwise Community Growth', ...
    '\rm\fontsize{12}Points above the diagonal indicate accelerated growth inside the community structure'
};
title(t, titleText, 'FontName', 'Arial', 'FontSize', 16, 'FontWeight', 'bold');

export_filename = fullfile(base_dir, 'Plot2_Monoculture_vs_Pair_Growth.png');
print(fig, export_filename, '-dpng', '-r300');