%% Plot CPU time vs Grid Size for Channel Flow and Wavy Wall (Matrix-free vs Sparse)
clearvars; close all; clc;

folderpath = './'
cd(folderpath)
%T = readtable('preconditioner_comparison.xlsx');
T = readtable('preconditioner_comparison.xlsx', 'Sheet', 'UConn HPC');
%% ---- Style parameters ----
FONT     = 'Arial';
LW       = 3.4;    % line width (also sets marker edge width in MATLAB)
MS       = 24;     % marker size
FS_LABEL = 40;      % axis label font size
FS_TICK  = 44;      % tick label font size
FS_LEG   = 36;      % legend font size

% Your colors
% C_MF_CF = [0 0.4470 0.7410];      % blue
% C_MF_WW = [0.8500 0.3250 0.0980]; % orange
% C_SP_CF = [0.6350 0.0780 0.1840]; % red
% C_SP_WW = [0.1059 0.6863 0.4784];   % teal/green

C_MF_CF = [0 0.4470 0.7410];      % blue
C_MF_WW = [0 0.4470 0.7410]; % orange
C_MF_WW_LAP = [0 0 0]; % black
C_SP_CF = [0.6350 0.0780 0.1840]; % red
C_SP_WW = [0.6350 0.0780 0.1840];  % teal/green

%% ---- Series masks ----
% Sparse-matrix baseline rows in the sheet: 'sparse matrix (lu)' = factor L once with
% sparse LU (current code); 'sparse matrix' = older runs that formed H = C*(L\B) explicitly.
SPARSE_METHOD = 'sparse matrix (lu)';
idx_mf_cf = strcmp(T.MatrixFree_sparseMatrix,'matrix free') & strcmp(T.Domain,'Channel flow');
idx_mf_ww = strcmp(T.MatrixFree_sparseMatrix,'matrix free') & strcmp(T.Domain,'Wavy wall');
idx_sp_cf = strcmp(T.MatrixFree_sparseMatrix,'sparse matrix') & strcmp(T.Domain,'Channel flow');
idx_sp_ww = strcmp(T.MatrixFree_sparseMatrix,SPARSE_METHOD) & strcmp(T.Domain,'Wavy wall');
idx_mf_ww_lap = strcmp(T.MatrixFree_sparseMatrix,'laplacian') & strcmp(T.Domain,'Wavy wall');
 
%% ---- Figure/axes ----
fig = figure('Units','inches','Position',[1 1 16.53 8.7],'Color','w');
ax = axes(fig); hold(ax,'on'); box(ax,'on');
 
% % % Sparse matrix -- channel flow: filled triangle, dashed line
% % h_sp_cf = loglog(ax, T.N(idx_sp_cf), T.CPU_sec_(idx_sp_cf), '^-', ...
% %     'Color', C_SP_CF, 'MarkerFaceColor', C_SP_CF, 'MarkerEdgeColor', C_SP_CF, ...
% %     'LineWidth', LW, 'MarkerSize', MS);
% %  
% % % Matrix-free -- channel flow: filled circle, solid line
% % h_mf_cf = loglog(ax, T.N(idx_mf_cf), T.CPU_sec_(idx_mf_cf), 'o-', ...
% %     'Color', C_MF_CF, 'MarkerFaceColor', C_MF_CF, 'MarkerEdgeColor', C_MF_CF, ...
% %     'LineWidth', LW, 'MarkerSize', MS);
 
% Sparse matrix -- wavy wall: star, dashed line
h_sp_ww = loglog(ax, T.N(idx_sp_ww), T.CPU_sec_(idx_sp_ww), '*--', ...
    'Color', C_SP_WW, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', C_SP_WW, ...
    'LineWidth', LW, 'MarkerSize', MS);
 
% Matrix-freeresolvent preconditioner -- wavy wall: open square, dashed line
h_mf_ww = loglog(ax, T.N(idx_mf_ww), T.CPU_sec_(idx_mf_ww), 's--', ...
    'Color', C_MF_WW, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', C_MF_WW, ...
    'LineWidth', LW, 'MarkerSize', MS);
 
% Matrix-free laplacian preconditioner -- wavy wall: open square, dashed line
h_mf_ww_lap = loglog(ax, T.N(idx_mf_ww_lap), T.CPU_sec_(idx_mf_ww_lap), '^--', ...
    'Color', C_MF_WW_LAP, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', C_MF_WW_LAP, ...
    'LineWidth', LW, 'MarkerSize', MS);
 
%% ---- Axes formatting ----
set(ax, 'XScale', 'log', 'YScale', 'log');
grid(ax, 'on');
ax.GridLineStyle = '-';   ax.GridAlpha = 0.25;
ax.MinorGridLineStyle = ':'; ax.MinorGridAlpha = 0.15;
ax.FontName  = FONT;
ax.FontSize  = FS_TICK;
ax.LineWidth = 1.6;
 
allN   = T.N;
allCPU = T.CPU_sec_;
xt = 10.^(floor(log10(min(allN))):ceil(log10(max(allN))));
yt = 10.^(floor(log10(min(allCPU))):ceil(log10(max(allCPU))));
set(ax, 'XTick', xt, 'YTick', yt);
% Keep the markers at the ends of the plotted series inside the axes box.
xd = [h_sp_ww.XData h_mf_ww.XData h_mf_ww_lap.XData];
yd = [h_sp_ww.YData h_mf_ww.YData h_mf_ww_lap.YData];
xlim(ax, [min(xd)/1.15, ax.XLim(2)]);
ylim(ax, [ax.YLim(1), max(yd)*2.2]);

xlabel(ax, 'N (grid size)', 'FontSize', FS_LABEL, 'FontWeight', 'bold', 'FontName', FONT);
ylabel(ax, 'CPU time (s)', 'FontSize', FS_LABEL, 'FontWeight', 'bold', 'FontName', FONT);
 
% legend(ax, [h_sp_cf h_mf_cf h_sp_ww h_mf_ww], ...
%     {'Sparse matrix - channel flow', 'Matrix-free - channel flow', ...
%      'Sparse matrix - wavy wall',    'Matrix-free - wavy wall'}, ...
%     'Location', 'southeast', 'FontSize', FS_LEG, 'FontName', FONT, 'Box', 'off');

legend(ax, [h_sp_ww h_mf_ww h_mf_ww_lap], ...
    {'Sparse-matrix (LU)',    'Matrix-free', 'Matrix-free (Laplacian)'}, ...
    'Location', 'southeast', 'FontSize', FS_LEG, 'FontName', FONT, 'Box', 'off');

%% ---- Export (raster for slides/preview, vector for LaTeX) ----
exportgraphics(fig, 'figure 6b.png', 'Resolution', 300);
%exportgraphics(fig, 'cpu_time_vs_N_paper.pdf', 'ContentType', 'vector');