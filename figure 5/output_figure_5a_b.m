%% postprocess_resolvent_wavywall.m
clearvars; close all; clc;

% %% ========================= USER INPUTS ==================================
folderpath = './'
cd(folderpath)

% Results file produced by the resolvent run
%results_file = 'resolvent_results_matrixfree_NxNy116.mat';

% Output folder
out_dir = 'output_figure_5a_b';

% results_file = 'resolvent_results_matrixfree_NxNy120.mat';
% S = load(results_file);
% 
% %% Required variables check
% required = {'U_mf','S_mf','V_mf','params','sigma_mf'};
% for k = 1:numel(required)
%     if ~isfield(S, required{k})
%         error('Missing variable "%s" in %s', required{k}, results_file);
%     end
% end
% 
% U_mf = S.U_mf;
% S_mf = S.S_mf;
% V_mf = S.V_mf;
% params = S.params;
% sigma_mf = S.sigma_mf;

Nx = 120;
Ny = 120;
N = Nx*Ny;

Re = 500;
Lx = 2.4
% Output folder
out_dir = 'output_figure_5a_b';

if ~exist(out_dir,'dir')
    mkdir(out_dir);
end

% Plot controls
plot_log_scale = true;
colormap_choice = bluewhitered(256);

% Font size for the 2D plots
big_fontsize = 52;
axis_tick_fontsize = 60;
axis_label_fontsize = 64;
colorbar_tick_fontsize = 60;

% Solid-region display
solid_color = [0.30 0.30 0.30];
solid_boundary_color = 'k';
solid_boundary_linewidth = 2.0;

epsilon = 0.12;

fname = sprintf( ...
    'mask_smooth_wavywall_Re%d_%dx%d_epsilon_%.2f.mat', ...
    Re,Ny,Nx,epsilon);

load(fullfile(fname));

solid_mask = (mask_smooth == Re);

% % --- singular values ---
% singvals = diag(S_mf);
% nsv = numel(singvals);
% 
% % Plot singular values
% fig = figure('Visible','off');
% if plot_log_scale
%     semilogy(1:nsv, singvals, 'o-', 'LineWidth', 1.5);
% else
%     plot(1:nsv, singvals, 'o-', 'LineWidth', 1.5);
% end
% xlabel('singular value index'); ylabel('\sigma'); grid on;
% title('Singular values (matrix-free)');
% saveas(fig, fullfile(out_dir,'singular_values.png'));
% saveas(fig, fullfile(out_dir,'singular_values.fig'));
% close(fig);
% 
% % --- reshape left singular vector (response) and right singular vector (forcing) ---
% % ordering in code: [u; v; w] each of length N (Ny*Nx)
% Uvec = U_mf(:,1).*params.w_all.^(-1/2);
% Vvec = V_mf(:,1).*params.w_all.^(-1/2);
% 
% 
% u_resp = reshape(Uvec(1:N), Ny, Nx);
% v_resp = reshape(Uvec(N+1:2*N), Ny, Nx);
% w_resp = reshape(Uvec(2*N+1:3*N), Ny, Nx);
% 
% u_forc = reshape(Vvec(1:N), Ny, Nx);
% v_forc = reshape(Vvec(N+1:2*N), Ny, Nx);
% w_forc = reshape(Vvec(2*N+1:3*N), Ny, Nx);
% 
% % compute absolute magnitudes (kept for the wall-normal profile/slice
% % plots below, and for the energy-norm summary -- magnitude is the
% % right quantity there, it's only the 2D colorbar plots that needed
% % signed data instead).
% abs_u_resp = abs(u_resp);
% abs_v_resp = abs(v_resp);
% abs_w_resp = abs(w_resp);
% 
% abs_u_forc = abs(u_forc);
% abs_v_forc = abs(v_forc);
% abs_w_forc = abs(w_forc);
% 
% 
% real_u_resp = real(u_resp);
% real_v_resp = real(v_resp);
% real_w_resp = real(w_resp);
% 
% real_u_forc = real(u_forc);
% real_v_forc = real(v_forc);
% real_w_forc = real(w_forc);
% 
% y = params.cheb_y;            % cheb points in [-1,1] (size Ny)
% % build x vector consistent with fourdif scaling (0..Lx)
% x = linspace(0, Lx, Nx+1); x = x(1:end-1);  % Nx points periodic

% save('real_u_forc.mat', 'real_u_forc');
% save('real_v_forc.mat', 'real_v_forc');
% save('real_w_forc.mat', 'real_w_forc');
% save('real_u_resp.mat', 'real_u_resp');
% save('real_v_resp.mat', 'real_v_resp');
% save('real_w_resp.mat', 'real_w_resp');
% save('sigma_mf.mat', 'sigma_mf');
% 
% save('y.mat', 'y');
% save('x.mat', 'x');

load('real_u_forc.mat');
load('real_v_forc.mat');
load('real_w_forc.mat');
load('real_u_resp.mat');
load('real_v_resp.mat');
load('real_w_resp.mat');
load('sigma_mf.mat');
load('y.mat');
load('x.mat');

% %% ========================= OUTPUT FOLDER ================================
% %out_dir = fullfile(out_dir);
% 
%% ========================= COORDINATES ==================================
% y = params.cheb_y;
% x = params.x;
%x = x(:).';
%y = y(:);

Lx = 2.4;
y0 = 1;
A1 = epsilon;
A2 = epsilon;

%% ------------------------------------------------------------------------
% Wavy-wall curves on the same x-grid as the contour plots
x_wall  = x(:).';
y1_wall = -y0 - A1*sin(2*pi/Lx*x_wall);
y2_wall =  y0 + A2*sin(2*pi/Lx*x_wall);
%% ------------------------------------------------------------------------
y_axis_limit = 1.20;

%% ========================= RESPONSE PLOTS ===============================
comp_names = {'u','v','w'};
resp_cells = {real_u_resp,real_v_resp,real_w_resp};

for k = 1:3

    field_plot = resp_cells{k};

%     fig = figure( ...
%         'Visible','off', ...
%         'Units','pixels', ...
%         'Position',[100 100 1900 1300]); % 100 100 1350 1000

fig = figure( ...
        'Visible','off', ...
        'Units','pixels', ...
        'Position',[100 100 1350 1000]); % 

    contourf(x,y,field_plot,40);
    axis xy;
    hold on;

    ylim(gca,[-y_axis_limit,y_axis_limit]);

    clim_val = max(abs(field_plot(:)));
    %clim_val = 0.115;
    ax = gca;

    clim(ax,[-clim_val,clim_val]);

    cb = colorbar;
    cb.Ticks = linspace(-clim_val,clim_val,7);
    cb.TickLabels = strip_zeros(compose('%.3f',cb.Ticks));

    colormap(ax,bluewhitered(256));

    % Cover the regions below and above the wavy walls
    fill_patch_wavywall(x_wall,y1_wall,y2_wall,solid_color);

    % Plot the wall boundaries
    plot(x_wall,y1_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    plot(x_wall,y2_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    % Domain limits
    xlim(ax,[0 Lx]);
    ylim(ax,[min(y) max(y)]);

    % Same tick layout as wavy-wall plots
    ax.XTick = linspace(0,Lx,4);      % 4 x-ticks including 0 and Lx
    ax.YTick = linspace(min(y),max(y),5);    % 5 y-ticks including top/bottom

    ax.XTickLabel = strip_zeros(compose('%.1f',ax.XTick));
    ax.YTickLabel = strip_zeros(compose('%.1f',ax.YTick));
    ax.XTickLabelRotation = 0;

    set(ax,'FontSize',axis_tick_fontsize);
    set(cb,'FontSize',colorbar_tick_fontsize);
    xlabel(ax,'x','FontSize',axis_label_fontsize);
    ylabel(ax,'y','FontSize',axis_label_fontsize);

    %set(gca,'Position',[0.22 0.20 0.46 0.58]);
    set(gca,'Position',[0.22 0.28 0.46 0.50]);

    daspect([1 1 1]);
    set(fig,'PaperPositionMode','auto');

    exportgraphics(fig, ...
    fullfile(out_dir,sprintf('resp_%s_2D_mf_ww.png',comp_names{k})), ...
    'Resolution',300);

%     print(fig, ...
%         fullfile(out_dir,sprintf('resp_%s_2D_mf',comp_names{k})), ...
%         '-dpng','-r300');

%     saveas(fig, ...
%         fullfile(out_dir,sprintf('resp_%s_2D_mf_ww.fig',comp_names{k})));
    close(fig);
end

%% ========================= FORCING PLOTS ================================
forc_cells = {real_u_forc,real_v_forc,real_w_forc};

for k = 1:3

    field_plot = forc_cells{k};

%     fig = figure( ...
%         'Visible','off', ...
%         'Units','pixels', ...
%         'Position',[100 100 1900 1300]);

fig = figure( ...
        'Visible','off', ...
        'Units','pixels', ...
        'Position',[100 100 1350 1000]);

    contourf(x,y,field_plot,40);
    axis xy;
    hold on;

    % Set ylim BEFORE fill_patch_wavywall runs -- same reason as the
    % response loop above.
    ylim(gca,[-y_axis_limit,y_axis_limit]);

    clim_val = max(abs(field_plot(:)));
    %clim_val = 0.159;
    ax = gca;

    % --- Same ordering/style as the response loop above. ---
    clim(ax,[-clim_val,clim_val]);

    cb = colorbar;
    cb.Ticks = linspace(-clim_val,clim_val,7);
    cb.TickLabels = strip_zeros(compose('%.3f',cb.Ticks));

    colormap(ax,bluewhitered(256));

    % Cover the regions below and above the wavy walls
    fill_patch_wavywall(x_wall,y1_wall,y2_wall,solid_color);

    % Plot the wall boundaries
    plot(x_wall,y1_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    plot(x_wall,y2_wall,solid_boundary_color, ...
        'LineWidth',solid_boundary_linewidth);

    % Domain limits
    xlim(ax,[0 Lx]);
    ylim(ax,[min(y) max(y)]);

    % Same tick layout as wavy-wall plots
    ax.XTick = linspace(0,Lx,4);      % 4 x-ticks including 0 and Lx
    ax.YTick = linspace(min(y),max(y),5);    % 5 y-ticks including top/bottom

    ax.XTickLabel = strip_zeros(compose('%.1f',ax.XTick));
    ax.YTickLabel = strip_zeros(compose('%.1f',ax.YTick));
    ax.XTickLabelRotation = 0;

    set(ax,'FontSize',axis_tick_fontsize);
    set(cb,'FontSize',colorbar_tick_fontsize);

    xlabel(ax,'x','FontSize',axis_label_fontsize);
    ylabel(ax,'y','FontSize',axis_label_fontsize);

    %set(gca,'Position',[0.22 0.20 0.46 0.58]);
     set(gca,'Position',[0.22 0.28 0.46 0.50]);

    %xlabel('x');
    %ylabel('y');

    daspect([1 1 1]);
    set(fig,'PaperPositionMode','auto');

%     print(fig, ...
%         fullfile(out_dir,sprintf('forc_%s_2D_mf',comp_names{k})), ...
%         '-dpng','-r300');
    
      exportgraphics(fig, ...
          fullfile(out_dir,sprintf('forc_%s_2D_mf_ww.png',comp_names{k})), ...
            'Resolution',300);

%     saveas(fig, ...
%         fullfile(out_dir,sprintf('forc_%s_2D_mf_ww.fig',comp_names{k})));

    close(fig);
end

%% ========================= CSV OUTPUT ===================================
writematrix(real_u_resp,fullfile(out_dir,'real_u_resp_mf.csv'));
writematrix(real_u_forc,fullfile(out_dir,'real_u_forc_mf.csv'));
writematrix(real_v_resp,fullfile(out_dir,'real_v_resp_mf.csv'));
writematrix(real_v_forc,fullfile(out_dir,'real_v_forc_mf.csv'));
writematrix(real_w_resp,fullfile(out_dir,'real_w_resp_mf.csv'));
writematrix(real_w_forc,fullfile(out_dir,'real_w_forc_mf.csv'));
fprintf('Postprocessing complete. Outputs saved in "%s"\n',out_dir);

%% ========================= LOCAL FUNCTION ===============================
function fill_patch_wavywall(x_wall,y1_wall,y2_wall,solid_color)

ax = gca;
hold(ax,'on');

ymin = ax.YLim(1);
ymax = ax.YLim(2);

xcol = x_wall(:);
y1 = y1_wall(:);
y2 = y2_wall(:);

% Region below the bottom wall
xb = [xcol; flipud(xcol)];
yb = [y1; ymin*ones(size(xcol))];

patch(xb,yb,solid_color, ...
    'EdgeColor','none', ...
    'FaceAlpha',1.0, ...
    'Parent',ax);

% Region above the top wall
xt = [xcol; flipud(xcol)];
yt = [ymax*ones(size(xcol)); flipud(y2)];

patch(xt,yt,solid_color, ...
    'EdgeColor','none', ...
    'FaceAlpha',1.0, ...
    'Parent',ax);

end

%% ========================= LOCAL FUNCTION ===============================
% Copied from the input-output postprocessing script so tick labels
% look identical across all three postprocessing scripts: strips
% trailing zeros so "0.100" becomes "0.1" while multi-digit values
% keep their needed precision.
function out = strip_zeros(lbls)
out = cellstr(lbls);
for k = 1:numel(out)
    s = out{k};
    s = regexprep(s,'(\.\d*?)0+$','$1');  % drop trailing zeros
    s = regexprep(s,'\.$','');            % drop trailing dot
    out{k} = s;
end
end