function [final_compliance, loop, h_norm, best_phi_phys, phi_elem] = topAC(nelx, nely, volfrac, penal, rmin, length_scale, ac_mode, beam_type)
% topAC: Standalone 2D solver for the AC-ALM topology optimization framework.
%
% Inputs:
%   nelx, nely   - element counts in x and y directions
%   volfrac      - target volume fraction in (0, 1)
%   penal        - SIMP stiffness penalization exponent (typically 3.0)
%   rmin         - physical filter radius:
%                  rmin <= (sqrt(2)/2)*length_scale (e.g., 0.1):
%                    Intrinsic AC regime (corner-node averaging, no external filter)
%                  rmin >  (sqrt(2)/2)*length_scale (e.g., 2.0):
%                    Filter-assisted regime (quadratic conical projection, q_f = 2)
%   length_scale - physical element size Delta x (default: 1.0)
%   ac_mode      - 'standard' (full AC-ALM, default) or 'zero' (SIMP baseline)
%   beam_type    - 'MBB' (default, half MBB beam) or 'cantilever'
%                  (left edge clamped, point load at mid-right)
%
% Outputs:
%   final_compliance - converged continuous structural compliance J
%   loop             - number of iterations to convergence
%   h_norm           - final normalized Euclidean AC residual norm
%   best_phi_phys    - converged nodal design field, size (nely+1) x (nelx+1)
%   phi_elem         - converged element density field, size nely x nelx
%
% Example usage:
%   topAC(120,  80, 0.30, 3.0, 0.1, 1.0, 'standard', 'MBB');
%   topAC(180, 120, 0.30, 3.0, 2.0, 120/180, 'standard', 'cantilever');
%
% Reference:
%   Run Du, Xuan Xiao, Wenming Cheng, Zeqiang Zhang (2026).
%   "Allen--Cahn Residual-Constrained Topology Optimization via an Augmented
%   Lagrangian Method", Engineering with Computers.
%   GitHub: https://github.com/smolab/topAC
%
% Authors: Run Du, Xuan Xiao
% Copyright (C) 2026 Run Du, Xuan Xiao
%
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU Affero General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU Affero General Public License for more details.
%
% You should have received a copy of the GNU Affero General Public License
% along with this program (see LICENSE). If not, see <https://www.gnu.org/licenses/>.
%
% Notice on Patent Rights & Commercial Licensing:
% The underlying AC-ALM formulation and numerical methods are protected under
% pending patent application CN202611186972.3. Commercial exploitation, proprietary
% CAE integration, and closed-source industrial use require a separate commercial
% license. Inquiries: rdu@swjtu.edu.cn.

%% locate bundled MMA solver (GPLv3, see mma/COPYING and README)
addpath(fullfile(fileparts(mfilename('fullpath')), 'mma'));

%% start timing
tic;
if nargin < 6 || isempty(length_scale)
    length_scale = 1;
end
if nargin < 7 || isempty(ac_mode)
    ac_mode = 'standard'; % 'zero', 'standard'
end
if nargin < 8 || isempty(beam_type)
    beam_type = 'MBB'; % 'MBB', 'cantilever'
end

%% 0. PARAMETER INITIALIZATION
fprintf('Initializing parameters...\n');
use_ac_constraint = ~strcmpi(ac_mode, 'zero');

Lx = nelx * length_scale;
Ly = nely * length_scale;
element_area = (Lx / nelx) * (Ly / nely);
element_size = sqrt(element_area);
fprintf('Physical size: Lx=%.2f, Ly=%.2f (scale=%.2f)\n', Lx, Ly, length_scale);
rmin_elem = rmin / length_scale;

E0 = 1.0; Emin = 1e-9; nu = 0.3;

max_iter = 500;
rho_g = 1.5;
rho_h = 0.1;
lambda_h = zeros(nely+1, nelx+1);

h_scale = length_scale;
epsilon = 0.175 * sqrt(h_scale);
beta_dw = 0.065 * h_scale;
if use_ac_constraint
    ac_gauss = setup_ac_gauss_q4(nelx, nely, element_size, element_size, 3);
else
    ac_gauss = [];
end

move = 1;
move_min_late = 0.02;
mma_asyinit = 0.5;
mma_albefa = 0.1;
mma_refine_iter = 100;
mma_albefa_late = 0.22;

tol_phi = 1e-2;
tol_g   = 2e-3;
tol_h   = 5e-5 * h_scale^3;
tol_h_max = 2e-6 * h_scale^3;
tol_obj = 1e-3;

%% 1. FEA PREPARATION
fprintf('Preparing FEA model...\n');
A11 = [12  3 -6 -3;  3 12  3  0; -6  3 12 -3; -3  0 -3 12];
A12 = [-6 -3  0  3; -3 -6 -3 -6;  0 -3 -6  3;  3 -6  3 -6];
B11 = [-4  3 -2  9;  3 -4 -9  4; -2 -9 -4 -3;  9  4 -3 -4];
B12 = [ 2 -3  4 -9; -3  2  9 -2;  4  9  2  3; -9 -2  3  2];
KE = 1/(1-nu^2)/24 * ([A11 A12; A12' A11] + nu*[B11 B12; B12' B11]);

nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
edofVec = reshape(2*nodenrs(1:end-1,1:end-1)+1, nelx*nely, 1);
edofMat = repmat(edofVec,1,8) + repmat([0 1 2*nely+[2 3 0 1] -2 -1], nelx*nely, 1);
iK = reshape(kron(edofMat, ones(8,1))', 64*nelx*nely, 1);
jK = reshape(kron(edofMat, ones(1,8))', 64*nelx*nely, 1);

total_dofs = 2*(nely+1)*(nelx+1);
[alldofs, freedofs, fixeddofs, F] = setupBoundaryConditions(nely, nelx, beam_type);

%% 2. FILTER PREPARATION (projection)
fprintf('Preparing projection...\n');
proj_p = 2;
use_proj = rmin_elem > 0.707;
if use_proj
    proj_r = ceil(rmin_elem);
    [dy_grid, dx_grid] = meshgrid(-proj_r:proj_r, -proj_r:proj_r);
    dist = sqrt((dx_grid - 0.5).^2 + (dy_grid - 0.5).^2);
    W = max(0, (rmin_elem - dist) / rmin_elem) .^ proj_p;
    mask = W > 0;
    proj_offsets = [dy_grid(mask), dx_grid(mask)];
    proj_weights = W(mask);
    if isempty(proj_weights)
        use_proj = false;
    else
        Hs_elem = zeros(nely, nelx);
        for k = 1:numel(proj_weights)
            dy_k = proj_offsets(k, 1); dx_k = proj_offsets(k, 2); w = proj_weights(k);
            y_start = max(1, 1 - dy_k); y_end = min(nely, (nely + 1) - dy_k);
            x_start = max(1, 1 - dx_k); x_end = min(nelx, (nelx + 1) - dx_k);
            Hs_elem(y_start:y_end, x_start:x_end) = Hs_elem(y_start:y_end, x_start:x_end) + w;
        end
    end
end
if ~use_proj
    proj_offsets = zeros(0, 2);
    proj_weights = zeros(0, 1);
    Hs_elem = ones(nely, nelx);
end

%% 3. INITIALIZATION (identical)
fprintf('Initializing design variables and multipliers...\n');
phi = repmat(volfrac, nely+1, nelx+1);
phi_phys = phi;
num_design_vars = (nelx+1) * (nely+1);
xmin = zeros(num_design_vars, 1);
xmax = ones(num_design_vars, 1);
active_nodal_idx = (1:num_design_vars)'; % all nodes active for MBB
n_active = length(active_nodal_idx);
mma_xold1 = phi(active_nodal_idx);
mma_xold2 = mma_xold1;
mma_low = xmin(active_nodal_idx);
mma_upp = xmax(active_nodal_idx);

grad_V_elem = ones(nely, nelx) * element_area;
if use_proj
    vol_constraint_grad = zeros(nely+1, nelx+1);
    for k = 1:numel(proj_weights)
        dy_k = proj_offsets(k, 1); dx_k = proj_offsets(k, 2); w = proj_weights(k);
        y_start = max(1, 1 - dy_k); y_end = min(nely, (nely + 1) - dy_k);
        x_start = max(1, 1 - dx_k); x_end = min(nelx, (nelx + 1) - dx_k);
        vol_constraint_grad((y_start:y_end) + dy_k, (x_start:x_end) + dx_k) = ...
            vol_constraint_grad((y_start:y_end) + dy_k, (x_start:x_end) + dx_k) + ...
            (w ./ Hs_elem(y_start:y_end, x_start:x_end)) .* grad_V_elem(y_start:y_end, x_start:x_end);
    end
else
    vol_constraint_grad = conv2(grad_V_elem, [1 1; 1 1]/4, 'full');
end
active_area = sum(grad_V_elem(:));
total_area = active_area;
tol_h_star = tol_h * sqrt(total_area) / (beta_dw * element_area);
vol_constraint_grad_vec = vol_constraint_grad(:) / total_area;
vol_vector = vol_constraint_grad(:);

% Initial projection to elements
if use_proj
    phi_elem = zeros(nely, nelx);
    for k = 1:numel(proj_weights)
        dy_k = proj_offsets(k, 1); dx_k = proj_offsets(k, 2); w = proj_weights(k);
        y_start = max(1, 1 - dy_k); y_end = min(nely, (nely + 1) - dy_k);
        x_start = max(1, 1 - dx_k); x_end = min(nelx, (nelx + 1) - dx_k);
        phi_elem(y_start:y_end, x_start:x_end) = phi_elem(y_start:y_end, x_start:x_end) + ...
            w * phi_phys((y_start:y_end) + dy_k, (x_start:x_end) + dx_k);
    end
    phi_elem = phi_elem ./ Hs_elem;
else
    phi_elem = conv2(phi_phys, [1 1; 1 1]/4, 'valid');
end

loop = 0; change = 1;
change_prev = inf;
min_compliance = inf;
g_hist = []; h_hist = []; h_max_hist = []; compliance_hist = [];
best_phi_phys = phi_phys; best_time = 0; best_iter = 0;
iter_since_improvement = 0;

%% 4. AUGMENTED LAGRANGIAN OPTIMIZATION LOOP
fprintf('Starting Augmented Lagrangian optimization loop...\n');
compliance_old = inf;

while loop < max_iter
    loop = loop + 1;
    phi_old = phi;

    % --- FE Analysis ---
    [E_phi, dE_dphi] = interpolate_material(phi_elem, penal, E0, Emin);
    K = assemble_K(phi_elem, nelx, nely, penal, E0, Emin, KE, iK, jK, total_dofs);
    U = zeros(total_dofs, 1);
    U(freedofs) = K(freedofs, freedofs) \ F(freedofs);
    compliance = F' * U;
    ce = reshape(sum((U(edofMat) * KE) .* U(edofMat), 2), nely, nelx);
    grad_C_elem = -dE_dphi .* ce;

    % --- Sensitivity mapping (projection chain rule) ---
    if use_proj
        grad_C = zeros(nely+1, nelx+1);
        for k = 1:numel(proj_weights)
            dy_k = proj_offsets(k, 1); dx_k = proj_offsets(k, 2); w = proj_weights(k);
            y_start = max(1, 1 - dy_k); y_end = min(nely, (nely + 1) - dy_k);
            x_start = max(1, 1 - dx_k); x_end = min(nelx, (nelx + 1) - dx_k);
            grad_C((y_start:y_end) + dy_k, (x_start:x_end) + dx_k) = ...
                grad_C((y_start:y_end) + dy_k, (x_start:x_end) + dx_k) + ...
                (w ./ Hs_elem(y_start:y_end, x_start:x_end)) .* grad_C_elem(y_start:y_end, x_start:x_end);
        end
    else
        grad_C = conv2(grad_C_elem, [1 1; 1 1]/4, 'full');
    end

    % --- Constraints ---
    current_vol = sum(phi_elem(:) .* (grad_V_elem(:) / element_area) * element_area);
    g = current_vol / active_area - volfrac;
    if use_ac_constraint
        % Mass-weighted ALM gradient (Eq. 20, evaluated via Eq. 23): grad_phi = H^T (lambda_h + rho_h M^-1 h)
        h = compute_AC_residual_gradient_gauss_q4( ...
            phi_phys, zeros(size(phi_phys)), 0, epsilon, beta_dw, ac_gauss, 'standard');
        lambda_eff = lambda_h + rho_h * reshape(h(:) .* ac_gauss.Minv(:), size(lambda_h));
        [h, grad_h_term, mu_ac] = compute_AC_residual_gradient_gauss_q4( ...
            phi_phys, lambda_eff, 0, epsilon, beta_dw, ac_gauss, 'standard');
    else
        h = zeros(nely+1, nelx+1);
        grad_h_term = zeros(nely+1, nelx+1);
        mu_ac = 0;
    end
    h_norm_current = sqrt(sum(h(:).^2) * element_area) / total_area;
    h_max_current = max(abs(h(:))) * element_area / total_area;
    if use_ac_constraint
        h_star_current = sqrt(sum(h(:).^2 .* ac_gauss.Minv(:))) / (beta_dw * sqrt(ac_gauss.area));
    else
        h_star_current = 0;
    end
    delta = 0.05;
    M_gray_current = sum(phi_elem(:) >= delta & phi_elem(:) <= 1-delta) / (nelx * nely);
    vol_display_current = mean(phi_elem(:));

    % --- Gradient assembly ---
    w_h = use_ac_constraint * min(1, 0.05 + 0.06 * loop);
    grad_L_phys = grad_C + w_h * grad_h_term;
    grad_L_filtered = grad_L_phys;

    % --- MMA Update ---
    if use_ac_constraint
        ac_term = sum(lambda_h(:) .* h(:)) + 0.5 * rho_h * sum(h(:).^2 .* ac_gauss.Minv(:));
    else
        ac_term = 0;
    end
    f0val = compliance + w_h * ac_term;

    m = 1;
    fval = g;
    dfdx = vol_constraint_grad_vec(active_nodal_idx)';

    a0 = 1; a = zeros(m,1); c_mma = 1000 * ones(m,1); d_mma = ones(m,1);
    mma_move_param = move; mma_asy_param = mma_asyinit; mma_albefa_param = mma_albefa;
    if loop > mma_refine_iter
        mma_move_param = max(move_min_late, move);
        mma_albefa_param = max(mma_albefa, mma_albefa_late);
    end
    move_param = struct('move', mma_move_param, 'asyinit', mma_asy_param, 'albefa', mma_albefa_param);
    if loop > 10
        c_mma = 10000 * ones(m, 1);
    end

    phi_active = phi(active_nodal_idx);
    df0dx_active = grad_L_filtered(active_nodal_idx);
    xmin_active = xmin(active_nodal_idx);
    xmax_active = xmax(active_nodal_idx);
    [phi_active_new, ~, ~, ~, ~, ~, ~, ~, ~, mma_low, mma_upp] = ...
        mmasub_adaptive(m, n_active, loop, phi_active, xmin_active, xmax_active, ...
                        mma_xold1, mma_xold2, f0val, df0dx_active, fval, dfdx, ...
                        mma_low, mma_upp, a0, a, c_mma, d_mma, move_param);
    mma_xold2 = mma_xold1;
    mma_xold1 = phi_active;
    phi(active_nodal_idx) = phi_active_new;
    phi = max(0.0, min(1.0, phi));

    % --- Filtering / projection back to elements ---
    phi_phys = phi;
    if use_proj
        phi_elem = zeros(nely, nelx);
        for k = 1:numel(proj_weights)
            dy_k = proj_offsets(k, 1); dx_k = proj_offsets(k, 2); w = proj_weights(k);
            y_start = max(1, 1 - dy_k); y_end = min(nely, (nely + 1) - dy_k);
            x_start = max(1, 1 - dx_k); x_end = min(nelx, (nelx + 1) - dx_k);
            phi_elem(y_start:y_end, x_start:x_end) = phi_elem(y_start:y_end, x_start:x_end) + ...
                w * phi_phys((y_start:y_end) + dy_k, (x_start:x_end) + dx_k);
        end
        phi_elem = phi_elem ./ Hs_elem;
    else
        phi_elem = conv2(phi_phys, [1 1; 1 1]/4, 'valid');
    end

    % --- ALM updates & monitoring ---
    g_new = sum(phi_phys(:) .* vol_vector) / active_area - volfrac;
    if use_ac_constraint
        h_new = compute_AC_residual_gradient_gauss_q4( ...
            phi_phys, zeros(size(phi_phys)), 0, epsilon, beta_dw, ac_gauss, 'standard');
    else
        h_new = zeros(nely+1, nelx+1);
    end
    h_norm_new = sqrt(sum(h_new(:).^2) * element_area) / total_area;
    h_max_new = max(abs(h_new(:))) * element_area / total_area;
    if use_ac_constraint
        h_star_new = sqrt(sum(h_new(:).^2 .* ac_gauss.Minv(:))) / (beta_dw * sqrt(ac_gauss.area));
    else
        h_star_new = 0;
    end
    if use_ac_constraint
        lambda_h = lambda_h + rho_h * reshape(h_new(:) .* ac_gauss.Minv(:), size(lambda_h));
    end
    lambda_h_clamped = max(-10, min(10, lambda_h));
    if any(lambda_h_clamped(:) ~= lambda_h(:))
        lambda_h = lambda_h_clamped - sum(lambda_h_clamped(:) .* ac_gauss.mass_vec(:)) / ac_gauss.area;
    else
        lambda_h = lambda_h_clamped;
    end

    if mod(loop, 10) == 0
        growth_rate = 1.0;
        h_error = max(h_norm_new/tol_h, h_max_new/tol_h_max);
        if h_error > 5
            growth_rate = 1.5;
        elseif h_error > 2
            growth_rate = 1.2;
        elseif h_error > 1
            growth_rate = 1.1;
        end
        old_rho_h = rho_h;
        rho_h = min(rho_h * growth_rate, 10);
        fprintf('Intelligent rho_h update (h_norm=%.2e, h_max=%.2e, h_error=%.2e): %.3f -> %.3f (rate=%.2fx)\n', ...
                h_norm_new, h_max_new, h_error, old_rho_h, rho_h, growth_rate);
    end
    if mod(loop, 50) == 0
        rho_g = rho_g * 1.5;
        fprintf('Standard penalty update: rho_g=%.2f\n', rho_g);
    end

    change = max(abs(phi(:) - phi_old(:)));
    if loop > mma_refine_iter && (mod(loop, 5) == 0)
        move = max(tol_phi * 2, move * 0.95);
    end

    h_norm = h_norm_new;
    h_max = h_max_new;
    g_hist(loop) = g;
    h_hist(loop) = h_norm_current;
    h_max_hist(loop) = h_max_current;
    compliance_hist(loop) = compliance;

    iter_report = loop - 1;
    fprintf('It.:%4i | C:%6.3f | Vol:%6.3f(g:%.1e) | AC-Res:%.1e | AC-Res(max):%.1e | mu:%+.2e | gradC:%.1e | gradAC:%.1e | Mgray:%.3f | Move:%.3f | Chg:%.1e\n', ...
            iter_report, compliance, vol_display_current, g, h_norm_current, h_max_current, mu_ac, norm(grad_C), norm(grad_h_term), M_gray_current, move, change);

    obj_change = abs(compliance - compliance_old) / max(1, abs(compliance));
    primary_converged = (change < tol_phi && obj_change < tol_obj) && ...
                        abs(g_new) < tol_g && ...
                        ((h_norm_new < tol_h && h_star_new < tol_h_star) || ~use_ac_constraint) && ...
                        loop >= 30;
    h_stalled = (abs(h_norm_new - h_norm_current) < 0.001 * tol_h) && (loop >= 100);
    if h_stalled && mod(loop, 20) == 0
        fprintf('  [Diagnostic Warning] AC residual progress stalled at iteration %d (h_norm=%.2e, tol=%.2e).\n', loop, h_norm_new, tol_h);
    end

    if loop == max_iter || primary_converged
        min_compliance = compliance;
        best_phi_phys = phi_phys;
        best_time = toc;
        best_iter = loop;
        if primary_converged
            termination_msg = 'Convergence criteria met';
            fprintf('%s.\n', termination_msg);
        else
            termination_msg = 'Maximum iterations reached';
            fprintf('%s.\n', termination_msg);
        end
        break;
    end

    compliance_old = compliance;
    change_prev = change;

    if compliance < min_compliance && loop > 30
        min_compliance = compliance;
        best_phi_phys = phi_phys;
        best_time = toc;
        best_iter = loop;
        iter_since_improvement = 0;
    elseif loop >= 30
        iter_since_improvement = iter_since_improvement + 1;
    end
end

fprintf('\nOptimization finished.\n');

% Re-evaluate the updated final design. The compliance evaluated inside the
% loop belongs to the design before the last MMA update, whereas phi_phys and
% phi_elem now contain the design after that update.
K = assemble_K(phi_elem, nelx, nely, penal, E0, Emin, KE, iK, jK, total_dofs);
U = zeros(total_dofs, 1);
U(freedofs) = K(freedofs, freedofs) \ F(freedofs);
final_compliance = F' * U;

compliance = final_compliance;
min_compliance = final_compliance;
best_phi_phys = phi_phys;
best_time = toc;
best_iter = loop;
if use_ac_constraint
    h_final = compute_AC_residual_gradient_gauss_q4( ...
        phi_phys, zeros(size(phi_phys)), 0, epsilon, beta_dw, ac_gauss, 'standard');
    h_star_final = sqrt(sum(h_final(:).^2 .* ac_gauss.Minv(:))) / (beta_dw * sqrt(ac_gauss.area));
else
    h_final = zeros(nely+1, nelx+1);
    h_star_final = 0;
end
h_norm = sqrt(sum(h_final(:).^2) * element_area) / total_area;
h_max = max(abs(h_final(:))) * element_area / total_area;
compliance_hist(loop+1) = final_compliance;
h_hist(loop+1) = h_norm;
h_max_hist(loop+1) = h_max;
g_hist(loop+1) = g_new;

final_vol_display = mean(phi_elem(:));
M_gray_final = sum(phi_elem(:) >= delta & phi_elem(:) <= 1-delta) / (nelx * nely);

fprintf('\n====================================================================\n');
fprintf('FINAL RESULTS FOR PAPER REPORTING\n');
fprintf('====================================================================\n');
fprintf('  Termination:            %s\n', termination_msg);
fprintf('  Iterations:             %d\n', loop);
fprintf('  Final design index:     %d\n', loop);
fprintf('  Compliance:             %.8f\n', final_compliance);
fprintf('  Volume fraction:        %.6f (target %.6f, g %.2e)\n', final_vol_display, volfrac, g_new);
fprintf('  AC residual (L2, Euclidean):  %.3e\n', h_norm);
fprintf('  AC residual (intrinsic, h*):  %.3e\n', h_star_final);
fprintf('  AC residual (max):            %.3e\n', h_max);
fprintf('  Gray measure M_gray:    %.6f\n', M_gray_final);
fprintf('  Design change:          %.3e\n', change);
fprintf('  Move limit:             %.6f\n', move);
fprintf('====================================================================\n');

%% Save results (consistent naming but simplified)
mat_filename = sprintf('top2d_%s_%dx%d_v%.2f_rmin%.2f_%s_c%.4f.mat', ...
                       lower(beam_type), nelx, nely, volfrac, rmin, datestr(now, 'yyyymmdd'), min_compliance);
png_filename = strrep(mat_filename, '.mat', '.png');

if usejava('desktop')
    fig = figure(2);
else
    fig = figure('Visible', 'off');
end
imagesc(1-best_phi_phys); colormap(gray); caxis([0 1]); axis equal; axis off;
title(['Topology Design (', num2str(nelx), 'x', num2str(nely), ', ', beam_type, ')']);
drawnow;
try
    print(fig, png_filename, '-dpng', '-r300');
catch
end
if ~usejava('desktop')
    close(fig);
end

fprintf('Saved final topology figure to: %s\n', png_filename);
end

%% ===== LOCAL HELPER FUNCTIONS (minimal MBB/FEM only) ======================

function [alldofs, freedofs, fixeddofs, F] = setupBoundaryConditions(nely, nelx, beam_type)
% 'MBB'        : half MBB beam -- left edge roller in x, bottom-right pin in y,
%                point load at top-left (-y).
% 'cantilever' : left edge fully clamped, point load at mid-right (-y).
total_dofs = 2 * (nely + 1) * (nelx + 1);
F = sparse(total_dofs, 1);
nodenrs = reshape(1:(1+nelx)*(1+nely), 1+nely, 1+nelx);
switch lower(beam_type)
    case 'mbb'
        fixed_left_x = 2*nodenrs(:, 1) - 1;
        fixed_bottom_right_y = 2*nodenrs(end, end);
        fixeddofs = union(fixed_left_x, fixed_bottom_right_y);
        load_dof = 2*nodenrs(1, 1); % top-left node, y-direction
        F(load_dof, 1) = 1;
    case {'cantileverm', 'cantilever'}
        fixeddofs = 1:2*(nely+1); % left edge fully clamped
        load_dof = 2*((nelx+1-1)*(nely+1) + round(nely/2) + 1); % mid-right node, y
        F(load_dof, 1) = 1;
    otherwise
        error('Unsupported beam_type: %s (use ''MBB'' or ''cantilever'').', beam_type);
end
alldofs = 1:total_dofs;
freedofs = setdiff(alldofs, fixeddofs);
end

function K = assemble_K(phi_elem, nelx, nely, penal, E0, Emin, KE, iK, jK, total_dofs)
[E_phi, ~] = interpolate_material(phi_elem, penal, E0, Emin);
sK = reshape(KE(:) * E_phi(:)', 64*nelx*nely, 1);
K = sparse(iK, jK, sK, total_dofs, total_dofs);
K = (K + K')/2;
end

function [E, dE_dphi] = interpolate_material(phi_phys, penal, E0, Emin)
% SIMP only
E = Emin + (E0 - Emin) * phi_phys.^penal;
dE_dphi = (E0 - Emin) * penal * phi_phys.^(penal-1);
end

function ac = setup_ac_gauss_q4(nelx, nely, hx, hy, quadrature_order)
% Precompute Q4 quadrature, connectivity, and Laplacian matrix for AC terms.
if nargin < 5 || isempty(quadrature_order), quadrature_order = 3; end
if nargin < 4 || isempty(hy), hy = hx; end
if nargin < 3 || isempty(hx), hx = 1.0; end

[gp, gw] = gauss_rule(quadrature_order);
num_nodes = (nelx+1)*(nely+1);
num_elem = nelx*nely;
nodenrs = reshape(1:num_nodes, nely+1, nelx+1);
edof_vec = reshape(nodenrs(1:end-1, 1:end-1), num_elem, 1);
edof = repmat(edof_vec, 1, 4) + repmat([0, 1, nely+2, nely+1], num_elem, 1);

node_signs = [-1 -1; -1 1; 1 1; 1 -1];
nq = quadrature_order^2;
Nq = zeros(nq, 4);
wdet = zeros(nq, 1);
ke_lap = zeros(4, 4);
J = diag([hx/2, hy/2]);
detJ = det(J);
q = 0;
for i = 1:quadrature_order
    for j = 1:quadrature_order
        q = q + 1;
        xi = gp(i);
        eta = gp(j);
        N = 0.25*(1 + node_signs(:,1)*xi).*(1 + node_signs(:,2)*eta);
        dN_ref = [0.25*node_signs(:,1).*(1 + node_signs(:,2)*eta), ...
                  0.25*node_signs(:,2).*(1 + node_signs(:,1)*xi)]';
        dN_dx = J \ dN_ref;
        weight = gw(i)*gw(j)*detJ;
        Nq(q,:) = N';
        wdet(q) = weight;
        ke_lap = ke_lap + (dN_dx'*dN_dx)*weight;
    end
end

iK = reshape(kron(edof, ones(4,1))', 16*num_elem, 1);
jK = reshape(kron(edof, ones(1,4))', 16*num_elem, 1);
sK = reshape(ke_lap(:)*ones(1,num_elem), 16*num_elem, 1);

% Lumped mass vector m_i = int(N_i) dOmega, used to project the constant
% chemical potential mu out of the AC residual (conserved Allen-Cahn).
mass_e = Nq' * wdet; % 4x1, identical for every element on the uniform mesh
mass_vec = accumarray(edof(:), reshape(repmat(mass_e', num_elem, 1), [], 1), ...
                      [num_nodes, 1]);

ac.edof = edof;
ac.Nq = Nq;
ac.wdet = wdet;
ac.K_lap = sparse(iK, jK, sK, num_nodes, num_nodes);
ac.mass_vec = mass_vec;
ac.M = mass_vec;
ac.Minv = 1 ./ mass_vec;
ac.area = sum(mass_vec);
ac.num_nodes = num_nodes;
ac.num_elem = num_elem;
ac.quadrature_order = quadrature_order;
end

function [h, grad_h_term, mu] = compute_AC_residual_gradient_gauss_q4( ...
    phi, lambda_h, rho_h, epsilon, beta_dw, ac, well_type)
% Variationally consistent Q4 CONSERVED AC residual and adjoint-gradient action.
% The residual enforces the volume-compatible stationarity
%   -eps^2*lap(phi) + W'(phi) = mu,   mu = (1/|Omega|) int W'(phi) dOmega,
% i.e. the constant chemical potential (the Lagrange multiplier of the volume
% constraint) is projected out of the weak residual, so sum(h(:)) = 0 and the
% residual constraint does not compete with the external volume constraint.
if nargin < 7 || isempty(well_type), well_type = 'standard'; end

phi_vec = phi(:);
phi_e = phi_vec(ac.edof);
reaction_e = zeros(ac.num_elem, 4);
Wpp_q = zeros(ac.num_elem, size(ac.Nq,1));

for q = 1:size(ac.Nq,1)
    N = ac.Nq(q,:)';
    phi_q = phi_e*N;
    [Wp, Wpp] = ac_potential_derivatives(phi_q, beta_dw, well_type);
    reaction_e = reaction_e + (Wp*N')*ac.wdet(q);
    Wpp_q(:,q) = Wpp;
end

rW = accumarray(ac.edof(:), reaction_e(:), [ac.num_nodes, 1]);
h_vec = rW + epsilon^2*(ac.K_lap*phi_vec);
% Constant test function: 1'*K_lap = 0, so sum(h_vec) = int W'(phi) dOmega.
mu = sum(h_vec) / ac.area;
h_vec = h_vec - mu*ac.mass_vec;
h = reshape(h_vec, size(phi));

if nargout < 2
    return;
end

z = lambda_h(:) + rho_h * (h_vec .* ac.Minv(:));
z_e = z(ac.edof);
gradient_e = zeros(ac.num_elem, 4);
wpp_mass_e = zeros(ac.num_elem, 4);
for q = 1:size(ac.Nq,1)
    N = ac.Nq(q,:)';
    z_q = z_e*N;
    gradient_e = gradient_e + ((Wpp_q(:,q).*z_q)*N')*ac.wdet(q);
    wpp_mass_e = wpp_mass_e + (Wpp_q(:,q)*N')*ac.wdet(q);
end

reaction_gradient = accumarray(ac.edof(:), gradient_e(:), [ac.num_nodes, 1]);
grad_vec = reaction_gradient + epsilon^2*(ac.K_lap*z);
% Chain rule for mu(phi): dmu/dphi_j = w_j/|Omega|, w_j = int W''(phi) N_j.
% The projected Jacobian is J - mass_vec*(w'/|Omega|); its transpose action:
w_vec = accumarray(ac.edof(:), wpp_mass_e(:), [ac.num_nodes, 1]);
grad_vec = grad_vec - (ac.mass_vec'*z / ac.area) * w_vec;
grad_h_term = reshape(grad_vec, size(phi));
end

function [Wp, Wpp] = ac_potential_derivatives(phi, beta_dw, well_type)
if nargin < 3 || isempty(well_type), well_type = 'standard'; end
switch lower(well_type)
    case 'standard'
        Wp = beta_dw * (2*phi - 6*phi.^2 + 4*phi.^3);
        Wpp = beta_dw * (2 - 12*phi + 12*phi.^2);
    otherwise
        error('Unsupported AC potential type: %s', well_type);
end
end

function [gp, gw] = gauss_rule(order)
switch order
    case 2
        gp = [-1, 1]/sqrt(3);
        gw = [1, 1];
    case 3
        gp = [-sqrt(3/5), 0, sqrt(3/5)];
        gw = [5/9, 8/9, 5/9];
    otherwise
        error('Q4 AC quadrature order must be 2 or 3.');
end
end
