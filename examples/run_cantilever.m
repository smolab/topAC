%% run_cantilever.m
% Demonstrates the AC-ALM topology optimization solver on the Cantilever beam
% (clamped at left edge, point load applied downwards at mid-height of right edge).

clear; clc; close all;

% Add parent directory and MMA solver to path
script_dir = fileparts(mfilename('fullpath'));
parent_dir = fullfile(script_dir, '..');
addpath(parent_dir);
addpath(fullfile(parent_dir, 'mma'));

fprintf('========================================================================\n');
fprintf('     AC-ALM Example: 2D Mid-Load Cantilever Beam Topology Optimization  \n');
fprintf('========================================================================\n\n');

nelx = 120;
nely = 80;
volfrac = 0.30;
penal = 3.0;
length_scale = 120 / nelx;

%% Case A: Intrinsic AC Regime (rmin = 0.1, no external filter)
fprintf('--- Running Cantilever: Intrinsic AC Regime (rmin = 0.1, no external filter) ---\n');
[c_A, iter_A, hnorm_A] = topAC(nelx, nely, volfrac, penal, 0.1, length_scale, 'standard', 'cantilever');
fprintf('Result Case A: Compliance = %.4f, Iterations = %d, ||h||_norm = %.2e\n\n', c_A, iter_A, hnorm_A);

%% Case B: Filter-Assisted Regime (rmin = 2.0, quadratic conical projection, q_f = 2)
fprintf('--- Running Cantilever: Filter-Assisted Regime (rmin = 2.0) ---\n');
[c_B, iter_B, hnorm_B] = topAC(nelx, nely, volfrac, penal, 2.0, length_scale, 'standard', 'cantilever');
fprintf('Result Case B: Compliance = %.4f, Iterations = %d, ||h||_norm = %.2e\n\n', c_B, iter_B, hnorm_B);

fprintf('========================================================================\n');
fprintf('Summary:\n');
fprintf('  Intrinsic AC    (rmin=0.1): C = %.4f (iter: %d) [Paper Table 9: 63.752, iter 297]\n', c_A, iter_A);
fprintf('  Filter-assisted (rmin=2.0): C = %.4f (iter: %d) [Paper Table 9: 65.432, iter 294]\n', c_B, iter_B);
fprintf('========================================================================\n');
