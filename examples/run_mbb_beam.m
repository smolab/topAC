%% run_mbb_beam.m
% Demonstrates the AC-ALM topology optimization solver on the classic MBB beam.
% Compares the intrinsic self-organizing regime (rmin = 0.1) against the standard
% filtered regime (rmin = 2.0).

clear; clc; close all;

% Add parent directory and MMA solver to path
script_dir = fileparts(mfilename('fullpath'));
parent_dir = fullfile(script_dir, '..');
addpath(parent_dir);
addpath(fullfile(parent_dir, 'mma'));

fprintf('========================================================================\n');
fprintf('     AC-ALM Example: 2D Half-MBB Beam Topology Optimization             \n');
fprintf('========================================================================\n\n');

nelx = 120;
nely = 80;
volfrac = 0.30;
penal = 3.0;
length_scale = 120 / nelx; % domain length fixed at Lx = 120

%% Case A: Intrinsic Self-Organizing Regime (rmin = 0.1)
% In this regime, the interface width is governed purely by the phase-field
% energy (epsilon/sqrt(beta)), without any artificial filtering.
fprintf('--- Running Case A: Intrinsic Self-Organizing Regime (rmin = 0.1) ---\n');
[c_A, iter_A, hnorm_A] = topAC(nelx, nely, volfrac, penal, 0.1, length_scale, 'standard', 'MBB');
fprintf('Result Case A: Compliance = %.4f, Iterations = %d, ||h||_M = %.2e\n\n', c_A, iter_A, hnorm_A);

%% Case B: Filtered Baseline Regime (rmin = 2.0)
% In this regime, a standard density filter is applied in addition to the AC physics.
fprintf('--- Running Case B: Filtered Regime (rmin = 2.0) ---\n');
[c_B, iter_B, hnorm_B] = topAC(nelx, nely, volfrac, penal, 2.0, length_scale, 'standard', 'MBB');
fprintf('Result Case B: Compliance = %.4f, Iterations = %d, ||h||_M = %.2e\n\n', c_B, iter_B, hnorm_B);

fprintf('========================================================================\n');
fprintf('Summary:\n');
fprintf('  Intrinsic (rmin=0.1): C = %.4f (iter: %d) [Paper Table 9: 80.747, iter 363]\n', c_A, iter_A);
fprintf('  Filtered  (rmin=2.0): C = %.4f (iter: %d) [Paper Table 9: 81.612, iter 335]\n', c_B, iter_B);
fprintf('========================================================================\n');
