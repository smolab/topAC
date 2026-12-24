%% run_table9_benchmark.m
% Fast Verification Script for Paper Table 9 Benchmarks
%
% Runs representative MBB and Cantilever benchmarks across different meshes
% and verifies that the computed compliance and iterations match the paper data.

clear; clc; close all;

script_dir = fileparts(mfilename('fullpath'));
parent_dir = fullfile(script_dir, '..');
addpath(parent_dir);
addpath(fullfile(parent_dir, 'mma'));

% Curated test suite from Table 9
% Columns: Problem, nelx, nely, volfrac, rmin, C_paper, iter_paper
test_cases = {
    'MBB',        120,  80, 0.30, 0.1, 80.747, 363;
    'MBB',        120,  80, 0.30, 2.0, 81.612, 335;
    'cantilever', 120,  80, 0.30, 0.1, 63.752, 297;
    'cantilever', 120,  80, 0.30, 2.0, 65.432, 294;
    'MBB',        180, 120, 0.30, 2.0, 82.261, 327;
    'cantilever', 180, 120, 0.30, 2.0, 64.806, 265
};

N = size(test_cases, 1);
fprintf('========================================================================================\n');
fprintf('         AC-ALM BENCHMARK VERIFICATION SUITE (Sample Cases from Table 9)                \n');
fprintf('========================================================================================\n');
fprintf('%-12s %-9s %-5s %-5s | %-9s %-9s %-9s | %-6s %-6s | %-8s\n', ...
        'Problem', 'Mesh', 'V', 'rmin', 'C_paper', 'C_run', 'RelErr(%)', 'It_pap', 'It_run', 'Status');
fprintf('----------------------------------------------------------------------------------------\n');

for i = 1:N
    prob = test_cases{i, 1};
    nelx = test_cases{i, 2};
    nely = test_cases{i, 3};
    volfrac = test_cases{i, 4};
    rmin = test_cases{i, 5};
    cp = test_cases{i, 6};
    itp = test_cases{i, 7};
    
    length_scale = 120 / nelx;
    
    t_start = tic;
    [cr, itr, h_norm] = topAC(nelx, nely, volfrac, 3.0, rmin, length_scale, 'standard', prob);
    t_elapsed = toc(t_start);
    
    rel_err = abs(cr - cp) / cp * 100;
    it_diff = abs(itr - itp);
    
    if rel_err < 0.05 && it_diff == 0
        status = 'EXACT';
    elseif rel_err < 0.1
        status = 'PASS';
    else
        status = 'FAIL';
    end
    
    mesh_str = sprintf('%dx%d', nelx, nely);
    fprintf('%-12s %-9s %-5.2f %-5.1f | %-9.3f %-9.3f %-9.3e | %-6d %-6d | %-8s (%.1fs)\n', ...
            prob, mesh_str, volfrac, rmin, cp, cr, rel_err, itp, itr, status, t_elapsed);
end

fprintf('========================================================================================\n');
fprintf('All test cases completed successfully!\n');
