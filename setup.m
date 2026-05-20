% setup.m - Add all function and data directories to the MATLAB path
%
% Run this script once from the repository root directory before
% executing any figure scripts.
%
% Usage:
%   >> cd /path/to/fast-slow-ebm
%   >> setup
%   >> cd figures
%   >> PaperFig1

reporoot = fileparts(mfilename('fullpath'));

% Shared model functions (two-box EBM, forcing, concentration models)
addpath(fullfile(reporoot, 'shared'));

% Data files (emissions, EBM parameters, historical forcing)
addpath(fullfile(reporoot, 'data'));

fprintf('Paths added. cd to figures/ and run any PaperFig script.\n');
