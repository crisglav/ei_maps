% This script creates a nifiti image of the source model grid, where each
% source position inside the brain has a distinct number (1 to 1210)
% Image is saved in data/templates/parcellation.nii
%
% Cristina Gil, C3N, 28/08/2026

clc
clear
close all

% Read config from json file
txt = fileread( fullfile ('..', 'config_megtusalen.json' ));
config = jsondecode(txt);

% Adds, if needed, the FieldTrip folder to the path.
addpath( config.path.ft_path )
ft_defaults;

% Loads AAL template
template = load ( fullfile( '..', '..', 'data', 'templates', 'template_AAL.mat' ));

% Create grid struct
grid = [];
grid.pos     = template.grid.pos;
grid.dim     = template.grid.dim;
grid.inside  = template.grid.inside;
grid.unit    = template.grid.unit;
grid.area    = template.grid.area;

% Convert to mm
grid         = ft_convert_units ( grid, 'mm' );

% Structure to 3d image
cfg = [];
cfg.parameter = 'area';
image = ft_sourceinterpolate(cfg, grid, grid);

% Create a 'brain mask' with one number per position inside the brain for spatial correlation non-parametric test
ind = find(image.inside(:));
image.parcellation = zeros(size(image.inside));
image.parcellation(ind) = 1:numel(ind);

% Export parcellation in nifti
cfg = [];
cfg.filename  = fullfile('..', '..', 'data', 'templates', 'parcellation');
cfg.filetype  = 'nifti';
cfg.parameter = 'parcellation';
ft_sourcewrite(cfg, image);
