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

% %% Old version - parcellation in fortran order (column-wise)
% % Create a 'brain mask' with one number per position inside the brain for spatial correlation non-parametric test
% ind = find(image.inside(:));
% image.parcellation = zeros(size(image.inside));
% image.parcellation(ind) = 1:numel(ind);
% 
% % Export parcellation in nifti
% cfg = [];
% cfg.filename  = fullfile('..', '..', 'data', 'templates', 'parcellation');
% cfg.filetype  = 'nifti';
% cfg.parameter = 'parcellation';
% ft_sourcewrite(cfg, image);

%% New version
% Number inside positions in C (row-wise) order: z fastest, then y, then x
inside3d = logical(image.inside);
p   = permute(inside3d, [3 2 1]);      % (z,y,x): MATLAB now walks z fastest
lab = zeros(size(p));
lab(p) = 1:nnz(p);
image.parcellation = permute(lab, [3 2 1]);

% Export parcellation in nifti
cfg = [];
cfg.filename  = fullfile('..', '..', 'data', 'templates', 'parcellation_c');
cfg.filetype  = 'nifti';
cfg.parameter = 'parcellation';
ft_sourcewrite(cfg, image);

%% Cortical version - c order
% Create a brain mask with one number per position for cortical sources only
cortical_mask = reshape( ismember ( grid.area, config.roi), image.dim);
% Permute dimensions to asign values in c order
p = permute(cortical_mask, [3 2 1]);  % (z,y,x), matching C-order traversal
cortical = zeros(size(p));
cortical(p) = 1:nnz(p);
image.parcellation = permute(cortical, [3 2 1]);

% Export parcellation in nifti
cfg = [];
cfg.filename  = fullfile('..','..','data','templates','parcellation_c_cortical');
cfg.filetype  = 'nifti';
cfg.parameter = 'parcellation';
ft_sourcewrite(cfg, image);

