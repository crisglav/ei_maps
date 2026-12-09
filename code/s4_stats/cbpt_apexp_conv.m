clc
clear
close all
date = datetime('now','Format','yyyyMMdd');

% Dataset
dataset = 'NEMOS';

% Adds the functions and templates to the path.
addpath ('functions');

% Read config from json file
txt = fileread( fullfile ('..', 'config_megtusalen.json' ));
config = jsondecode(txt);

% Groups
config.group = {'MCIstable','MCIconv'};

% Choose the test
config.test = 'ttest';

% Regress out age ('joint_all', 'separate', 'no')
config.regress_age = 'joint_all';

switch config.test
    case 'ancova'
        % Sets the options for the statsitics.
        config.statistic       = 'myft_statfun_anova';
        config.tail            = 1;
        config.clustertail     = 1;
        config.correcttail     = 'no';
        config.regress_age     = 'no';
    case 'ttest'
        config.statistic       = 'ft_statfun_indepsamplesT';
        config.tail            = 0;
        config.clustertail     = 0;
        config.correcttail     = 'alpha';
end

% Creates and output folder, if needed.
config.path.stats        = fullfile( '..','..','results', 'stats', config.test);
if ~exist ( config.path.stats, 'dir' ), mkdir ( config.path.stats ); end

% Loads the source grid with AAL atlas.
template = load ( fullfile( '..', '..', 'data', 'templates', 'template_AAL.mat' ) );
cortical_mask = ismember(template.grid.area, config.roi);

% Adds, if needed, the FieldTrip folder to the path.
addpath ( config.path.ft_path )
ft_defaults

%% Load participants metadata
participants = readtable(config.path.participants_ageL1, 'PreserveVariableNames', true );
participants.group = categorical (participants.group);
participants.diagnosis = categorical (participants.diagnosis);

% Select participants for this dataset
mask = startsWith(participants.participant_id, dataset);
participants = participants(mask, :);

% Select participans with MCI with information about conversion to AD
% mask = ismember(participants.converter,[0,1]);
% participants = participants(mask, :);

% Recode values
participants.group_merged = participants.diagnosis;
participants.group_merged(participants.converter == 0) = "MCIstable";
participants.group_merged(participants.converter == 1) = "MCIconv";
participants.group_merged = categorical(participants.group_merged);
participants.group_merged = categorical(participants.group_merged);

% Discard participants with poor model fit
participants = participants(participants.fooofok,:);


%% Locate apexp files
participants.apexp_files = participants.participant_id;

for pid=1:height(participants)
    participant_id = participants.participant_id{pid};
    session = participants.session{pid};

    apexp_folder = fullfile(config.path.project_root, session, config.path.fooof);
    file = dir(fullfile(apexp_folder,[participant_id '*_imp.mat']));
    participants.apexp_files{pid} = fullfile(file.folder, file.name);

end

%% Load aperiodic exponent data

apexp_all = nan(height(participants), numel(cortical_mask));

for pid=1:height(participants)
    fooofdata = load ( participants.apexp_files{pid});
    apexp_all(pid,:) = fooofdata.apexp_imp;
end

%% Generates the design matrix.
design           = nan ( 1, height ( participants ) );

% Fills the design matrix.
for gindex = 1: numel ( config.group )
    hits             = ismember ( participants.group_merged, config.group{gindex} );
    design ( hits )  = gindex;
end

% Add age as a covariate
if strcmp(config.test, 'ancova')
    design ( 2, : )  = participants.age;
end

% Lists only the valid data.
valid            = all ( isfinite ( design ), 1 );

%% Fit a linear regression at each source to remove the influence of age

age = participants.age;
apexp_res = nan(size(apexp_all));
source_idx = find(cortical_mask);

switch config.regress_age

    case 'joint_all'
        % Regress out age for the whole sample
        for iSource = 1:numel(source_idx)

            col = source_idx(iSource);
            model_apexp = fitlm(age, apexp_all(:, col));
            apexp_res(:, col) = model_apexp.Residuals.Raw;

        end

    case 'separate'

        % Regress out age separately for each group
        for iSource = 1:numel(source_idx)

            col = source_idx(iSource);

            for gindex = 1: numel ( config.group )

                hits             = ismember ( participants.group_merged, config.group{gindex} );
                model_apexp = fitlm(age(hits),apexp_all(hits,col));
                apexp_res(hits,col) = model_apexp.Residuals.Raw;

            end

        end

    case 'no'

        % Do not perform any regression
        apexp_res = apexp_all;

end

%% Create data structure for cbpt
data             = cell ( height ( participants ), 1 );
data_struct = struct();
for pid = 1: height ( participants )

    data_struct.subject = participants.participant_id{pid};

    sources          = [];
    sources.dim      = template.grid.dim;
    sources.pos      = template.grid.pos;
    sources.inside   = ismember ( template.grid.area, config.roi );
    sources.dimord   = 'pos';
    sources.unit     = template.grid.unit;
    sources.apexp_imp = apexp_res(pid,:);
    data_struct.sources  = sources;

    % Stores the data.
    data { pid }  = data_struct;
end

% Concatenates all the data.
data             = cat ( 1, data {:} );

%% CBPT

% Calculates the CBPT.
cfg                  = [];
cfg.parameter        = 'apexp_imp';
cfg.method           = 'montecarlo';
cfg.statistic        = config.statistic;
cfg.correctm         = 'cluster';
cfg.alpha            = 0.05;
cfg.tail             = config.tail;
cfg.correcttail      = config.correcttail;

cfg.clusterstatistic = 'maxsum';
cfg.clusterthreshold = 'parametric';
cfg.clustercritval   = [];
cfg.clusteralpha     = 0.05;
cfg.clustertail      = config.clustertail;

cfg.computecritval   = 'yes';
cfg.computestat      = 'yes';
cfg.computeprob      = 'no';
cfg.feedback         = 'text';
cfg.numrandomization = 10000;
cfg.design           = design ( :, valid );
if strcmp(config.test,'anova')
    cfg.ivar             = 1;
end
if strcmp (config.test, 'ancova')
    cfg.ivar = [1,2];
end
cfg.randomseed       = 10;

% Sets the number of permutations
config.nperms           = 10000;

stats                = ft_sourcestatistics ( cfg, data ( valid ).sources );

% Prepares the output.
statdata             = [];
statdata.test        = config.test;
statdata.nperm       = config.nperms;
statdata.data        = data ( valid );
statdata.template    = template;
statdata.stats       = stats;
statdata.config      = cfg;


% Post-hoc tests
if strcmp(config.test, 'anova') | strcmp(config.test, 'ancova')
    % Lists the possible pairs.
    pairs      = nchoosek ( config.group, 2 );

    % Initializes the statistics results cell.
    pstats     = cell ( size ( pairs, 1 ), 1 );

    % Goes through each pair wise comparison.
    for pindex = 1: size ( pairs, 1 )

        % Generates the design matrix.
        design           = nan ( 1, numel ( data ) );

        % Fills the design matrix.
        for gindex = 1: numel ( pairs ( pindex, : ) )
            hits             = ismember ( participants.group_merged, pairs ( pindex, gindex ) );
            design ( hits )  = gindex;
        end

        % Lists only the valid data.
        valid            = all ( isfinite ( design ), 1 );


        % Calculates the statistics.
        cfg.statistic        = 'ft_statfun_indepsamplesT';
        cfg.tail             = 0;
        cfg.method           = 'analytic';
        cfg.correctm         = 'no';
        cfg.design           = design ( :, valid );
        cfg.ivar             = 1;

        pstats { pindex }    = ft_sourcestatistics ( cfg, data ( valid ).sources );
    end

    % Concatenates the statistics for all the pairs.
    pstats = cat ( 1, pstats {:} );

    % Add to the output
    statdata.pairs       = pairs;
    statdata.pstats      = pstats;
    statdata.config      = cfg;

end

% Saves the results of the statistics analysis.
group_str = strjoin(config.group, '-');

filename = strcat('stats_conv', config.test, '_', dataset, '_', group_str, '_', string(date), '.mat');

save ( fullfile(config.path.stats, filename), '-struct', 'statdata' )
