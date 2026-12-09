clc
clear
close all

% Save figures to disk
savefig = true;

% Adds the functions and templates to the path.
addpath ( fullfile ( 'functions') );

% Read config from json file
txt = fileread( fullfile ('..', 'config_megtusalen.json' ));
config = jsondecode(txt);

% Defines the input and output paths.
config.path.stats     = fullfile( '..','..','results', 'stats', 'ttest');
config.path.figs      = fullfile( '..','..', 'figs', 'stats', 'ttest');
config.path.patt  = 'stats_convttest_NEMOS_MCIstable-MCIconv_20261209.mat';

% Adds, if needed, the FieldTrip folder to the path.
addpath ( config.path.ft_path )
ft_defaults


% Creates the output folder, if required.
if ~exist ( config.path.figs, 'dir' ), mkdir ( config.path.figs ), end

% Lists the files in the folder.
files = dir ( fullfile ( config.path.stats, config.path.patt ) );

% Goes through each file.
for findex = 1: numel ( files )

    % Loads the results for the statistics.
    statdata = load ( fullfile ( config.path.stats, files ( findex ).name ) );
    nameparts = split(files (findex).name, '_');
    dataset = nameparts{3};
    contrast = nameparts{4};
    date = erase(nameparts{5},'.mat');

    % Gets the main results.
    stats      = statdata.stats;

    % If no clusters continue
    if all(isnan(stats.stat))
        continue
    end

    % If no significant clusters continue
    if isempty(find(stats.prob<0.1, 1))
        continue
    end

    stats.mask = stats.prob <= 0.1;
    
    index      = any ( stats.mask, 1 );
    index      = cumsum ( index );
    index      = index > 0 & index <= max ( index );
    % stats.mask = stats.mask > 0 & stats.prob <= 0.1;
    stats.mask ( :, ~index ) = 0;
    stats.mask = mean ( stats.mask ( :, index ), 2 ) > 0.20;
    stats.stat = sum ( stats.stat ( :, index ), 2 );
    stats.mask = double ( stats.mask );
    stats_ancova = stats;

    % Non-significant results are plotted as semi-transparent.
    stats.mask ( stats.mask == 0 ) = 0.1;

    % Interpolates the stats data to the surface.
    cfg           = [];
    cfg.parameter = { 'mask' 'stat' };
    cfg.method    = 'nearest';
    cfg.maxdist   = 0.01;

    statssurfl    = my_grid2surf ( cfg, stats, 'surface_white_left.mat',  'surface_inflated_left_caret.mat' );
    statssurfr    = my_grid2surf ( cfg, stats, 'surface_white_right.mat', 'surface_inflated_right_caret.mat' );
    
    % Sequential map for statistic
    cmap = diverging_map(linspace(0,1,128),[0.865, 0.865, 0.865], [0.706, 0.016, 0.150]);

    if strcmp(statdata.test,'ttest')
        statistic = 't statistic';
        cmap = diverging_map(linspace(0,1,128),[0.230, 0.299, 0.754], [0.706, 0.016, 0.150]);
    else
        statistic = 'f statistic';
        cmap = diverging_map(linspace(0,1,128),[0.865, 0.865, 0.865], [0.706, 0.016, 0.150]);
    end

    my_plotbrains ( statssurfl, statssurfr, statistic,[],cmap)

    % Saves the figure.
    if savefig
        print ( '-r150', '-dtiff', fullfile( config.path.figs, sprintf('%s_%s_%s.tiff', dataset, contrast, date ) ) )
        close
    end

    if strcmp(statdata.test,'anova') | strcmp(statdata.test,'ancova')
        % Goes through each pair.
        for pindex = 1: numel ( statdata.pstats )

            % Gets the results for the current pair.
            stats = stats_ancova;
            stats.stat = statdata.pstats ( pindex ).stat;
            stats.prob = statdata.pstats ( pindex ).prob;

            % If no clusters continue
            if all(isnan(stats.stat))
                continue
            end

            % % If no significant clusters continue
            % if isempty(find(stats.prob<0.05, 1))
            %     continue
            % end
            
            index      = any ( stats.mask, 1 );
            index      = cumsum ( index );
            index      = index > 0 & index <= max ( index );
            stats.mask = stats.mask > 0 & stats.prob <= 0.05;

            stats.mask ( :, ~index ) = 0;
            stats.mask = mean ( stats.mask ( :, index ), 2 ) > 0.20;
            stats.stat = sum ( stats.stat ( :, index ), 2 );
            stats.mask = double ( stats.mask );

            % Non-significant results are plotted as semi-transparent.
            stats.mask ( stats.mask == 0 ) = 0.1;

            % Interpolates the stats data to the surface.
            cfg           = [];
            cfg.parameter = { 'mask' 'stat' };
            cfg.method    = 'nearest';
            cfg.maxdist   = 0.01;

            statssurfl    = my_grid2surf ( cfg, stats, 'surface_white_left.mat',  'surface_inflated_left_caret.mat' );
            statssurfr    = my_grid2surf ( cfg, stats, 'surface_white_right.mat', 'surface_inflated_right_caret.mat' );

            % Diverging colormap for twosided ttest
            cmap = diverging_map(linspace(0,1,256),[0.230, 0.299, 0.754], [0.706, 0.016, 0.150]);

            % Plots the stats in the brain surface.
            my_plotbrains ( statssurfl, statssurfr, 't statistic', [-4, 4], cmap)

            % Saves the figure.
            if savefig
                print ( '-r150', '-dtiff', fullfile ( config.path.figs, sprintf ( '%s_posthoc - %s v %s_%s_cb.tiff', dataset, statdata.pairs { pindex, 1 }, statdata.pairs { pindex, 2 } , date ) ) )
                close
            end
        end
    end
end
