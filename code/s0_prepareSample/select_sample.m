%% Select participants from MEGTUSALEN based on inclusion/exclusion criteria
%
% The diagcog score assesses whether healthy participants passed the
% neuropsychological tests.
%
% Inclusion/exclusion criteria (applied in this order):
% 0. Participant must not be included in several studies.
% 1. Participant must have a confirmed group label.
% 2. Participant must have basic demographic data (age, gender)
% 3. Participant must have MEG data
% 4. Participant must have an ok MRI (no tumors, no large lessions)
% 5. Participant must  have a Geriatric Depression Score < 15
% 6. Healthy participants must have have a MMSE >= 26
% 7. Healthy participants must not have a negative neuropsychological assessment.
% 8. Participant must have a computed LCMV beamformer
%
% Cristina Gil Avila, 18/12/2026, C3N

clear; close all; clc;
%% Config

% If true the participants_L1 excel file is created with the sample
% characteristics of the first recording. If false, the second longitudinal
% recording of participants from the NEMOS dataset is used and the
% participants excel file is created.
l1_flag = false;

% Flag to overwrite the excel file
overwrite = true;

% Path to project root
project_root  = 'C:\Users\Cristina\megtusalen';

% Paths to participants data
megtusalen_participants_l1 = 'C:\Users\Cristina\megtusalen\L1\data\participants\participants_megtusalen_corrected_diagcog_20260717.xlsx';
megtusalen_participants_l2 = 'C:\Users\Cristina\megtusalen\L2\data\participants\participants_megtusalen_L2_20260717.xlsx';

%% Load participants metadata

% Load megtusalen first session data with diagcog scores.
megtusalen = readtable(megtusalen_participants_l1, 'Filetype', 'spreadsheet');
n = height(megtusalen);

% Create participants table based on selected megtusalen colums
participants = megtusalen(:,{'project_id', 'participant_id', 'age',	'sex', 'group', 'diagnosis', ...
    'converter', 'conversion_time', 'evolution_time', 'family_history', 'edu_years', 'GDS_15', 'mmse_extended',...
    'mmse_adj', 'LM_immediate_units', 'LM_delayed_units', 'APOE', 'diagcog','has_meg','has_mri','mriok', 'recording_id_orig'});

% Replace ses1 of MCI participants that converted to AD and have a second
% longitudinal recording by ses2 of those participants to increse the N of
% our AD group.
participants.session = repmat({'L1'}, n, 1);
if ~l1_flag
    % Load second session data 
    opts = detectImportOptions(megtusalen_participants_l2);
    opts.VariableTypes = {'char','char','single','categorical','logical','logical','logical','char'};
    converters = readtable(megtusalen_participants_l2,opts);

    [found, idx] = ismember(participants.participant_id, converters.participant_id);
    is_conv = false(n, 1);
    is_conv(found) = converters.diagnosis_L2(idx(found)) == 'AD' & converters.has_meg(idx(found));

    participants.group(is_conv)     = {'CONV'};
    participants.diagnosis(is_conv) = {'AD'};
    participants.age(is_conv)       = converters.age_L2(idx(is_conv));
    participants.session(is_conv)   = {'L2'};
end
% Transform to categorical diagnosis and sex variables
participants.diagnosis = categorical(participants.diagnosis);
participants.sex = categorical(participants.sex);

%% Inclusion and exclusion criteria

% Create log file
if l1_flag
    log_file = strcat('C:\Users\Cristina\megtusalen\L1\data\participants\participants_L1_inclusion_exclusion.log');
else
    log_file = strcat('C:\Users\Cristina\megtusalen\L1\data\participants\participants_inclusion_exclusion.log');
end
fid = fopen(log_file,'w');

fprintf(fid,'\n\n%d participants in the initial sample.\n', n);
included = ones(n,1);
n_included = sum(included);

% Exclude duplicated participant
mask_notduplicated = included & ~contains(participants.recording_id_orig,'FAMMA018');
fprintf(fid,'\t%d participants are duplicated.\n', n_included - sum(mask_notduplicated));
included = mask_notduplicated;
n_included = sum(included);
fprintf(fid,'%d participants with ok diagnostic data.\n', n_included);

% 1. Participants with a ok defined group label and not duplicated
mask_diag = ~ismissing(participants.diagnosis);
fprintf(fid,'\t%d participants did not have a group label.\n', n_included - sum(mask_diag));
included = included & mask_diag;
n_included = sum(included);
fprintf(fid,'%d participants with diagnostic data.\n', n_included);

% 2. Participants with demographic data
mask_age = included & ~isnan(participants.age);
fprintf(fid,'\t%d participants did not have age data.\n', n_included - sum(mask_age));
included =  mask_age;
n_included = sum(included);
fprintf(fid,'%d participants with age.\n', n_included);

mask_gender = included & ~ismissing(participants.sex); 
fprintf(fid,'\t%d participants did not have sex data.\n', n_included - sum(mask_gender));
included = mask_gender;
n_included = sum(included);
fprintf(fid,'%d participants with diagnostic and demographic data.\n', n_included);

% 3. Participants with MEG data
mask_sens =  included & participants.has_meg == 1;
fprintf(fid,'\t%d participants did not have a MEG recording.\n', n_included - sum(mask_sens));
included = mask_sens;
n_included = sum(included);
fprintf(fid,'%d participants with MEG data.\n', n_included);

% 4. Participants with ok MRI data
mask_mri = included & participants.has_mri == 1;
fprintf(fid,'\t%d participants did not have an MRI.\n', n_included - sum(mask_mri));
included = mask_mri;
n_included = sum(included);
fprintf(fid,'%d participants with MRI data.\n', n_included);

% Participants with an ok MRI (has an MRI without tumors or large ischemic or hemorragic lessions).
mask_mriok = included & participants.mriok == 1;
fprintf(fid,'\t%d participants had tumors or large lessions on their MRI.\n', n_included - sum(mask_mriok));
included = mask_mriok;
n_included = sum(included);
fprintf(fid,'%d participants with ok MRI.\n', n_included);

% 5. Participants with Global Depression Score == 15
mask_gdsok = included & ~(participants.GDS_15 > 14);
fprintf(fid,'\t%d participants have GDS > 14.\n', n_included - sum(mask_gdsok));
included = mask_gdsok;
n_included = sum(included);
fprintf(fid,'%d participants without depression simptoms.\n', n_included);

% 6. Healthy participants must not have an (adjusted) MMSE report < 26
isHC = participants.diagnosis == 'HC';
mask_mmsebad = included & isHC & (participants.mmse_adj < 26);
mask_mmseok = included & ~mask_mmsebad;
fprintf(fid,'\t%d participants belonging to the healthy group had an (adjusted) MMSE < 26.\n', sum(mask_mmsebad));
included = mask_mmseok;
n_included = sum(included);
fprintf(fid,'%d participants with mmse concording to their group.\n', n_included);

% 7. Healthy participants must not have a negative neuropsychological assessment
mask_nothealthy = included & isHC & (participants.diagcog == 0);
mask_ishealthy = included & ~mask_nothealthy;
fprintf(fid,'\t%d participants belonging to the healthy group had a negative neuropsychological assessment.\n', sum(mask_nothealthy));
included = mask_ishealthy;
n_included = sum(included);
fprintf(fid,'%d participants with concording neuropsychological assessment.\n', n_included);

%%
% Check if a participant has a calculated beamformer
participants.has_lcmv = false(n, 1);
for s = unique(participants.session)'
    lcmv_dir = fullfile(project_root, s{1}, 'data', 'sources', 'lcmv');
    files    = dir(fullfile(lcmv_dir, '*.mat'));
    ids      = cellfun(@(x) strtok(x, '_'), {files.name}, 'UniformOutput', false);
    in_s     = strcmp(participants.session, s{1});
    participants.has_lcmv(in_s) = ismember(participants.participant_id(in_s), ids);
end

% 8. Do not include participants that have not lcmv calculated
mask_lcmv = included & participants.has_lcmv;
fprintf(fid,'\t%d participants do not have lcmv calculated.\n', n_included - sum(mask_lcmv));
included = mask_lcmv;
n_included = sum(included);
fprintf(fid,'%d participants with lcmv calculated.\n\n\n', n_included);
fclose(fid);

% Add included column to table
participants.included = included;

%% Save data
output_dir = '../../data/participants/';
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

participants_included = participants(included,{'participant_id','session','age','sex','diagnosis','group','converter','conversion_time','family_history','edu_years','APOE','mmse_adj','mmse_extended', 'LM_immediate_units', 'LM_delayed_units'});

if l1_flag
    filename = fullfile(output_dir, 'participants_L1_20260717.xlsx');
else
    filename = fullfile(output_dir, 'participants_20260717.xlsx');
end

if overwrite
    fprintf('Excel file saved to disk: %s', filename);
    writetable(participants_included, filename,'WriteMode','replacefile');
end


