%% embhyp_mc_mkcoh
% creates cohort microstate objects for hypnosis vs control 1 and 2

% load directories
addpath(genpath('/rds/project/tb419/rds-tb419-bekinschtein/Maria/Programming/Matlab_misc/Matlab_scripts'));
allproj_dir;
addpath(genpath(fullfile(cdir.disemb, 'disemb_DataAnalysis' , 'disemb_misc')));
projectinfo = disemb_loadpaths('dmt');
addpath(fullfile(cdir.packages, 'eeglab'));
addpath(fullfile(cdir.packages, 'microstates'));

files = dir(fullfile(projectinfo.eeglab_data, '*set')); files = {files.name}; files = unique(strtok(files, '_'));

eeglab;

get_newcoh(projectinfo, files)


%% get_newcoh
% creates a new cohort for microstate analysis

%%% input
% files ~ cell: filenames for EEGs
% thistype ~ int: hypnosis type where 3 is the difference between 2 and 1

%%% output
% coh ~ +microstate cohort object: EEG microstate cohort
function coh = get_newcoh(projectinfo, files)

coh = microstate.cohort;

for c = ["DMT", "harmine", "placebo"]
    for file = files
        coh = add_coh(projectinfo, char(file), coh, c);
    end
end


save_out(coh, 'coh');

end

%% save_out
% saves file to directory

%%% input
% res ~ microstate object: thing to save
% thisname ~ char: filename to save under
function save_out(res, thisname)
tdir = fullfile('microstates_res', 'cohorts');
if ~isfolder(tdir)
    mkdir(tdir);
end
save(fullfile(tdir, thisname), 'res', '-v7.3');
end

%% add_coh
% adds an individual EEG dataset to the microstate cohort

%%% input
% file ~ cell: EEG filename
% coh ~ cohort object: microstate cohort
% thiscond ~ int: hypnosis condition type
% isdiff ~ bool: get difference set

%%% output
% coh ~ microstate object: cohort
function coh = add_coh(projectinfo, file, coh, thiscond)

EEG = getconds(projectinfo, char(file), thiscond);

ms = microstate.individual;
ms = ms.import_eeglab(EEG);
ms = ms.preprocess ;
rng('default') % for reproducibility
% ms = ms.cluster_estimatemaps(4);
% save_ms(ms, file, thiscond);
coh = coh.add_individuals(ms,thiscond, 3000);
end

