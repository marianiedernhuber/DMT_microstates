%% disemb_mc_estimatecoh
% estimates microstate maps from cohorts 

% load directories
addpath(genpath('/rds/project/tb419/rds-tb419-bekinschtein/Maria/Programming/Matlab_misc/Matlab_scripts'));
allproj_dir;
addpath(genpath(fullfile(cdir.disemb, 'disemb_DataAnalysis' , 'disemb_misc')));
projectinfo = disemb_loadpaths('dmt');
addpath(fullfile(cdir.packages, 'eeglab'));
addpath(fullfile(cdir.packages, 'microstates'));

eeglab;

% load cohort 
coh = load_coh(); 

% estimate maps 
[coh,kopt,kvec,maps,gev] = coh.cluster_globalkoptimum('kvec', 2:14);
res = struct();
res.coh = coh;
res.kopt = kopt;
res.kvec = kvec;
res.maps = maps;
res.gev = gev;
save_out(res, 'res');

%% load_coh
% load cohort 

%%% input 
% cohnum ~ char: cohort number 

%%% output 
% res ~ cohort object: chort 
function res = load_coh()
tdirname = fullfile('microstates_res','cohorts', 'coh.mat');  
load(tdirname, 'res'); 
end


%% save_out
% saves file to directory 

%%% input
% res ~ microstate object: thing to save
% thisname ~ char: filename to save under 
function save_out(res, thisname)
tdir = fullfile('microstates_res', 'maps');
if ~isfolder(tdir)
    mkdir(tdir);
end
save(fullfile(tdir, thisname), 'res', '-v7.3');
end
