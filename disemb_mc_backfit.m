% load directories
addpath(genpath('/rds/project/tb419/rds-tb419-bekinschtein/Maria/Programming/Matlab_misc/Matlab_scripts'));
allproj_dir;
addpath(genpath(fullfile(cdir.disemb, 'disemb_DataAnalysis' , 'disemb_misc')));
projectinfo = disemb_loadpaths('dmt');
addpath(fullfile(cdir.packages, 'eeglab'));
addpath(fullfile(cdir.packages, 'microstates'));

eeglab;

% tidy up
for suffix = [".err", ".out", ".sh"]; delete(['*', char(suffix)]); end

files = dir(fullfile(projectinfo.eeglab_data, '*set')); files = {files.name}; files = unique(strtok(files, '_'));

load(fullfile('microstates_res', 'maps', 'res.mat'), 'res');

for c = 1:2
    coh = microstate.cohort; % initialize microstate cohort
    for thiscond = ["DMT", "harmine", "placebo"]
        for file = files

            % load the original data;
            ms = microstate.individual;
            EEG = getconds(projectinfo, char(file), char(thiscond));
            ms = ms.import_eeglab(EEG);
            ms = ms.preprocess;

            % Backfit maps to the data
            ms.maps = res.maps{res.kvec == res.kopt};
            ms = ms.cluster_alignmaps;
            if c == 2
                ms = ms.cluster_label2maps;
            end

            % Calculate statistics (including GEV)
            ms = ms.stats_all;

            % add the microstate object to the cohort
            coh = coh.add_individuals(ms,char(thiscond), 1);

        end
    end

    % Collate stats for cohort
    coh = coh.cohort_stats;

    % Plot Figure 2B
    % Note that old versions of +microstate used violin plots as in the
    % manuscript, but more recent versions replace this with a box plot, so if
    % you're running the most recent version you might find this plot looks
    % % different to the manuscript
    % figure('Name','Figure 2B','NumberTitle','off') ;
    % c.plot('gev') ;
    % xlabel('Scan #')
    % ylabel(sprintf('GEV (k=%d)',kopt))

    if c == 1
        f = 'res_backfit_globalmaps';
    else
        f = 'res_backfit';
    end
    fname = fullfile('microstates_res', 'backfit');
    if ~isfolder(fname)
        mkdir(fname);
    end
    save(fullfile(fname, f), 'coh', '-v7.3');
end