
function disemb_syntax()

%%% creates plots for microstate analysis

% add paths
addpath('/rds/project/tb419/rds-tb419-bekinschtein/Maria/Programming/Matlab_misc/Matlab_scripts');
allproj_dir;
addpath(genpath(fullfile(cdir.disemb, 'disemb_DataAnalysis' , 'disemb_misc')));
projectinfo = disemb_loadpaths('dmt');
addpath(fullfile(cdir.packages, 'eeglab'));
addpath(genpath(fullfile(cdir.packages, 'microstates')));
addpath(fullfile(cdir.classes, 'gramm-master'));

% load data
load(fullfile('microstates_res', 'backfit', 'res_backfit.mat'), 'coh');

% open figure

dat = arrayfun(@(idx)coh.stats(idx).syntax.matrix, 1:size(coh.stats, 2), 'UniformOutput', false); 
res = zeros(6); 

for idx1 = 1:6
    for idx2 = 1:6
        format_dat = cell2mat(cellfun(@(d)d(:, idx1, idx2), dat, 'UniformOutput', false));
        [res(idx1, idx2), tbl, stats] = friedman(reshape(format_dat, [], 1), size(format_dat, 2));
        close all; 
        if res(idx1, idx2) < 0.05
            c = multcompare(stats);
        end
    end
end

end