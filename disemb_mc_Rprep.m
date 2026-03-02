
% add paths
addpath('/rds/project/tb419/rds-tb419-bekinschtein/Maria/Programming/Matlab_misc/Matlab_scripts');
allproj_dir;
addpath(genpath(fullfile(cdir.disemb, 'disemb_DataAnalysis' , 'disemb_misc')));
projectinfo = disemb_loadpaths('dmt');
addpath(fullfile(cdir.packages, 'eeglab'));
addpath(genpath(fullfile(cdir.packages, 'microstates')));
addpath(fullfile(cdir.classes, 'gramm-master'));
load(fullfile('microstates_res', 'backfit', 'res_backfit.mat'), 'coh');

print_gev(); 

disemb_syntax(); 

for thisvar = ["coverage", "duration", "occurrence"]
    for mapidx = 1:size(coh.individual(1).maps, 2)
        out = getstat(coh, thisvar, mapidx);
    end
end

for thisvar = ["mean_duration", "hurst", "gev", "complexity", "gfp_peaksfreq", "markov"]
    out = getstat(coh, thisvar, []); 
end

function out = getstat(coh, thisvar, mapidx)

if strcmp(thisvar, "complexity")
    out = arrayfun(@(idx)coh.stats(idx).(thisvar).(thisvar), 1:size(coh.stats, 2), 'UniformOutput', false);
elseif strcmp(thisvar, "markov")
    out = arrayfun(@(idx)coh.stats(idx).markov.G1, 1:size(coh.stats, 2), 'UniformOutput', false);
else
    out = arrayfun(@(idx)coh.stats(idx).(thisvar), 1:size(coh.stats, 2), 'UniformOutput', false);
end

if ~isempty(mapidx)
    out = cellfun(@(tvar)tvar(:, mapidx), out, 'UniformOutput', false);
end
foldername = 'microstates_statistics';
if ~isfolder(foldername)
    mkdir(foldername);
end

% remove nan
out = cell2mat(out); 
if any(isnan(out), 'all')
    [a, ~] = find(isnan(out)); 
    out(a', :) = []; 
end
out = arrayfun(@(x){out(:, x)}, 1:size(out, 2)); 

for idx = 1:size(out, 2)
    if ~isempty(mapidx)
        fname = fullfile(foldername, sprintf('%s_%s_%s', coh.conditionlabels{idx}, char(thisvar), num2str(mapidx)));
    else
        fname = fullfile(foldername, sprintf('%s_%s', coh.conditionlabels{idx}, char(thisvar)));
    end
    writematrix(out{idx}, fname);
end

end


function disemb_syntax()

%%% creates plots for microstate analysis

% load data
load(fullfile('microstates_res', 'backfit', 'res_backfit.mat'), 'coh');

% open figure

dat = arrayfun(@(idx)coh.stats(idx).syntax.matrix, 1:size(coh.stats, 2), 'UniformOutput', false); 
for idx = 1:size(dat, 2)
    syntax = dat{idx}; 
    save(fullfile('microstates_statistics', ['coh_stats_syntax_', num2str(idx)]), 'syntax'); 
end

end

function print_gev()

load(fullfile('microstates_res', 'maps', 'res'), 'res')

data = [res.kvec', res.gev, double(res.kvec==res.kopt)']; 
% make line plot
writematrix(data, fullfile('microstates_statistics', 'gev')); 

end 