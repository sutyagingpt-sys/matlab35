function run_export
% Run variant 35 and export original MATLAB figures.
out = fullfile(pwd,'MATLAB_results');
if ~isfolder(out), mkdir(out); end
logfile = fullfile(out,'variant35_log.txt');
if isfile(logfile), delete(logfile); end
diary(logfile);
cleanup = onCleanup(@() diary('off'));
set(groot,'DefaultFigureVisible','off','DefaultFigureColor','w');
ver
variant35;
figs = findall(groot,'Type','figure');
[~,idx] = sort([figs.Number]);
figs = figs(idx);
for k = 1:numel(figs)
    f = figs(k);
    set(f,'Color','w','Units','pixels','Position',[100 100 1000 720]);
    drawnow;
    base = fullfile(out,sprintf('Figure_%02d',k));
    savefig(f,[base '.fig']);
    print(f,[base '.png'],'-dpng','-r300');
end
fprintf('\nMATLAB release: %s\n',version('-release'));
fprintf('Exported figures: %d\n',numel(figs));
assert(numel(figs)==11,'Expected 11 figures.');
end
