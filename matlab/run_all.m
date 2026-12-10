% Runs the analysis, then writes the result files and the figures of the report.
%   ramjet_main.m      analysis (listed in the Appendix with the files it calls)
%   ramjet_report.m    numbers.tex, tab_*.tex, results_summary.txt
%   ramjet_figures.m   figures/fig_*.pdf
here = fileparts(mfilename('fullpath'));
addpath(here);
outdir = fullfile(here, 'results');
figdir = fullfile(here, '..', 'figures');
if ~exist(outdir, 'dir'), mkdir(outdir); end
if ~exist(figdir, 'dir'), mkdir(figdir); end

fid = fopen(fullfile(outdir, 'run_log.txt'), 'w');
fprintf(fid, 'MATLAB %s\nStarted %s\n', version, datestr(now, 31));
try
    ramjet_main;
    ramjet_report(P, res, outdir);
    ramjet_figures(P, res, figdir);
    fprintf(fid, 'RUN COMPLETE %s\n', datestr(now, 31));
    fclose(fid);
    fprintf('Run complete. Results: %s\n', outdir);
catch err
    fprintf(fid, 'RUN FAILED\n%s\n', getReport(err, 'extended', 'hyperlinks', 'off'));
    fclose(fid);
    rethrow(err);
end
