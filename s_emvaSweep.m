%% How much data does the EMVA 1288 protocol need?
%
% Repeats the full characterization over random seeds while varying
%   (a) the number of exposure levels, and
%   (b) the number of frame pairs per level,
% and reports the mean and spread of the estimation error for every
% parameter.  A third sweep varies the number of frames averaged for
% DSNU/PRNU.  This is the measurement-budget question in the project
% proposal.
%
% Run time scales with nSeeds * sum(levels) * sum(pairs); the defaults
% take several minutes.
%
% See also
%   s_emvaRun, s_emvaBaumer, emvaAcquire, emvaAnalyze

%%
ieInit;

outDir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'local', 'emva');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Ground truth (same synthetic sensor as s_emvaRun)
gt = struct( ...
    'K_e',             2e-4, ...
    'wellCapacity_e',  10000, ...
    'readNoise_e',     3, ...
    'darkCurrent_eps', 20, ...
    'dsnu_e',          5, ...
    'prnu_pct',        1.0, ...
    'analogOffset_e',  50, ...
    'nbits',           12, ...
    'sensorSize',      [256 256], ...
    'photonRadiance',  2e17);      % full 400-700 nm band; ~1e7 e-/s
[sensor, oi, oiDark, gt] = emvaSensorCreate(gt);
noiseAll = struct('shot', true, 'read', true, 'dark', true, 'fpn', true, 'quantize', true, 'clip', true);
noNoise  = struct('shot', false, 'read', false, 'dark', false, 'fpn', false, 'quantize', false, 'clip', false);

tProbe = 1e-5;
[~, muProbe] = emvaCapture(sensor, oi, tProbe, gt, emvaFPNCreate(gt), noNoise);
tSat = gt.wellCapacity_e / (mean(muProbe(:)) / tProbe);

trueVal = struct('K_dn', gt.K_dn, 'readNoise_e', gt.readNoise_e, 'darkCurrent_eps', gt.darkCurrent_eps, ...
    'wellCapacity_e', gt.wellCapacity_e, 'dsnu_e', gt.dsnu_e, 'prnu_pct', gt.prnu_pct);
params = fieldnames(trueVal);
labels = {'K', '\sigma_d', 'dark current', 'full well', 'DSNU', 'PRNU'};

%% Sweep design
nSeeds  = 6;
levels  = [10 20 50];           % exposure levels (sweep a); pairs fixed at 1
pairs   = [1 2 4];              % frame pairs per level (sweep b); levels fixed at 20
nAvgFPN = 16;                   % frames averaged for DSNU/PRNU in sweeps a and b
Ls      = [1 2 4 8 16 32];      % frames averaged (sweep c); 20 levels, 1 pair

errA = nan(numel(levels), nSeeds, numel(params));
errB = nan(numel(pairs),  nSeeds, numel(params));
errC = nan(numel(Ls),     nSeeds, numel(params));

% Dark series for the dark-current fit (long exposures), same for all runs
tDark = linspace(0.1, 10, 8);

for s = 1:nSeeds
    rng(s); % random number generator
    fpn = emvaFPNCreate(gt);

    mu_yd_long = zeros(size(tDark));
    for ii = 1:numel(tDark)
        Ad = emvaCapture(sensor, oiDark, tDark(ii), gt, fpn, noiseAll);
        Bd = emvaCapture(sensor, oiDark, tDark(ii), gt, fpn, noiseAll);
        mu_yd_long(ii) = emvaPairStats(Ad, Bd);
    end
    darkSeries = struct('t', tDark, 'mu_yd', mu_yd_long);

    % (a) number of exposure levels
    for a = 1:numel(levels)
        t = linspace(tSat / 200, 1.3 * tSat, levels(a));
        errA(a, s, :) = localRun(sensor, oi, oiDark, t, gt, fpn, noiseAll, 1, nAvgFPN, darkSeries, trueVal, params);
    end

    % (b) frame pairs per level
    t20 = linspace(tSat / 200, 1.3 * tSat, 20);
    for b = 1:numel(pairs)
        errB(b, s, :) = localRun(sensor, oi, oiDark, t20, gt, fpn, noiseAll, pairs(b), nAvgFPN, darkSeries, trueVal, params);
    end

    % (c) frames averaged for FPN
    for c = 1:numel(Ls)
        errC(c, s, :) = localRun(sensor, oi, oiDark, t20, gt, fpn, noiseAll, 1, Ls(c), darkSeries, trueVal, params);
    end
    fprintf('seed %d / %d done\n', s, nSeeds);
end

%% Report
localReport('(a) exposure levels (1 pair, 16 avg frames)', levels, errA, labels);
localReport('(b) frame pairs per level (20 levels, 16 avg frames)', pairs, errB, labels);
localReport('(c) frames averaged for DSNU/PRNU (20 levels, 1 pair)', Ls, errC, labels);

%% Figures: error bars (mean +- std over seeds) for each sweep
localPlot(levels, errA, labels, 'exposure levels', fullfile(outDir, 'sweep_a_levels.png'));
localPlot(pairs,  errB, labels, 'frame pairs per level', fullfile(outDir, 'sweep_b_pairs.png'));
localPlot(Ls,     errC, labels, 'frames averaged (FPN)', fullfile(outDir, 'sweep_c_avg.png'));

save(fullfile(outDir, 'emvaSweep.mat'), 'gt', 'levels', 'pairs', 'Ls', 'errA', 'errB', 'errC', 'params', 'nSeeds');
fprintf('\nSaved results and figures to %s\n', outDir);

%% Local functions
function err = localRun(sensor, oi, oiDark, t, gt, fpn, noise, nPairs, nAvg, darkSeries, trueVal, params)
data = emvaAcquire(sensor, oi, oiDark, t, gt, fpn, noise, nPairs);
data.darkSeries = darkSeries;
e0 = emvaAnalyze(data);
[~, iMid] = min(abs(e0.sig - 0.5 * e0.sig(e0.satIdx)));
data.avg.dark = emvaAverage(sensor, oiDark, t(1),    gt, fpn, noise, nAvg);
data.avg.mid  = emvaAverage(sensor, oi,     t(iMid), gt, fpn, noise, nAvg);
est = emvaAnalyze(data);
err = zeros(1, numel(params));
for p = 1:numel(params)
    err(p) = 100 * (est.(params{p}) - trueVal.(params{p})) / trueVal.(params{p});
end
end

function localReport(ttl, x, err, labels)
fprintf('\n%s\nerror %% as mean +- std over seeds\n', ttl);
fprintf('%8s', 'n'); fprintf('%18s', labels{:}); fprintf('\n');
for ii = 1:numel(x)
    fprintf('%8d', x(ii));
    for p = 1:numel(labels)
        v = squeeze(err(ii, :, p));
        fprintf('%10.2f +-%5.2f', mean(v), std(v));
    end
    fprintf('\n');
end
end

function localPlot(x, err, labels, xlab, fname)
% Common +-1.5 % y-scale for the five noise parameters so their error bars
% are directly comparable; full well (the only biased one) gets its own scale.
ieNewGraphWin;
xl = [min(x) / 1.5, max(x) * 1.5];
for p = 1:numel(labels)
    subplot(2, 3, p); hold on
    m = squeeze(mean(err(:, :, p), 2)); sd = squeeze(std(err(:, :, p), 0, 2));
    if strcmp(labels{p}, 'full well'), yl = [min(m - sd) * 1.15, 1]; else, yl = [-1.5 1.5]; end
    plot(xl, [0 0], 'r--', 'LineWidth', 1.5);                      % truth, full width
    errorbar(x, m, sd, 'ko-', 'LineWidth', 1.2, 'MarkerSize', 6, 'CapSize', 8);
    set(gca, 'XScale', 'log', 'XTick', x, 'XTickLabel', string(x)); grid on
    xlim(xl); ylim(yl);
    xlabel(xlab); ylabel('error (%)'); title(labels{p});
end
saveas(gcf, fname);
end
