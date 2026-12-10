%% EMVA 1288 sensor characterization on a simulated ISETCam sensor
%
% Builds a sensor with known parameters, simulates the EMVA 1288 flat-field
% protocol (frame pairs at many exposure levels, dark frames, and frame
% averaging for spatial nonuniformity), and compares the recovered
% parameters with the ground truth.
%
% Section 1 is a validation ladder: noise sources are switched on one at a
% time so each estimator can be checked in isolation.  Section 2 runs the
% full chain and produces the figures.  Outputs are written to local/emva.
%
% See also
%   emvaSensorCreate, emvaCapture, emvaFPNCreate, emvaAcquire, emvaAverage,
%   emvaPairStats, emvaAnalyze, s_emvaBaumer

%%
ieInit;
rng(1);

outDir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'local', 'emva');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Ground truth
gt = struct( ...
    'K_e',             2e-4, ...   % V/e-
    'wellCapacity_e',  10000, ...  % e-
    'readNoise_e',     3, ...      % e- rms
    'darkCurrent_eps', 20, ...     % e-/s
    'dsnu_e',          5, ...      % e- rms
    'prnu_pct',        1.0, ...    % percent
    'analogOffset_e',  50, ...     % e-
    'nbits',           12, ...
    'sensorSize',      [256 256], ...
    'photonRadiance',  2e17);      % full 400-700 nm band; ~1e7 e-/s

[sensor, oi, oiDark, gt] = emvaSensorCreate(gt);
fpn = emvaFPNCreate(gt);

% Exposure that just fills the well.  sensorCompute clips the noise-free
% voltage at the voltage swing, so measure the rate at a short exposure
% and confirm it is far from saturation.
noNoise = struct('shot', false, 'read', false, 'dark', false, 'fpn', false, 'quantize', false, 'clip', false);
tProbe = 1e-5;
[~, muProbe] = emvaCapture(sensor, oi, tProbe, gt, fpn, noNoise);
assert(mean(muProbe(:)) < 0.1 * gt.wellCapacity_e, 'Probe exposure saturates; reduce tProbe or luminance.');
rate_eps = mean(muProbe(:)) / tProbe;          % photo-electrons per second
tSat     = gt.wellCapacity_e / rate_eps;
fprintf('Photo-electron rate %.4g e-/s, well fills at t = %.4g s\n', rate_eps, tSat);

nLevels  = 50;
expTimes = linspace(tSat / 200, 1.3 * tSat, nLevels);

% Dark current needs long exposures (EMVA section 7): a separate dark
% series from 0.1 to 10 s, acquired per noise configuration below.
tDark = linspace(0.1, 10, 8);
darkSeriesFcn = @(noise) localDarkSeries(sensor, oiDark, tDark, gt, fpn, noise);

%% Section 1: validation ladder
ladder = { ...
    'shot only',            struct('shot',true, 'read',false,'dark',false,'fpn',false,'quantize',false,'clip',true); ...
    '+ quantization',       struct('shot',true, 'read',false,'dark',false,'fpn',false,'quantize',true, 'clip',true); ...
    '+ read noise',         struct('shot',true, 'read',true, 'dark',false,'fpn',false,'quantize',true, 'clip',true); ...
    '+ dark current',       struct('shot',true, 'read',true, 'dark',true, 'fpn',false,'quantize',true, 'clip',true); ...
    '+ DSNU / PRNU (all)',  struct('shot',true, 'read',true, 'dark',true, 'fpn',true, 'quantize',true, 'clip',true)};

fprintf('\n%-22s %10s %10s %10s %10s %10s\n', 'step', 'K (DN/e-)', 'read (e-)', 'dark(e-/s)', 'well (e-)', 'DR (dB)');
DRtrue = 20*log10(gt.wellCapacity_e / (0.5 + sqrt(0.25 + gt.readNoise_e^2 + (1/12)/gt.K_dn^2)));
fprintf('%-22s %10.4f %10.2f %10.1f %10.0f %10.1f\n', 'TRUE', gt.K_dn, gt.readNoise_e, ...
    gt.darkCurrent_eps, gt.wellCapacity_e, DRtrue);
for ii = 1:size(ladder, 1)
    rng(100);   % same random stream for every rung, so rows differ only by the added noise term
    data = emvaAcquire(sensor, oi, oiDark, expTimes, gt, fpn, ladder{ii, 2}, 1);
    data.darkSeries = darkSeriesFcn(ladder{ii, 2});
    est  = emvaAnalyze(data);
    fprintf('%-22s %10.4f %10.2f %10.1f %10.0f %10.1f\n', ladder{ii, 1}, est.K_dn, ...
        est.readNoise_e, est.darkCurrent_eps, est.wellCapacity_e, est.DR_dB);
end

%% Section 2: full chain with spatial nonuniformity
noiseAll = ladder{end, 2};
nAvg     = 64;                         % frames averaged for DSNU / PRNU
data     = emvaAcquire(sensor, oi, oiDark, expTimes, gt, fpn, noiseAll, 1);
data.darkSeries = darkSeriesFcn(noiseAll);

% Exposure closest to 50 % saturation
[~, iMid] = min(abs(data.mu_y - data.mu_yd - 0.5 * (data.mu_y(est.satIdx) - data.mu_yd(est.satIdx))));
data.avg.dark = emvaAverage(sensor, oiDark, expTimes(1),    gt, fpn, noiseAll, nAvg);
data.avg.mid  = emvaAverage(sensor, oi,     expTimes(iMid), gt, fpn, noiseAll, nAvg);

est = emvaAnalyze(data);

fprintf('\nFull chain, %d averaged frames for FPN\n', nAvg);
fprintf('%-18s %12s %12s %10s\n', 'parameter', 'true', 'estimated', 'error %');
emvaReport('K (DN/e-)',        gt.K_dn,            est.K_dn);
emvaReport('read noise (e-)',  gt.readNoise_e,     est.readNoise_e);
emvaReport('dark (e-/s)',      gt.darkCurrent_eps, est.darkCurrent_eps);
emvaReport('offset (DN)',      gt.analogOffset_e * gt.K_dn, est.analogOffset_dn);
emvaReport('full well (e-)',   gt.wellCapacity_e,  est.wellCapacity_e);
emvaReport('DR (dB)',          DRtrue,             est.DR_dB);
emvaReport('DSNU (e-)',        gt.dsnu_e,          est.dsnu_e);
emvaReport('PRNU (%)',         gt.prnu_pct,        est.prnu_pct);
fprintf('%-18s %12s %12.3g\n', 'linearity LE (%)', '0 (ideal)', est.LE_pct);

%% Figure 1: photon transfer curve
ieNewGraphWin;
plot(est.sig, est.s2net, 'ko', 'MarkerSize', 5); hold on
plot(est.sig(est.fitIdx), polyval(est.pfit, est.sig(est.fitIdx)), 'r-', 'LineWidth', 2);
plot(est.sig, gt.K_dn * est.sig, 'b--');
xline(est.sig(est.satIdx), 'k:', 'saturation');
xlabel('Net signal \mu_y - \mu_{y,dark} (DN)'); ylabel('\sigma_y^2 - \sigma_{y,dark}^2 (DN^2)');
legend({'measured', sprintf('fit, K = %.4f', est.K_dn), sprintf('true K = %.4f', gt.K_dn)}, 'Location', 'northwest');
title('Photon transfer curve'); grid on
saveas(gcf, fullfile(outDir, 'fig1_ptc.png'));

%% Figure 2: measured SNR vs theory
% The pair-difference variance is temporal only, so DSNU and PRNU cancel.
% The temporal model should match the data; the total model (one frame,
% FPN included) is what plotSensorSNR in ISETCam reports.
sig_e = est.sig / gt.K_dn;
s2q_e = 1/12 / gt.K_dn^2;
snrTemporal = sig_e ./ sqrt(sig_e + gt.readNoise_e^2 + s2q_e);
snrTotal    = sig_e ./ sqrt(sig_e + gt.readNoise_e^2 + s2q_e + (gt.prnu_pct/100 * sig_e).^2 + gt.dsnu_e^2);
ieNewGraphWin;
loglog(sig_e, est.snr, 'ko', 'MarkerSize', 5); hold on
loglog(sig_e, snrTemporal, 'r-', 'LineWidth', 2);
loglog(sig_e, snrTotal, 'm-.', 'LineWidth', 1.5);
loglog(sig_e, sqrt(sig_e), 'b--');
xlabel('Signal (e-)'); ylabel('SNR'); grid on
legend({'measured (temporal)', 'model: shot + read + ADC', 'model: + DSNU + PRNU', 'shot-noise limit'}, 'Location', 'northwest');
title('SNR vs signal');
saveas(gcf, fullfile(outDir, 'fig2_snr.png'));

%% Figure 3: PRNU / DSNU estimate vs number of averaged frames
% Naive estimate: spatial std of the averaged frame.  Photon and read
% noise inflate it until L is large.  EMVA subtracts the residual
% temporal variance s2/L and is unbiased even for small L.
Ls = [1 2 4 8 16 32 64];
prnuL = zeros(size(Ls)); dsnuL = zeros(size(Ls));
prnuNaive = zeros(size(Ls)); dsnuNaive = zeros(size(Ls));
for ii = 1:numel(Ls)
    d = data;
    d.avg.dark = emvaAverage(sensor, oiDark, expTimes(1),    gt, fpn, noiseAll, Ls(ii));
    d.avg.mid  = emvaAverage(sensor, oi,     expTimes(iMid), gt, fpn, noiseAll, Ls(ii));
    e = emvaAnalyze(d);
    prnuL(ii) = e.prnu_pct;        dsnuL(ii) = e.dsnu_e;
    prnuNaive(ii) = e.prnu_naive_pct; dsnuNaive(ii) = e.dsnu_naive_e;
end
ieNewGraphWin;
% y-axis starts below the truth so the EMVA curve and the true line are not
% pressed against the frame; x ticks at the actual L values.
subplot(1, 2, 1);
yline(gt.prnu_pct, 'r--', 'LineWidth', 1.5); hold on
semilogx(Ls, prnuNaive, 'bs--', Ls, prnuL, 'ko-', 'LineWidth', 1.2, 'MarkerSize', 7);
set(gca, 'XTick', Ls, 'XTickLabel', string(Ls), 'XScale', 'log');
ylim([0.85, max(prnuNaive) * 1.05]); xlim([0.8 80]);
xlabel('Frames averaged L'); ylabel('PRNU (%)'); grid on; title('PRNU estimate');
legend({'true value', 'naive', 'EMVA corrected'}, 'Location', 'northeast');
subplot(1, 2, 2);
yline(gt.dsnu_e, 'r--', 'LineWidth', 1.5); hold on
semilogx(Ls, dsnuNaive, 'bs--', Ls, dsnuL, 'ko-', 'LineWidth', 1.2, 'MarkerSize', 7);
set(gca, 'XTick', Ls, 'XTickLabel', string(Ls), 'XScale', 'log');
ylim([4.85, max(dsnuNaive) * 1.02]); xlim([0.8 80]);
xlabel('Frames averaged L'); ylabel('DSNU (e-)'); grid on; title('DSNU estimate');
legend({'true value', 'naive', 'EMVA corrected'}, 'Location', 'northeast');
saveas(gcf, fullfile(outDir, 'fig3_fpn_vs_L.png'));

%% Save
save(fullfile(outDir, 'emvaRun.mat'), 'gt', 'est', 'data', 'fpn', 'expTimes', 'Ls', 'prnuL', 'dsnuL', 'prnuNaive', 'dsnuNaive');
fprintf('\nSaved results and figures to %s\n', outDir);

%% Local functions
function ds = localDarkSeries(sensor, oiDark, tDark, gt, fpn, noise)
mu_yd = zeros(size(tDark));
for ii = 1:numel(tDark)
    Ad = emvaCapture(sensor, oiDark, tDark(ii), gt, fpn, noise);
    Bd = emvaCapture(sensor, oiDark, tDark(ii), gt, fpn, noise);
    mu_yd(ii) = emvaPairStats(Ad, Bd);
end
ds = struct('t', tDark, 'mu_yd', mu_yd);
end

function emvaReport(name, trueVal, estVal)
fprintf('%-18s %12.4g %12.4g %9.1f%%\n', name, trueVal, estVal, 100 * (estVal - trueVal) / trueVal);
end
