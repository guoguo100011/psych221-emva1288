%% Simulate two published EMVA 1288 cameras and compare with their data sheets
%
% Cameras (both Baumer, Sony Pregius S sensors, 2.74 um pixels, Mono12,
% gain 1, black level 39 DN):
%
%   1. VLXT-83UV.I (Sony IMX487, UV-sensitive).  EMVA 1288 Release 4.0
%      Linear data sheet mACC2P0013, 01.07.2024, five operation points (OP)
%      at 280, 369, 413, 475 and 540 nm.
%      https://media.baumer.com/mamfile_2179978.pdf
%   2. VCXG-204M (Sony IMX541, visible).  EMVA 1288 Release 3.1 summary
%      sheet, SN 700006814363, 05.07.2021, one OP at 536 nm.
%      https://media.baumer.com/EMVA_VCXG-204M_CID%20014003_External.pdf
%
% For each OP the sheet's *measured* values (K, sigma_d, mu_e.sat, DSNU,
% PRNU, QE, black level, dark current) are entered as the ground truth of
% the simulator, with a monochromatic source at the OP centroid
% wavelength.  The EMVA protocol is then run on the simulated frames and
% every reported summary quantity is recomputed and compared with the
% sheet.  The second camera checks that the result does not depend on one
% sensor, one wavelength band, or one release of the standard.
%
% Release 3.1 -> 4.0 conversions for camera 2 (see opTbl comments):
%   * LE: 3.1 reports LEmin/LEmax (-0.32 % / +0.61 %); the 4.0 half
%     peak-to-peak value is (0.61 + 0.32)/2 = 0.465 %.
%   * Dark current: 3.1 gives two estimates, from the dark mean (0.1 e-/s)
%     and from the dark variance (4.1 e-/s).  The 40x ratio indicates
%     on-chip black-level clamping; the variance-based value is the
%     physical dark current and is used here.
%
% What this can and cannot show:
%   * It checks that the EMVA estimators, applied to an ideal linear
%     sensor with the sheet's parameters, reproduce the sheet's summary
%     numbers.  Agreement means the sheet is self-consistent with the
%     EMVA model and our implementation of the protocol is correct.
%   * It cannot validate the sheets' primary measurements themselves
%     (those require the physical cameras).
%
% Note on camera 1, OP1 (280 nm): the sheet's K is 0.464 DN/e-, 14 % above
% the other four OPs (~0.407).  K is an electronic quantity and should not
% depend on wavelength; the apparent increase is what the photon transfer
% method returns when the quantum yield exceeds one electron per absorbed
% photon (variance grows faster than the mean), which is expected for UV
% photons in silicon (E > ~3.6 eV at 280 nm is 4.4 eV).  We simulate OP1
% with the sheet's K as given.
%
% Outputs: comparison table (6 OPs), Figures 5-8 in the write-up
% (baumer_fig1..4 in local/emva), emvaBaumer.mat.
%
% See also
%   s_emvaRun, s_emvaSweep, emvaSensorCreate, emvaAcquire, emvaAnalyze

%%
ieInit;
rng(5);

outDir = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'local', 'emva');
if ~exist(outDir, 'dir'), mkdir(outDir); end

%% Data sheet values (both cameras: gain 1, black level 39 DN, 2.74 um, Mono12)
%
% Rows 1-5: VLXT-83UV.I (Sony IMX487), EMVA 1288 Release 4.0 Linear, sheet
%   mACC2P0013, 01.07.2024, https://media.baumer.com/mamfile_2179978.pdf
%   Dark current is reported only at 540 nm; the other rows reuse it.
% Row 6:    VCXG-204M (Sony IMX541), EMVA 1288 Release 3.1, SN 700006814363,
%   05.07.2021, https://media.baumer.com/EMVA_VCXG-204M_CID%20014003_External.pdf
%   Release 3.1 reports LEmin/LEmax (-0.32 % / +0.61 %); the 4.0 half
%   peak-to-peak value is (0.61+0.32)/2 = 0.465 %.  The sheet gives two
%   dark-current estimates: from the dark mean (0.1 e-/s) and from the dark
%   variance (4.1 e-/s).  The 40x difference indicates black-level clamping
%   in the camera; the variance-based value is the physical dark current and
%   is used here.
%
%        wave   K_dn    sig_d  sig_yd  SNRmax mu_e_min mu_e_sat  DR    DR_dB  DSNU   PRNU   dark  QE     LE      cam
opTbl = [280  0.4639  2.45   1.17    91.9   3.07     8438     2746  68.77  0.859  0.461  NaN   0.346  0.18    1; ...
         369  0.4123  2.65   1.13    97.7   3.28     9554     2911  69.28  0.471  0.453  NaN   0.451  0.09    1; ...
         413  0.4081  2.67   1.13    98.2   3.31     9645     2914  69.29  0.474  0.444  NaN   0.532  0.09    1; ...
         475  0.4071  2.68   1.13    98.3   3.32     9668     2916  69.30  0.473  0.401  NaN   0.568  0.05    1; ...
         540  0.4068  2.69   1.13    98.1   3.32     9617     2895  69.23  0.476  0.375  8.20  0.544  0.10    1; ...
         536  0.408   2.33   1.00    98     2.99     9572     3202  70.1   1.55   0.67   4.1   0.711  0.465   2];
opNames = {'wave', 'K_dn', 'sigma_d_e', 'sigma_yd_dn', 'SNRmax', 'mu_e_min', 'mu_e_sat', ...
    'DR', 'DR_dB', 'DSNU_e', 'PRNU_pct', 'darkCurrent', 'qe', 'LE_pct', 'cam'};
camNames = {'VLXT-83UV.I / IMX487', 'VCXG-204M / IMX541'};
nOP = size(opTbl, 1);
ds = cell2struct(num2cell(opTbl), opNames, 2)';       % 1 x nOP struct array
blackLevel_dn = 39; pixelSize = 2.74e-6; nbits = 12;

% The IMX487 sheet does not report dark current for OP1-4; use the OP5 value.
for ii = 1:nOP, if isnan(ds(ii).darkCurrent), ds(ii).darkCurrent = 8.20; end, end

%% Protocol settings
noiseAll = struct('shot', true, 'read', true, 'dark', true, 'fpn', true, 'quantize', true, 'clip', true);
noNoise  = struct('shot', false, 'read', false, 'dark', false, 'fpn', false, 'quantize', false, 'clip', false);
nAvg   = 32;
tDark  = linspace(0.1, 10, 12);

est = struct([]);
for op = 1:nOP
    d = ds(op);
    gt = struct( ...
        'K_dn',            d.K_dn, ...
        'K_e',             1e-4, ...                       % V/e-, internal only
        'wellCapacity_e',  d.mu_e_sat, ...
        'readNoise_e',     d.sigma_d_e, ...
        'darkCurrent_eps', d.darkCurrent, ...
        'dsnu_e',          d.DSNU_e, ...
        'prnu_pct',        d.PRNU_pct, ...
        'analogOffset_e',  blackLevel_dn / d.K_dn, ...
        'nbits',           nbits, ...
        'pixelSize',       pixelSize, ...
        'qe',              d.qe, ...
        'wave',            d.wave, ...                      % monochromatic source
        'sensorSize',      [256 256]);
    [sensor, oi, oiDark, gt] = emvaSensorCreate(gt);
    fpn = emvaFPNCreate(gt);

    % Exposure series, dense near saturation
    tProbe = 1e-5;
    [~, muProbe] = emvaCapture(sensor, oi, tProbe, gt, fpn, noNoise);
    tSat = gt.wellCapacity_e / (mean(muProbe(:)) / tProbe);
    expTimes = tSat * [linspace(1/200, 0.85, 35), linspace(0.87, 1.3, 15)];

    data = emvaAcquire(sensor, oi, oiDark, expTimes, gt, fpn, noiseAll, 1);

    % Dark current: separate long dark series (EMVA section 7)
    mu_yd_long = zeros(size(tDark));
    for ii = 1:numel(tDark)
        Ad = emvaCapture(sensor, oiDark, tDark(ii), gt, fpn, noiseAll);
        Bd = emvaCapture(sensor, oiDark, tDark(ii), gt, fpn, noiseAll);
        mu_yd_long(ii) = emvaPairStats(Ad, Bd);
    end
    data.darkSeries = struct('t', tDark, 'mu_yd', mu_yd_long);

    % Spatial nonuniformity at dark and ~50 % saturation
    e0 = emvaAnalyze(data);
    [~, iMid] = min(abs(e0.sig - 0.5 * e0.sig(e0.satIdx)));
    data.avg.dark = emvaAverage(sensor, oiDark, expTimes(1),    gt, fpn, noiseAll, nAvg);
    data.avg.mid  = emvaAverage(sensor, oi,     expTimes(iMid), gt, fpn, noiseAll, nAvg);

    e = emvaAnalyze(data);
    e.wave = d.wave; e.gt = gt; e.data = data;
    if isempty(est), est = e; else, est(op) = e; end
    fprintf('OP%d (%d nm) done: K %.4f  sigma_d %.2f  sat %.0f  QE %.3f\n', op, d.wave, e.K_dn, e.readNoise_e, e.wellCapacity_e, e.qe);
end

%% Comparison table: one column per operation point, sheet / simulated
quant = { ...
    'K (DN/e-)',           'K_dn',        'K_dn'; ...
    'sigma_d (e-)',        'sigma_d_e',   'readNoise_e'; ...
    'sigma_y.dark (DN)',   'sigma_yd_dn', 'sigma_yd_dn'; ...
    'SNRmax',              'SNRmax',      'SNRmax'; ...
    'mu_e.min (e-)',       'mu_e_min',    'mu_e_min'; ...
    'mu_e.sat (e-)',       'mu_e_sat',    'wellCapacity_e'; ...
    'DR (dB)',             'DR_dB',       'DR_dB'; ...
    'DSNU1288 (e-)',       'DSNU_e',      'dsnu_e'; ...
    'PRNU1288 (%)',        'PRNU_pct',    'prnu_pct'; ...
    'QE',                  'qe',          'qe'; ...
    'LE (%)',              'LE_pct',      'LE_pct'; ...
    'dark current (e-/s)', 'darkCurrent', 'darkCurrent_eps'};

fprintf('\nBaumer data sheets (top) vs. EMVA protocol on simulated frames (bottom)\n');
camLbl = {'IMX487', 'IMX541'};
fprintf('%-20s', 'camera');   fprintf('%12s', camLbl{[ds.cam]}); fprintf('\n');
fprintf('%-20s', 'quantity'); fprintf('%9d nm', [ds.wave]); fprintf('\n');
diffPct = zeros(size(quant, 1), nOP);
for q = 1:size(quant, 1)
    sheet = [ds.(quant{q, 2})]; sim = [est.(quant{q, 3})];
    diffPct(q, :) = 100 * (sim - sheet) ./ sheet;
    fprintf('%-20s', quant{q, 1}); fprintf('%12.4g', sheet); fprintf('\n');
    fprintf('%-20s', '   simulated');     fprintf('%12.4g', sim);   fprintf('\n');
end
fprintf('\nMean |difference| over all %d operation points (%%):\n', nOP);
for q = 1:size(quant, 1), fprintf('%-20s %6.1f\n', quant{q, 1}, mean(abs(diffPct(q, :)))); end

%% Figure 1: photon transfer curve, IMX487 at 540 nm, in the data sheet's format
iFig = find([ds.cam] == 1 & [ds.wave] == 540, 1);
e = est(iFig); dat = e.data;
ieNewGraphWin;
plot(e.sig, dat.s2_y, 'ko', 'MarkerSize', 4); hold on
xf = [0, e.sig(e.satIdx)];
plot(xf, polyval(e.pfit, xf) + dat.s2_yd(1), 'r-', 'LineWidth', 1.5);
xline(e.sig(e.satIdx), 'k:', 'saturation');
xlim([0 4000]); grid on
xlabel('mean - dark value (DN)'); ylabel('variance digital value (DN^2)');
title({sprintf('Photon transfer, simulated IMX487 at %d nm', e.wave), sprintf('var(dark) = %.2f DN^2,  K = %.4f DN/e^-', dat.s2_yd(1), e.K_dn)});
legend({'mono data', 'mono fit'}, 'Location', 'northwest');
saveas(gcf, fullfile(outDir, 'baumer_fig1_ptc.png'));

%% Figure 2: SNR vs photons per pixel, OP5, in the data sheet's format
pp = logspace(0, 6, 200);
mu_e_th = e.qe * pp;
snrFitTemporal = mu_e_th ./ sqrt(mu_e_th + e.readNoise_e^2 + (1/12) / e.K_dn^2);
snrFitTotal    = mu_e_th ./ sqrt(mu_e_th + e.readNoise_e^2 + (1/12) / e.K_dn^2 + e.dsnu_e^2 + (e.prnu_pct/100 * mu_e_th).^2);
ieNewGraphWin;
loglog(dat.mu_p, e.snr, 'ko', 'MarkerSize', 4); hold on
loglog(pp, snrFitTemporal, 'r-', 'LineWidth', 1.5);
loglog(pp, snrFitTotal, 'm--', 'LineWidth', 1.2);
loglog(pp, sqrt(pp), 'b:', 'LineWidth', 1.2);
yline(1, 'k:', 'threshold SNR = 1');
xline(e.wellCapacity_e / e.qe, 'k:', 'saturation');
xlim([1 1e6]); ylim([0.5 1000]); grid on
xlabel('exposure (photons/pixel)'); ylabel('SNR');
legend({'mono SNR (simulated)', 'mono fit', 'mono fit total', 'theor. limit'}, 'Location', 'northwest');
title(sprintf('SNR, simulated IMX487 at %d nm', e.wave));
saveas(gcf, fullfile(outDir, 'baumer_fig2_snr.png'));

%% Figure 3: sheet vs simulated across wavelength for K, QE, sigma_d, mu_e.sat
% IMX487 (5 wavelengths) as connected lines; IMX541 (one point) as separate markers.
ieNewGraphWin;
pairs = {'K_dn', 'K_dn', 'K (DN/e-)'; 'qe', 'qe', 'QE'; 'sigma_d_e', 'readNoise_e', '\sigma_d (e-)'; 'mu_e_sat', 'wellCapacity_e', '\mu_{e.sat} (e-)'};
i1 = [ds.cam] == 1; i2 = [ds.cam] == 2;
w = [ds.wave]; ew = [est.wave];
for k = 1:4
    subplot(2, 2, k); hold on
    sheet = [ds.(pairs{k, 1})]; sim = [est.(pairs{k, 2})];
    plot(w(i1), sheet(i1), 'rs-', ew(i1), sim(i1), 'ko--', 'LineWidth', 1.2);
    plot(w(i2), sheet(i2), 'r^', ew(i2), sim(i2), 'kd', 'MarkerSize', 9, 'LineWidth', 1.2);
    xlabel('wavelength (nm)'); ylabel(pairs{k, 3}); grid on
    if k == 1, legend({'IMX487 sheet', 'IMX487 simulated', 'IMX541 sheet', 'IMX541 simulated'}, 'Location', 'best'); end
end
saveas(gcf, fullfile(outDir, 'baumer_fig3_vs_wavelength.png'));

%% Figure 4: IMX541 (VCXG-204M) PTC and SNR in the data sheet's format
iFig2 = find([ds.cam] == 2, 1);
e2 = est(iFig2); dat2 = e2.data;
ieNewGraphWin;
subplot(1, 2, 1);
plot(e2.sig, dat2.s2_y - dat2.s2_yd, 'ko', 'MarkerSize', 4); hold on
xf = [0, e2.sig(e2.satIdx)];
plot(xf, polyval(e2.pfit, xf), 'r-', 'LineWidth', 1.5);
xline(e2.sig(e2.satIdx), 'k:', 'saturation');
xlim([0 4000]); grid on
xlabel('mean - dark value (DN)'); ylabel('variance digital - dark value (DN^2)');
title({sprintf('IMX541, %d nm', e2.wave), sprintf('var(dark) = %.2f DN^2,  K = %.4f', dat2.s2_yd(1), e2.K_dn)}, 'FontSize', 10);
subplot(1, 2, 2);
mu_e_th2 = e2.qe * pp;
loglog(dat2.mu_p, e2.snr, 'ko', 'MarkerSize', 4); hold on
loglog(pp, mu_e_th2 ./ sqrt(mu_e_th2 + e2.readNoise_e^2 + (1/12) / e2.K_dn^2), 'r-', 'LineWidth', 1.5);
loglog(pp, mu_e_th2 ./ sqrt(mu_e_th2 + e2.readNoise_e^2 + (1/12) / e2.K_dn^2 + e2.dsnu_e^2 + (e2.prnu_pct/100 * mu_e_th2).^2), 'm--');
loglog(pp, sqrt(pp), 'b:');
yline(1, 'k:'); xline(e2.wellCapacity_e / e2.qe, 'k:', 'saturation');
xlim([1 1e6]); ylim([0.5 1000]); grid on
xlabel('irradiation (photons/pixel)'); ylabel('SNR'); title({'IMX541 SNR', ''}, 'FontSize', 10);
saveas(gcf, fullfile(outDir, 'baumer_fig4_imx541.png'));

%% Save
save(fullfile(outDir, 'emvaBaumer.mat'), 'ds', 'est', 'diffPct', 'quant', 'camNames');
fprintf('\nSaved results and figures to %s\n', outDir);
