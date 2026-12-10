function est = emvaAnalyze(data, varargin)
% Apply the EMVA 1288 (Release 4.0, Linear) estimators to photon-transfer data
%
% Synopsis
%   est = emvaAnalyze(data, 'satFraction', 0.7)
%
% Input
%   data - struct produced by the acquisition loop in s_emvaRun:
%     t      1xL exposure times (s)
%     mu_y   1xL mean gray value, bright field (DN)
%     s2_y   1xL temporal variance, bright field (DN^2)
%     mu_yd  1xL mean gray value, dark (DN)
%     s2_yd  1xL temporal variance, dark (DN^2)
%     mu_p   optional 1xL photons per pixel (enables the QE estimate)
%     darkSeries optional struct (t, mu_yd) of long dark exposures for
%            the dark-current fit
%     avg    optional struct for spatial nonuniformity, with fields
%              dark.frame (L-frame average), dark.L, dark.mu, dark.s2
%              mid.frame,  mid.L,  mid.mu,  mid.s2   (~50 % saturation)
%
% Optional key/value
%   satFraction - upper limit of the linear fit region as a fraction of
%                 the saturation signal (EMVA uses 0.7)
%
% Output
%   est - struct of estimated parameters, in the same units/names as gt
%     K_dn, readNoise_e, darkCurrent_eps, analogOffset_dn, wellCapacity_e,
%     DR_dB, DR, SNRmax, mu_e_min, sigma_yd_dn, qe, LE_pct, dsnu_e, prnu_pct,
%     dsnu_naive_e, prnu_naive_pct (no temporal correction), plus
%     bookkeeping (satIdx, fitIdx, snr)
%
%   Note: the EMVA saturation capacity is by design below the physical
%   full well (Release 4.0 Sec. 2.7): it is the largest signal at which
%   clipping has not yet biased the statistics, a few percent under the
%   well for a Poisson-limited pixel.
%
% Description
%   Photon transfer: s2_y - s2_yd = K * (mu_y - mu_yd) in the linear
%   region, so the slope is the conversion gain K (DN/e-).
%
%   Saturation follows Release 4.0 Sec. 6.6: the exposure at which 0.1-0.2 %
%   of pixels reach the maximum digital value.  The saturation capacity is
%   the net signal there divided by K.  Dynamic range is mu_e.sat / mu_e.min,
%   where mu_e.min is the signal at which SNR = 1 (Eq. 27-28).
%
%   Dark current: slope of mu_yd against exposure time, divided by K.
%   The intercept is the black level (analog offset) in DN.
%
%   Read noise: dark temporal variance at the shortest exposure minus
%   quantization noise (1/12 DN^2) minus dark-current shot noise, then
%   divided by K^2.
%
%   DSNU1288 / PRNU1288: spatial variance of the L-frame averages, with
%   the residual temporal variance s2/L subtracted.
%
% See also
%   emvaCapture, emvaPairStats, s_emvaRun

p = inputParser;
p.addParameter('satFraction', 0.7, @isnumeric);
p.parse(varargin{:});
satFraction = p.Results.satFraction;

t     = data.t(:)';
mu_y  = data.mu_y(:)';   s2_y  = data.s2_y(:)';
mu_yd = data.mu_yd(:)';  s2_yd = data.s2_yd(:)';

sig   = mu_y - mu_yd;          % net signal (DN)
s2net = s2_y - s2_yd;          % photon-induced variance (DN^2)
% s2net = K · sig
%% Saturation (EMVA 1288 Release 4.0, Sec. 6.6)
% The saturation gray value is the mean at the exposure where 0.1-0.2 % of
% the pixels show the maximum possible digital value, so that clipping has
% not yet biased the mean or the variance.  The maximum possible value is
% the largest value observed over all levels (it may be below 2^k-1).
% Between the two exposure levels that bracket 0.15 %, the net signal is
% interpolated in log(fraction).  If no level reaches 0.1 %, the variance
% peak is used as a fallback and a warning is issued.
satTarget = 0.0015;
if isfield(data, 'fracMax') && any(data.fracMax > 0)
    fracMax = data.fracMax(:)';
    fracMax(data.yMax(:)' < max(data.yMax)) = 0;         % only pixels at the global maximum count
    iAbove = find(fracMax >= satTarget, 1);
    if isempty(iAbove)
        [~, satIdx] = max(s2_y); sigSat = sig(satIdx);
        warning('emvaAnalyze:saturation', 'No level reaches 0.15 %% clipped pixels; using variance peak.');
    else
        satIdx = iAbove;
        if iAbove > 1 && fracMax(iAbove - 1) > 0
            f0 = log(fracMax(iAbove - 1)); f1 = log(fracMax(iAbove)); w = (log(satTarget) - f0) / (f1 - f0);
            sigSat = sig(iAbove - 1) + w * (sig(iAbove) - sig(iAbove - 1));
        else
            sigSat = sig(iAbove);
        end
    end
else
    [~, satIdx] = max(s2_y); sigSat = sig(satIdx);
    warning('emvaAnalyze:saturation', 'No clipped-pixel data; using variance peak.');
end

%% Conversion gain: linear fit over 0 .. satFraction * saturation
fitIdx = find(sig > 0 & sig <= satFraction * sigSat);
if numel(fitIdx) < 3
    warning('emvaAnalyze:fitRegion', 'Only %d points in the fit region.', numel(fitIdx));
end
pfit = polyfit(sig(fitIdx), s2net(fitIdx), 1); % s2net = pfit(1)·sig + pfit(2)
K    = pfit(1);

%% Dark current and black level from dark means vs exposure time
% EMVA measures dark current with a separate, longer exposure series.
% If data.darkSeries (fields t, mu_yd) is present, use it.
if isfield(data, 'darkSeries') && ~isempty(data.darkSeries)
    pd = polyfit(data.darkSeries.t(:)', data.darkSeries.mu_yd(:)', 1);
else
    pd = polyfit(t, mu_yd, 1);
end
darkSlope_dn   = pd(1);          % DN/s
analogOffset_dn = pd(2);         % DN
darkCurrent_eps = darkSlope_dn / K;

%% Read noise from the shortest dark exposure
[tmin, iMin] = min(t);
s2q = 1/12;
s2read_dn = s2_yd(iMin) - s2q - K * darkSlope_dn * tmin;
readNoise_e = sqrt(max(s2read_dn, 0)) / K;

%% Full well, dynamic range and the other EMVA summary quantities
wellCapacity_e = sigSat / K;
wellPlateau_e  = max(sig) / K;                                    % diagnostic: mean plateau, not EMVA
SNRmax  = sqrt(wellCapacity_e);                                   % shot-noise limited
mu_e_min = 0.5 + sqrt(0.25 + readNoise_e^2 + s2q / K^2);           % absolute sensitivity threshold (SNR = 1)
DR      = wellCapacity_e / mu_e_min;                              % EMVA: saturation / threshold
DR_dB   = 20 * log10(DR);
sigma_yd_dn = sqrt(s2_yd(iMin));                                  % temporal dark noise in DN

%% Quantum efficiency: responsivity R = slope of signal vs photons, eta = R/K
qe = NaN;
if isfield(data, 'mu_p') && ~isempty(data.mu_p)
    x = data.mu_p(:)';
    pr = polyfit(x(fitIdx), sig(fitIdx), 1);
    qe = pr(1) / K;
else
    x = t;                                   % exposure time as the stimulus axis
end

%% Linearity error (EMVA 4.0 section 6.8)
% Linear fit of net signal vs exposure over 5 .. 95 % of saturation;
% LE is half the peak-to-peak relative deviation from the fit.
linIdx = find(sig >= 0.05 * sigSat & sig <= 0.95 * sigSat);
LE_pct = NaN;
if numel(linIdx) >= 3
    pl  = polyfit(x(linIdx), sig(linIdx), 1);
    dev = 100 * (sig(linIdx) - polyval(pl, x(linIdx))) ./ polyval(pl, x(linIdx));
    LE_pct = (max(dev) - min(dev)) / 2;
end

%% Spatial nonuniformity (EMVA section 8)
dsnu_e = NaN; prnu_pct = NaN; dsnu_naive_e = NaN; prnu_naive_pct = NaN;
if isfield(data, 'avg') && ~isempty(data.avg)
    d = data.avg.dark; m = data.avg.mid;
    % Naive: spatial std of the averaged frame, no temporal correction
    dsnu_naive_e   = sqrt(var(d.frame(:))) / K;
    prnu_naive_pct = 100 * sqrt(max(var(m.frame(:)) - var(d.frame(:)), 0)) / (m.mu - d.mu);
    % EMVA: subtract the residual temporal variance s2/L
    s2sp_dark = var(d.frame(:)) - d.s2 / d.L;
    s2sp_mid  = var(m.frame(:)) - m.s2 / m.L;
    dsnu_e    = sqrt(max(s2sp_dark, 0)) / K;
    prnu_pct  = 100 * sqrt(max(s2sp_mid - s2sp_dark, 0)) / (m.mu - d.mu);
end

%% SNR curve (measured) for plotting
snr = sig ./ sqrt(s2_y);

%% Pack
est = struct( ...
    'K_dn', K, ...
    'readNoise_e', readNoise_e, ...
    'darkCurrent_eps', darkCurrent_eps, ...
    'analogOffset_dn', analogOffset_dn, ...
    'wellCapacity_e', wellCapacity_e, ...
    'DR_dB', DR_dB, ...
    'DR', DR, ...
    'wellPlateau_e', wellPlateau_e, ...
    'SNRmax', SNRmax, ...
    'mu_e_min', mu_e_min, ...
    'sigma_yd_dn', sigma_yd_dn, ...
    'qe', qe, ...
    'LE_pct', LE_pct, ...
    'dsnu_e', dsnu_e, ...
    'prnu_pct', prnu_pct, ...
    'dsnu_naive_e', dsnu_naive_e, ...
    'prnu_naive_pct', prnu_naive_pct, ...
    'satIdx', satIdx, ...
    'fitIdx', fitIdx, ...
    'pfit', pfit, ...
    'sig', sig, ...
    's2net', s2net, ...
    'snr', snr);

end
