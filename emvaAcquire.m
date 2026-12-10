function data = emvaAcquire(sensor, oi, oiDark, t, gt, fpn, noise, nPairs)
% Simulate pairs of bright and dark frames at each exposure; return statistics
%
% Synopsis
%   data = emvaAcquire(sensor, oi, oiDark, t, gt, fpn, noise, nPairs)
%
% Output
%   data.t, data.mu_y, data.s2_y, data.mu_yd, data.s2_yd (1 x numel(t))
%   data.mu_p  photons per pixel at each exposure
%
% See also
%   emvaCapture, emvaPairStats, emvaAnalyze

if ~exist('nPairs', 'var') || isempty(nPairs), nPairs = 1; end
L = numel(t);
data = struct('t', t(:)', 'mu_y', zeros(1, L), 's2_y', zeros(1, L), ...
    'mu_yd', zeros(1, L), 's2_yd', zeros(1, L), 'yMax', zeros(1, L), 'fracMax', zeros(1, L));
for ii = 1:L
    mu = 0; s2 = 0; mud = 0; s2d = 0; ymx = 0; frac = 0;
    for pp = 1:nPairs
        A  = emvaCapture(sensor, oi,     t(ii), gt, fpn, noise);
        B  = emvaCapture(sensor, oi,     t(ii), gt, fpn, noise);
        Ad = emvaCapture(sensor, oiDark, t(ii), gt, fpn, noise);
        Bd = emvaCapture(sensor, oiDark, t(ii), gt, fpn, noise);
        [m, v]   = emvaPairStats(A, B);   mu  = mu  + m; s2  = s2  + v;
        [md, vd] = emvaPairStats(Ad, Bd); mud = mud + md; s2d = s2d + vd;
        % EMVA 4.0 saturation criterion (Sec. 6.6): fraction of pixels at the
        % largest digital value seen in this pair.  emvaAnalyze compares the
        % per-level maximum with the global maximum before using it.
        ymx  = max([ymx, A(:)', B(:)']);
        frac = frac + (nnz(A == max(A(:))) + nnz(B == max(B(:)))) / (2 * numel(A));
    end
    data.mu_y(ii)  = mu / nPairs;  data.s2_y(ii)  = s2 / nPairs;
    data.mu_yd(ii) = mud / nPairs; data.s2_yd(ii) = s2d / nPairs;
    data.yMax(ii)  = ymx;          data.fracMax(ii) = frac / nPairs;
end
data.mu_p = emvaPhotons(oi, gt, data.t);

end
