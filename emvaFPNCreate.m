function fpn = emvaFPNCreate(gt)
% Draw the fixed-pattern noise maps once so they are constant across frames
%
% Synopsis
%   fpn = emvaFPNCreate(gt)
%
% Output
%   fpn.prnu - multiplicative gain map, mean 1, std gt.prnu_pct/100
%   fpn.dsnu - additive offset map in electrons, std gt.dsnu_e
%
% See also
%   emvaCapture

sz = gt.sensorSize;
fpn.prnu = 1 + randn(sz) * gt.prnu_pct / 100;
fpn.dsnu = randn(sz) * gt.dsnu_e;

end
