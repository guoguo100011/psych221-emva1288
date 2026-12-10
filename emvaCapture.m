function [dn, mu_e] = emvaCapture(sensor, oi, expTime, gt, fpn, noise)
% Simulate one raw frame (DN) of a uniform field with an explicit noise chain
%
% Synopsis
%   [dn, mu_e] = emvaCapture(sensor, oi, expTime, gt, fpn, noise)
%
% Brief
%   ISETCam supplies the mean photo-electron image (noise flag 0).  This
%   function then applies the EMVA 1288 sensor model:
%
%     e  = Poisson((mu_photo + mu_dark) .* prnu) + dsnu + N(0, readNoise)
%     e  = min(e, wellCapacity)                % full-well clip
%     dn = floor((e + offset) * K_dn)          % black level, ADC
%
%   The fixed-pattern maps fpn.prnu and fpn.dsnu are generated once by the
%   caller (see emvaFPNCreate) so they are identical in every frame.  This
%   differs from ISETCam's sensorCompute, which redraws DSNU/PRNU on each
%   call (see noiseFPN.m).
%
% Input
%   sensor  - from emvaSensorCreate (noise flag 0)
%   oi      - optical image (bright or dark)
%   expTime - exposure time, seconds
%   gt      - ground-truth struct from emvaSensorCreate
%   fpn     - struct with fields prnu (gain map, mean 1) and dsnu (e-)
%   noise   - optional struct of logical switches, default all true:
%             shot, read, dark, fpn, quantize, clip
%
% Output
%   dn    - frame in digital numbers (double)
%   mu_e  - mean electron image before noise (photo + dark)
%
% See also
%   emvaSensorCreate, emvaFPNCreate, emvaAnalyze

if ~exist('noise', 'var') || isempty(noise), noise = struct; end
sw = {'shot', 'read', 'dark', 'fpn', 'quantize', 'clip'};
for ii = 1:numel(sw)
    if ~isfield(noise, sw{ii}), noise.(sw{ii}) = true; end
end

%% Mean photo-electrons from ISETCam
sensor = sensorSet(sensor, 'exp time', expTime);
sensor = sensorCompute(sensor, oi);
mu_e   = sensorGet(sensor, 'electrons');

if noise.dark, mu_e = mu_e + gt.darkCurrent_eps * expTime; end

%% Noise chain (electrons)
if noise.fpn, mu = mu_e .* fpn.prnu; else, mu = mu_e; end

if noise.shot, e = poissrnd(mu); else, e = mu; end
if noise.fpn,  e = e + fpn.dsnu; end
if noise.read, e = e + gt.readNoise_e * randn(size(e)); end

if noise.clip, e = min(e, gt.wellCapacity_e); end

%% Black level and ADC
dn = (e + gt.analogOffset_e) * gt.K_dn;
if noise.quantize, dn = floor(dn); end
if noise.clip, dn = min(max(dn, 0), gt.maxDN); end

end
