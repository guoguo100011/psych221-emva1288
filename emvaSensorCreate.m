function [sensor, oi, oiDark, gt] = emvaSensorCreate(gt)
% Build a monochrome ISETCam sensor plus uniform bright/dark optical images
%
% Synopsis
%   [sensor, oi, oiDark, gt] = emvaSensorCreate(gt)
%
% Brief
%   The sensor is configured with the ground-truth parameters in gt, and
%   its noise flag is set to 0.  emvaCapture uses this sensor only to
%   obtain the mean photo-electron image; all noise is added there with
%   fixed-pattern maps that stay constant across frames.
%
% Input
%   gt - struct of ground-truth parameters (any missing field is
%        filled with a default):
%     K_e            conversion gain, volts per electron
%     wellCapacity_e full-well capacity, electrons
%     readNoise_e    read noise std, electrons
%     darkCurrent_eps dark current, electrons per second
%     dsnu_e         DSNU std, electrons (additive offset map)
%     prnu_pct       PRNU std, percent of gain
%     analogOffset_e analog offset (black level), electrons
%     nbits          ADC bits
%     K_dn           optional, DN per electron. If empty it is derived so
%                    that full well + black level reaches the ADC maximum.
%     pixelSize      pixel pitch, meters (fill factor is set to 1)
%     qe             flat spectral quantum efficiency (fraction)
%     wave           optional wavelength samples (nm); default ISETCam
%                    400:10:700.  A scalar gives a monochromatic source.
%     sensorSize     [rows cols]
%     photonRadiance scene radiance, photons/(s sr m^2 nm), bright field
%
% Output
%   sensor  - ISETCam monochrome sensor, noise flag 0
%   oi      - uniform optical image (bright field)
%   oiDark  - uniform optical image at essentially zero luminance
%   gt      - input struct with defaults filled and derived fields:
%     K_dn   conversion gain in DN per electron (EMVA K)
%     maxDN  2^nbits - 1
%
% See also
%   emvaCapture, emvaAnalyze, s_emvaRun

%% Defaults
def = struct( ...
    'K_e',             2e-4, ...   % V/e-  (0.2 mV/e-)
    'wellCapacity_e',  10000, ...
    'readNoise_e',     3, ...
    'darkCurrent_eps', 20, ...
    'dsnu_e',          5, ...
    'prnu_pct',        1.0, ...
    'analogOffset_e',  50, ...
    'nbits',           12, ...
    'K_dn',            [], ...
    'pixelSize',       2.8e-6, ...
    'qe',              0.5, ...
    'wave',            [], ...
    'sensorSize',      [256 256], ...
    'photonRadiance',  2e19);     % photons/(s sr m^2 nm); ~1e7 e-/s for a 3 nm band, 2.74 um pixel, f/4
fn = fieldnames(def);
for ii = 1:numel(fn)
    if ~isfield(gt, fn{ii}) || isempty(gt.(fn{ii})), gt.(fn{ii}) = def.(fn{ii}); end
end

%% Sensor
sensor = sensorCreate('monochrome');
sensor = sensorSet(sensor, 'size', gt.sensorSize);
sensor = sensorSet(sensor, 'pixel size same fill factor', gt.pixelSize);
sensor = sensorSet(sensor, 'pixel fill factor', 1);
if ~isempty(gt.wave)
    % Narrowband operation. A single wavelength sample drops the spectral
    % dimension of the image data, which ISETCam's SignalCurrentDensity
    % does not handle, so a scalar is expanded to a 3 nm band. sensorSet
    % 'wave' interpolates the filters with zero fill outside 400-700 nm,
    % so the filter, IR filter and QE are set explicitly afterwards.
    if isscalar(gt.wave), gt.wave = gt.wave + (-1:1); end
    sensor = sensorSet(sensor, 'wave', gt.wave(:));
end
wave   = sensorGet(sensor, 'wave');
sensor = sensorSet(sensor, 'filter spectra', ones(numel(wave), 1));
sensor = sensorSet(sensor, 'ir filter', ones(numel(wave), 1));
sensor = sensorSet(sensor, 'pixel spectral qe', gt.qe * ones(numel(wave), 1));

sensor = sensorSet(sensor, 'pixel conversion gain', gt.K_e);
sensor = sensorSet(sensor, 'pixel voltage swing', gt.K_e * gt.wellCapacity_e);
sensor = sensorSet(sensor, 'pixel read noise volts', 0);
sensor = sensorSet(sensor, 'pixel dark voltage', 0);
sensor = sensorSet(sensor, 'dsnu level', 0);
sensor = sensorSet(sensor, 'prnu level', 0);
sensor = sensorSet(sensor, 'quantization method', 'analog');
sensor = sensorSet(sensor, 'noise flag', 0);

%% Uniform scenes and optical images (scene fov > sensor fov)
fov = sensorGet(sensor, 'fov') * 1.5;

scene = sceneCreate('uniform ee', 32, wave);
% Luminance is undefined for UV, so scale the photon radiance directly to
% give a fixed photon rate per unit wavelength.
scene = sceneSet(scene, 'photons', gt.photonRadiance * ones(size(sceneGet(scene, 'photons'))));
scene = sceneSet(scene, 'fov', fov);

oi = oiCreate('default', [], [], 0);
oi = oiSet(oi, 'optics offaxis method', 'skip');
oi = oiCompute(oi, scene);

% Dark field: 1e-12 of the bright radiance (~1e-5 e-/s), far below any
% dark current of interest.
sceneDark = sceneSet(scene, 'photons', 1e-12 * sceneGet(scene, 'photons'));
oiDark = oiCompute(oi, sceneDark);

%% Derived
gt.maxDN = 2^gt.nbits - 1;
if isempty(gt.K_dn)
    % DN per electron, chosen so that full well plus black level just
    % reaches the ADC maximum. The ADC then never clips before the well.
    gt.K_dn = gt.maxDN / (gt.wellCapacity_e + gt.analogOffset_e);
end
gt.wave = wave;
gt.pixelArea = sensorGet(sensor, 'pixel area');   % m^2

end
