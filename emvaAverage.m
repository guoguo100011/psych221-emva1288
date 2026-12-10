function avg = emvaAverage(sensor, oi, t, gt, fpn, noise, L)
% Average L frames at one exposure for the spatial nonuniformity estimate
%
% Synopsis
%   avg = emvaAverage(sensor, oi, t, gt, fpn, noise, L)
%
% Output
%   avg.frame  L-frame average
%   avg.L      number of frames
%   avg.mu     mean gray value (from the first pair)
%   avg.s2     temporal variance (from the first pair)
%
% See also
%   emvaCapture, emvaAnalyze

acc = 0;
frames = cell(1, 2);
for ii = 1:L
    f = emvaCapture(sensor, oi, t, gt, fpn, noise);
    acc = acc + f;
    if ii <= 2, frames{ii} = f; end
end
if L == 1, frames{2} = emvaCapture(sensor, oi, t, gt, fpn, noise); end
[avg.mu, avg.s2] = emvaPairStats(frames{1}, frames{2});
avg.frame = acc / L;
avg.L = L;

end
