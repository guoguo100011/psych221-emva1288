function [mu, s2] = emvaPairStats(A, B)
% EMVA 1288 mean and temporal variance from a pair of frames
%
% Synopsis
%   [mu, s2] = emvaPairStats(A, B)
%
% Brief
%   mu is the mean gray value over both frames.  s2 is the temporal
%   variance estimated from the difference frame, which cancels the fixed
%   pattern: s2 = var(A - B)/2.  Using var (rather than mean of squares)
%   also removes any small mean difference between the two frames.
%
% See also
%   emvaAnalyze

mu = (mean(A(:)) + mean(B(:))) / 2;
d  = A(:) - B(:);
s2 = var(d) / 2; % Var(A−B) = Var(A)+Var(B) = 2σ²

end
