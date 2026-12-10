function mu_p = emvaPhotons(oi, gt, expTime)
% Mean number of photons per pixel for the uniform optical image
%
% Synopsis
%   mu_p = emvaPhotons(oi, gt, expTime), μ_p = ∫E(λ)dλ × A_pixel × t
%
% Brief
%   EMVA 1288 expresses exposure in photons per pixel. The oi irradiance
%   is photons/(s m^2 nm); integrate over wavelength, multiply by pixel
%   area and exposure time.  Uses the central region of the oi to avoid
%   the padded border.
%
% See also
%   emvaAnalyze

photons = oiGet(oi, 'photons');                 % rows x cols x wave
bw      = oiGet(oi, 'bin width');               % nm
[r, c, ~] = size(photons);
rr = round(r/4):round(3*r/4); cc = round(c/4):round(3*c/4);
irr = squeeze(mean(mean(photons(rr, cc, :), 1), 2));   % photons/(s m^2 nm)
mu_p = sum(irr) * bw * gt.pixelArea * expTime(:)'; % μ_p = ∫E(λ)dλ × A_pixel × t

end
