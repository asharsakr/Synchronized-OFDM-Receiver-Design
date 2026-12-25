function [y, g] = agc(r, p, opts)
% Automatic gain control with a hold band.
% Power: mean of |r|^2 over the last opts.win samples.
% Gain:  held while the output power stays in [target/band, target*band].
%        When it leaves, the gain follows the power for one window, so that it
%        ends on a full window of the new level. It is limited to opts.gmax.
% p is not used; it keeps the same call form as the other front-end blocks.
if nargin < 3, opts = struct(); end
if ~isfield(opts,'win'),    opts.win    = 64;  end
if ~isfield(opts,'target'), opts.target = 1;   end
if ~isfield(opts,'band'),   opts.band   = 2;   end   % +/- 3 dB
if ~isfield(opts,'gmax'),   opts.gmax   = 200; end   % 46 dB
r = r(:);  n = (1:numel(r)).';
c = [0; cumsum(abs(r).^2)];
Pin = (c(n+1) - c(max(n-opts.win,0)+1)) ./ min(n, opts.win);
Pin = max(Pin, 0);                     % guards against rounding below zero
g = zeros(size(r));  gain = 1;  left = 0;
for k = 1:numel(r)
    Pout = gain^2 * Pin(k);
    if Pout > opts.target*opts.band || Pout < opts.target/opts.band
        left = opts.win;                  % level changed: track it for one window
    end
    if left > 0
        gain = min(sqrt(opts.target/max(Pin(k), realmin)), opts.gmax);
        left = left - 1;
    end
    g(k) = gain;
end
y = g .* r;
end
