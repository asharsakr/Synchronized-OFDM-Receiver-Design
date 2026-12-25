function a = fxAngle(P, K, Wa)
% CORDIC (vectoring mode) angle of P in radians, using only shifts and adds.
%   K    number of iterations                          (default 12)
%   Wa   angle word length, range +-pi, step pi/2^(Wa-1)  (default 16)
% x and y use 16 bits after scaling by a power of two (this does not change the angle).
if nargin < 2, K = 12; end
if nargin < 3, Wa = 16; end
x = real(P);  y = imag(P);
if x == 0 && y == 0, a = 0; return; end
g = 2^(13 - floor(log2(max(abs(x), abs(y)))));     % largest input becomes 2^13..2^14
x = round(x*g);  y = round(y*g);
s = 2^(Wa-1);                                      % angle counts per pi
z = 0;
if x < 0                                           % rotate by 180 deg into the right half
    if y >= 0, z = s; else, z = -s; end
    x = -x;  y = -y;
end
for i = 0:K-1
    if y >= 0, d = 1; else, d = -1; end
    xn = x + d*floor(y/2^i);
    y  = y - d*floor(x/2^i);
    x  = xn;
    z  = z + d*round(atan(2^-i)/pi*s);             % table entry
end
a = z/s*pi;
end
