function out = scrambleBits(bits, init)
% Frame-synchronous scrambler, S(x) = x^7 + x^4 + 1 (Clause 17.3.5.4).
% init: 1x7 initial state [X1 ... X7]; all ones gives the standard's 127-bit sequence.
% The same function descrambles when given the same init.
bits = bits(:);
state = init(:).';
seq = zeros(numel(bits), 1);
for n = 1:numel(bits)
    seq(n) = xor(state(7), state(4));
    state = [seq(n) state(1:6)];
end
out = double(xor(bits, seq));
end
