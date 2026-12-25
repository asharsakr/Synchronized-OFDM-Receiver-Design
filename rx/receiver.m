function [bits, out] = receiver(r, p)
% Full receiver: detection, coarse CFO, LTF timing, fine CFO, back end.
% bits is [] and out.found is false if no packet is detected.
bits = [];
r = agc(r, p);                          % level control before detection
[found, dSTF] = detectPacket(r, p);
out = struct('found', found);
if ~found, return; end
[rxc, cfoC] = coarseCFO(r, dSTF, p);
dLTF = ltfTiming(rxc, p, [dSTF, dSTF+400]);
[rxf, cfoF] = fineCFO(rxc, dLTF, p);
[bits, out] = backEnd(rxf, p, struct('dLTF', dLTF));
out.found = true;  out.cfoHz = cfoC + cfoF;
end
