function bits = viterbiDecode(llr)
% Soft-decision Viterbi decoder for the rate 1/2, K = 7 code (g0 = 133, g1 = 171 octal).
% llr: soft values in encoder output order A0 B0 A1 B1 ..., positive means bit 1.
% Assumes the encoder starts in state 0 and the trellis ends in state 0 (tail bits).
llr = llr(:);  T = numel(llr)/2;
g0 = [1 0 1 1 0 1 1];  g1 = [1 1 1 1 0 0 1];
sNew = (0:63).';  u = floor(sNew/32);  p0 = 2*mod(sNew,32);  % predecessors p0 and p0+1
sgn = zeros(64,2,2);                                   % sign of A and B for each (state, branch)
for br = 0:1
    ps = p0 + br;
    for k = 1:64
        x = zeros(1,6);
        for i = 1:6, x(i) = bitget(ps(k), 7-i); end
        reg = [u(k) x];
        sgn(k,br+1,1) = 2*mod(sum(g0.*reg),2) - 1;
        sgn(k,br+1,2) = 2*mod(sum(g1.*reg),2) - 1;
    end
end
pm = -inf(64,1);  pm(1) = 0;
dec = false(64,T);
for t = 1:T
    la = llr(2*t-1);  lb = llr(2*t);
    c0 = pm(p0+1) + sgn(:,1,1)*la + sgn(:,1,2)*lb;
    c1 = pm(p0+2) + sgn(:,2,1)*la + sgn(:,2,2)*lb;
    sel = c1 > c0;
    pm = max(c0, c1);
    dec(:,t) = sel;
end
bits = zeros(T,1);  s = 0;                              % traceback from state 0
for t = T:-1:1
    bits(t) = floor(s/32);
    s = 2*mod(s,32) + dec(s+1,t);
end
end
