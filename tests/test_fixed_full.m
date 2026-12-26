function test_fixed_full()
% Tests for the Day-4 "combine the fixed-point parts" chain: backEndFixed (chains
% ltfTimingFixed, cpTimingFixed, estimateChannelFixed, recoverDataFixed) and receiverFixed
% (backEndFixed fed by fxReceiver's fixed front end: fxDetect, fxCorr, fxAngle).
here = fileparts(mfilename('fullpath'));  root = fileparts(here);
addpath(root, fullfile(root,'tx'), fullfile(root,'rx'), fullfile(root,'channel'), fullfile(root,'fixed'));
p = params();  rng(23);
bits = randi([0 1], 8*p.psduBytes, 1);
[tx, info] = transmitter(bits, p);
taps5 = [1, 0.6+0.2j, 0.4, -0.3j, 0.2];

%% backEndFixed, oracle timing
dly = 123;
r = channel(tx, p, struct('delay', dly, 'taps', taps5, 'snrDb', 20));
[bFloat, dFloat] = backEnd(r, p, struct('dLTF', dly+info.ltfStart));
[bFixed, dFixed] = backEndFixed(r, p, struct('dLTF', dly+info.ltfStart));
check('backEndFixed, oracle timing: zero bit errors at 20 dB', isequal(bFixed, bits));
check('backEndFixed, oracle timing: shift lies in the ISI-free range -12...0', ...
      dFixed.shift >= -12 && dFixed.shift <= 0);
stageSum = dFixed.nOvfStages.ltf + dFixed.nOvfStages.cp + ...
           dFixed.nOvfStages.channel + dFixed.nOvfStages.recovery;
check('backEndFixed: overflow stages sum to the total', stageSum == dFixed.nOvf);

%% backEndFixed, self-timed (own ltfTimingFixed + cpTimingFixed)
[bFloat2, dFloat2] = backEnd(r, p);
[bFixed2, dFixed2] = backEndFixed(r, p);
check('backEndFixed, self-timed: LTF start within 2 samples of floating estimate', ...
      abs(dFixed2.dLTF - dFloat2.dLTF) <= 2);
check('backEndFixed, self-timed: zero bit errors at 20 dB', isequal(bFixed2, bits));

%% backEndFixed over SNR, several trials, oracle timing (the sensitive case for the
%  equalizer, since multipath plus noise is what drives H toward small values)
snrsToCheck = [0 5 10];  withinTol = true;
for si = 1:numel(snrsToCheck)
    snr = snrsToCheck(si);
    ef = 0;  ex = 0;  nOvf = 0;  trials = 15;
    for t = 1:trials
        tb = randi([0 1], 8*p.psduBytes, 1);
        [ttx, tinfo] = transmitter(tb, p);
        d2 = randi([0 300]);
        r2 = channel(ttx, p, struct('delay', d2, 'taps', taps5, 'snrDb', snr));
        bf = backEnd(r2, p, struct('dLTF', d2+tinfo.ltfStart));
        [bx, dx] = backEndFixed(r2, p, struct('dLTF', d2+tinfo.ltfStart));
        ef = ef + sum(bf ~= tb);  ex = ex + sum(bx ~= tb);  nOvf = nOvf + dx.nOvf;
    end
    fprintf('      SNR %2d dB, oracle timing, %d trials: float errs=%d  fixed errs=%d  overflows=%d\n', ...
        snr, trials, ef, ex, nOvf);
    withinTol = withinTol && (abs(ef - ex) <= max(5, 0.2*ef));
end
check('backEndFixed bit errors within 20%% (or 5 bits) of floating point, 0/5/10 dB', withinTol);

%% receiverFixed: the full chain, fixed front end (Student A) + fixed back end (Student B)
dly3 = randi([50 350]);
r3 = channel(tx, p, struct('delay', dly3, 'taps', taps5, 'snrDb', 15, 'cfoHz', 120e3));
[bFloatFull, oFloatFull] = receiver(r3, p);
[bFixedFull, oFixedFull] = receiverFixed(r3, p);
check('receiverFixed: packet detected like the floating receiver', ...
      oFixedFull.found == oFloatFull.found && oFloatFull.found == true);
check('receiverFixed: zero bit errors at 15 dB, 5-tap channel, 120 kHz CFO', ...
      isequal(bFixedFull, bits));
check('receiverFixed: CFO estimate within 2 kHz of the floating estimate', ...
      abs(oFixedFull.cfoHz - oFloatFull.cfoHz) < 2e3);
stageSumFull = oFixedFull.nOvfStages.ltf + oFixedFull.nOvfStages.cp + ...
               oFixedFull.nOvfStages.channel + oFixedFull.nOvfStages.recovery;
check('receiverFixed: overflow stages sum to the total', stageSumFull == oFixedFull.nOvf);

%% a clean (noiseless, flat) packet: every block should be exact
rClean = channel(tx, p, struct('delay', 0));
[bFloatClean, oFloatClean] = receiver(rClean, p);
[bFixedClean, oFixedClean] = receiverFixed(rClean, p);
check('receiverFixed: zero bit errors, ideal channel, no noise', isequal(bFixedClean, bits));
check('receiverFixed: zero overflows, ideal channel, no noise', oFixedClean.nOvf == 0);
fprintf('\n');
end

function check(name, cond)
if cond, fprintf('PASS  %s\n', name); else, fprintf('FAIL  %s\n', name); end
end
