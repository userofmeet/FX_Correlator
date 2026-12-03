    %% fx_correlator_demo_4inputs.m
%  4-antenna FX correlator, bit-accurate MATLAB reference model.
%
%  Specifications
%    1. FFT        : 64-point radix-2 DIF, pipelined R2SDF (6 stages, delays 32/16/8/4/2/1)
%    2. FFT output : 4-bit shift right, 16-bit signed output
%    3. Integration: 256 FFT spectra
%    4. Correlation: 6 cross products + 4 auto products per bin
%    Input         : 8-bit signed complex I/Q, fixed-point arithmetic
%
%  Every antenna hears a different mix of tones, so each antenna pair should
%  correlate ONLY at the bins of the sources the two antennas share.
%
%  Figure 1: live integration (auto-power map + coherence map filling in)
%  Figure 2: what each antenna hears (time samples + spectrum, sources marked)
%  Figure 3: FFT signal path for antenna 1 (every stage)
%  Figure 4: results (EXPECTED vs MEASURED map, phase check, integration averaging)
%  Figure 5: 4x4 coherence matrices at chosen bins
%  Figure 6: architecture summary
clear; clc; close all; rng(1);

%% ---------------- Design parameters (same as RTL) ----------------
N = 64;  NA = 4;  NINT = 256;                 % FFT points, antennas, spectra integrated
DW_IN = 8;  TW_F = 8;  OUT_SH = 4;  OUT_W = 16;  ACC_W = 28;
% NOTE: ACC_W = 28 relies on the real signal range, not the strict worst case
%       (16-bit outputs x 256 spectra would need about 40 bits). Check the
%       "Max accumulator value" printout below against ACC_W.
S = log2(N);
pairs = nchoosek(1:NA,2);  NP = size(pairs,1);   % 6 antenna pairs (cross products)
ANIMATE = true;                               % false = skip the live figure
SIGMA   = 10;                                 % complex noise std per antenna (input LSBs)
kn      = 60;                                 % a bin with no source (noise-only reference)

%% ---------------- Sources: who hears what ----------------
%  cols: 1 = FFT bin | 2 = amplitude | 3:6 = heard by antenna 1..4 (1/0) | 7:10 = phase at antenna 1..4 (rad)
src = [  6  22   1 1 0 0    0.0  0.8  0.0  0.0     % shared by A1 + A2
        18  22   0 1 1 0    0.0  0.4 -0.6  0.0     % shared by A2 + A3
        30  22   0 0 1 1    0.0  0.0  1.0  2.0     % shared by A3 + A4
        42  22   1 0 0 1    0.5  0.0  0.0 -1.2     % shared by A1 + A4
        54  22   1 1 1 1    0.2  1.0  1.8 -0.9     % shared by ALL four
        12  22   1 0 0 0    0.3  0.0  0.0  0.0     % only A1 (uncorrelated with the others)
        24  22   0 1 0 0    0.0  0.7  0.0  0.0     % only A2
        36  22   0 0 1 0    0.0  0.0  1.4  0.0     % only A3
        48  22   0 0 0 1    0.0  0.0  0.0  2.2 ];  % only A4
NS = size(src,1);

%% ---------------- Plot style ----------------
cols = [ 0.00 0.45 0.74;  0.85 0.15 0.10;  0.10 0.60 0.20;  0.55 0.15 0.65;  0.95 0.55 0.00;  0.30 0.30 0.30 ];
set(groot,'defaultAxesColorOrder',cols);

%% ---------------- Generate the 4 antenna inputs ----------------
nsamp = N*NINT;  n = (0:nsamp-1).';
xin = zeros(nsamp,NA);  nClip = 0;
for a = 1:NA
    x = zeros(nsamp,1);
    for s = 1:NS
        if src(s,2+a) == 1
            x = x + src(s,2)*exp(1j*(2*pi*src(s,1)*n/N + src(s,6+a)));
        end
    end
    x = x + SIGMA*(randn(nsamp,1) + 1j*randn(nsamp,1))/sqrt(2);
    r = round(real(x));  q = round(imag(x));
    nClip = nClip + sum(r < -2^(DW_IN-1) | r > 2^(DW_IN-1)-1) + sum(q < -2^(DW_IN-1) | q > 2^(DW_IN-1)-1);
    xin(:,a) = satw(r,DW_IN) + 1j*satw(q,DW_IN);
end
fprintf('Input samples clipped by the 8-bit range: %d\n', nClip);

tw  = round(exp(-1j*2*pi*(0:N/2-1)/N) * 2^TW_F);                 % twiddles, Q2.8
brv = bin2dec(fliplr(dec2bin(0:N-1,S))).' + 1;                   % bit-reversal index
plab = arrayfun(@(p) sprintf('%d-%d',pairs(p,1),pairs(p,2)),1:NP,'UniformOutput',false);

%% ---------------- Self-check: R2SDF pipeline model vs plain DIF model ----------------
[Xa,~,~] = fft_dif_fixed(xin(1:N,1), tw, TW_F);     % clock-by-clock R2SDF
[Xb,~,~] = fft_dif_ref  (xin(1:N,1), tw, TW_F);     % stage-by-stage behavioural
fprintf('R2SDF model == behavioural DIF model : %s  (max diff %g)\n', ...
        pf(isequal(Xa,Xb)), max(abs(Xa-Xb)));

%% ---------------- Expected pair/bin map (ground truth from the setup) ----------------
E = zeros(NP,N);                   % 1 where a source is heard by BOTH antennas of the pair
for s = 1:NS
    for p = 1:NP
        if src(s,2+pairs(p,1)) == 1 && src(s,2+pairs(p,2)) == 1
            E(p,src(s,1)+1) = 1;
        end
    end
end

%% ---------------- Live figure ----------------
if ANIMATE
    figure(1); set(gcf,'Name','Live integration','Color','w','Position',[40 60 1150 620]);
    axA = subplot(2,1,1);
    hImgA = imagesc(0:N-1, 1:NA, zeros(NA,N));
    set(axA,'CLim',[30 70],'YTick',1:NA,'YTickLabel',{'A1','A2','A3','A4'});
    colorbar; xlabel('bin'); ylabel('antenna');
    axC = subplot(2,1,2);
    hImgC = imagesc(0:N-1, 1:NP, zeros(NP,N));
    set(axC,'CLim',[0 1],'YTick',1:NP,'YTickLabel',plab);
    colorbar; xlabel('bin'); ylabel('antenna pair');
    fixcolors(gcf);
end

%% ---------------- Main processing loop ----------------
accC = zeros(N,NP);  accA = zeros(N,NA);          % 6 cross (complex) + 4 auto (real) accumulators
histSig = zeros(NINT,1);  histNoise = zeros(NINT,1);  histSingle = zeros(NINT,1);
errPow = 0;  sigPow = 0;  mxFFT = 0;
Xf1 = zeros(N,NA);                 % frame-1 spectra of every antenna (for Figure 2)
for f = 1:NINT
    X = zeros(N,NA);
    for a = 1:NA
        xf = xin((f-1)*N + (1:N), a);
        [Xbr, mx, trace] = fft_dif_fixed(xf, tw, TW_F);   % bit-reversed output
        mxFFT = max(mxFFT, mx);
        Xbr = scale_out(Xbr, OUT_SH, OUT_W);              % >>4, saturate to 16 bit
        X(:,a) = Xbr(brv);                                % back to natural order
        Xref = fft(xf)/2^OUT_SH;                          % floating-point reference
        errPow = errPow + sum(abs(X(:,a)-Xref).^2);  sigPow = sigPow + sum(abs(Xref).^2);
        if f == 1 && a == 1, trace1 = trace;  Xfix1 = X(:,1);  Xflt1 = Xref;  xf1 = xf; end
    end
    if f == 1, Xf1 = X; end
    for p = 1:NP
        accC(:,p) = accC(:,p) + X(:,pairs(p,1)) .* conj(X(:,pairs(p,2)));   % cross product
    end
    accA = accA + abs(X).^2;                                                % auto product

    histSig(f)    = abs(accC(src(1,1)+1,1))/f;            % pair 1-2 at its shared bin
    histNoise(f)  = abs(accC(kn+1,1))/f;                  % pair 1-2 at a noise-only bin
    histSingle(f) = abs(X(kn+1,1)*conj(X(kn+1,2)));       % one spectrum only

    if ANIMATE && (mod(f,8) == 0 || f == NINT)
        Cn = abs(accC) ./ sqrt(accA(:,pairs(:,1)).*accA(:,pairs(:,2)) + eps);   % N x NP
        set(hImgA,'CData',10*log10(accA.'+1));
        set(hImgC,'CData',Cn.');
        title(axA,sprintf('Auto power per antenna (dB) - %d / %d spectra',f,NINT),'Color','k');
        title(axC,sprintf('Coherence per antenna pair (0 = unrelated, 1 = same signal) - %d / %d spectra',f,NINT),'Color','k');
        drawnow limitrate;
    end
end

%% ---------------- Final numbers ----------------
Cn  = abs(accC) ./ sqrt(accA(:,pairs(:,1)).*accA(:,pairs(:,2)) + eps);      % N x NP
Cm  = Cn.';                                                                  % NP x N
maxAcc = max(abs([real(accC(:)); imag(accC(:)); accA(:)]));
accBits = ceil(log2(maxAcc+1))+1;

% phase check at every shared bin
expPh = [];  measPh = [];  pIdx = [];
for s = 1:NS
    for p = 1:NP
        i = pairs(p,1);  j = pairs(p,2);
        if src(s,2+i) == 1 && src(s,2+j) == 1
            expPh(end+1)  = angle(exp(1j*(src(s,6+i) - src(s,6+j))));  %#ok<SAGROW>
            measPh(end+1) = angle(accC(src(s,1)+1,p));                  %#ok<SAGROW>
            pIdx(end+1)   = p;                                          %#ok<SAGROW>
        end
    end
end
phErr = angle(exp(1j*(measPh-expPh)));

fprintf('FFT internal max |component| = %d  (%d signed bits)\n', mxFFT, ceil(log2(mxFFT+1))+1);
fprintf('FFT SQNR vs float            = %.1f dB\n', 10*log10(sigPow/errPow));
fprintf('Max accumulator value        = %d  (%d signed bits, ACC_W = %d)  -> %s\n', ...
        maxAcc, accBits, ACC_W, pf(accBits <= ACC_W));
fprintf('Coherence at shared bins     : min %.3f (want > 0.5)  -> %s\n', min(Cm(E==1)), pf(all(Cm(E==1) > 0.5)));
fprintf('Coherence at all other bins  : max %.3f (want < 0.3)  -> %s\n', max(Cm(E==0)), pf(all(Cm(E==0) < 0.3)));
fprintf('Phase error at shared bins   : max %.3f rad            -> %s\n', max(abs(phErr)), pf(max(abs(phErr)) < 0.1));

%% ---------------- Figure 2: what each antenna hears ----------------
figure(2); set(gcf,'Name','Antenna inputs','Color','w','Position',[50 40 1250 800]);
tl = tiledlayout(4,2,'TileSpacing','compact','Padding','compact');
title(tl,'What each antenna hears (frame 1)','Color','k');
for a = 1:NA
    nexttile; plot(0:N-1, real(xin(1:N,a)),'.-','LineWidth',1.1); hold on;
    plot(0:N-1, imag(xin(1:N,a)),'.-','LineWidth',1.1); grid on; xlim([0 N-1]);
    ylabel(sprintf('A%d',a)); ylim([-128 127]);
    if a == 1, title('Input samples (8-bit I and Q)'); legend('I','Q'); end
    if a == NA, xlabel('sample'); end

    nexttile; stem(0:N-1, abs(Xf1(:,a)),'Marker','none','Color',[.7 .7 .7],'LineWidth',1.2); hold on;
    sb = find(src(:,2+a) == 1);
    for t = 1:numel(sb)
        s = sb(t);  who = find(src(s,3:6) == 1);
        lab = strjoin(arrayfun(@(q) sprintf('A%d',q), who, 'UniformOutput', false), '+');
        plot(src(s,1), abs(Xf1(src(s,1)+1,a)), 'o','MarkerFaceColor',cols(a,:),'MarkerEdgeColor','k','MarkerSize',7);
        text(src(s,1), abs(Xf1(src(s,1)+1,a)) + 6, lab, 'HorizontalAlignment','center','FontSize',8,'Color','k');
    end
    grid on; xlim([0 N-1]); ylim([0 125]); ylabel('|X|');
    if a == 1, title('Spectrum (dots = sources, label = which antennas hear it)'); end
    if a == NA, xlabel('bin'); end
end
fixcolors(gcf);

%% ---------------- Figure 3: FFT signal path (antenna 1) ----------------
figure(3); set(gcf,'Name','FFT signal path','Color','w','Position',[60 40 1200 760]);
tl = tiledlayout(3,3,'TileSpacing','compact','Padding','compact');
title(tl,'Antenna 1, frame 1: from samples to FFT output','Color','k');
nexttile; plot(0:N-1, real(xf1),'.-','LineWidth',1.2); hold on; plot(0:N-1, imag(xf1),'.-','LineWidth',1.2); grid on;
title('Input I/Q (8-bit)'); xlabel('sample'); legend('I','Q'); xlim([0 N-1]);
for s = 1:S
    nexttile; stem(0:N-1, abs(trace1(:,s)),'Marker','none','Color',cols(1,:),'LineWidth',1.2); grid on;
    title(sprintf('After stage %d (delay %d)', s, N/2^s)); xlabel('array index'); ylabel('|x|'); xlim([0 N-1]);
end
nexttile; plot(0:N-1, abs(Xfix1),'o-','Color',cols(1,:),'LineWidth',1.2); hold on;
plot(0:N-1, abs(Xflt1),'--','Color',cols(2,:),'LineWidth',1.5); grid on;
title('Output: fixed vs float'); xlabel('bin'); legend('fixed','float'); xlim([0 N-1]);
fixcolors(gcf);

%% ---------------- Figure 4: results ----------------
figure(4); set(gcf,'Name','Results','Color','w','Position',[80 30 1250 760]);
tl = tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
title(tl,sprintf('Correlator results after %d spectra',NINT),'Color','k');

nexttile; imagesc(0:N-1, 1:NP, E, [0 1]); colorbar;
set(gca,'YTick',1:NP,'YTickLabel',plab); xlabel('bin'); ylabel('antenna pair');
title('EXPECTED: which pair shares a source at which bin');

nexttile; imagesc(0:N-1, 1:NP, Cm, [0 1]); colorbar;
set(gca,'YTick',1:NP,'YTickLabel',plab); xlabel('bin'); ylabel('antenna pair');
title('MEASURED: coherence out of the correlator');

nexttile; hold on;
for p = 1:NP
    m = (pIdx == p);
    plot(expPh(m), measPh(m), 'o','Color',cols(p,:),'MarkerFaceColor',cols(p,:),'MarkerSize',8);
end
plot([-pi pi],[-pi pi],'k--'); grid on; axis([-pi pi -pi pi]); axis square;
xlabel('expected phase  \phi_i - \phi_j  (rad)'); ylabel('measured phase (rad)');
title('Phase check: points on the dashed line = correct');
legend([plab {'ideal'}],'Location','eastoutside','FontSize',7);

nexttile; loglog(1:NINT, histSingle,'Color',[.7 .7 .7],'LineWidth',1); hold on;
loglog(1:NINT, histNoise,'Color',cols(2,:),'LineWidth',1.8);
loglog(1:NINT, histSig,'Color',cols(1,:),'LineWidth',1.8);
loglog(1:NINT, histNoise(1)./sqrt(1:NINT),'k--','LineWidth',1.2); grid on;
ylim([1 1e6]); xlim([1 NINT]);
title('Integration averaging (pair 1-2)'); xlabel('spectra integrated');
legend('one spectrum (noise bin)','noise bin, mean','shared-source bin, mean','1/\surd N', ...
       'Location','northeast','FontSize',7);
fixcolors(gcf);

%% ---------------- Figure 5: 4x4 coherence matrices ----------------
figure(5); set(gcf,'Name','Coherence matrices','Color','w','Position',[100 80 1250 440]);
tl = tiledlayout(1,3,'TileSpacing','compact','Padding','compact');
title(tl,'Coherence between every pair of antennas at selected bins','Color','k');
matBins = [6 30 54];
matNote = {'source heard by A1 + A2','source heard by A3 + A4','source heard by all four'};
for q = 1:3
    V = zeros(NA);
    for p = 1:NP
        V(pairs(p,1),pairs(p,2)) = accC(matBins(q)+1,p);
        V(pairs(p,2),pairs(p,1)) = conj(accC(matBins(q)+1,p));
    end
    V(1:NA+1:end) = accA(matBins(q)+1,:);
    d  = real(diag(V));  Vn = abs(V) ./ sqrt(d*d.');
    nexttile; imagesc(Vn,[0 1]); axis square; colorbar;
    for i = 1:NA
        for j = 1:NA
            if Vn(i,j) < 0.5, tc = 'w'; else, tc = 'k'; end
            text(j,i,sprintf('%.2f',Vn(i,j)),'HorizontalAlignment','center','Color',tc,'FontWeight','bold');
        end
    end
    xticks(1:NA); yticks(1:NA); xlabel('antenna'); ylabel('antenna');
    title(sprintf('bin %d: %s',matBins(q),matNote{q}),'FontSize',10);
end
fixcolors(gcf);

%% ---------------- Figure 6: architecture summary ----------------
figure(6); set(gcf,'Name','Architecture','Color','w','Position',[100 60 860 420]); axis off;
txt = {
 sprintf('Antennas: %d   FFT: %d-pt radix-2 DIF, pipelined R2SDF (delays 32/16/8/4/2/1)', NA, N)
 sprintf('Input: %d-bit I/Q   Twiddle: 10-bit Q2.8   FFT output: %d-bit (shift %d, +/-%d sat)', DW_IN, OUT_W, OUT_SH, 2^(OUT_W-1)-1)
 sprintf('Products per bin: %d cross + %d auto = %d   Real multipliers in correlator: %d', NP, NA, NP+NA, 4*NP+2*NA)
 sprintf('Integration: %d spectra = %d samples   Accumulator: %d bit signed', NINT, NINT*N, ACC_W)
 sprintf('Accumulator storage: %d bins x %d words x %d bit = %d bit', N, 2*NP+NA, ACC_W, N*(2*NP+NA)*ACC_W)
 sprintf('FFT delay-line latency: %d cycles   Throughput: 1 sample/clk/antenna, 1 bin/clk', N-1)
 sprintf('Readout: %d cycles per integration -> duty %.1f %%', N*(2*NP+NA), 100*NINT*N/(NINT*N + N*(2*NP+NA)))
};
text(0.02,0.97,'FX correlator architecture summary','FontSize',14,'FontWeight','bold','Color','k','VerticalAlignment','top');
text(0.02,0.85,txt,'VerticalAlignment','top','FontSize',11,'FontName','FixedWidth','Color','k');
fixcolors(gcf);

set(groot,'defaultAxesColorOrder','remove');

%% ---------------- Local functions ----------------
function s = pf(tf)
    if tf, s = 'PASS'; else, s = 'FAIL'; end
end

function fixcolors(fig)
% Force a white-background look with black text, regardless of MATLAB's dark theme.
    try, theme(fig,'light'); catch, end
    set(fig,'Color','w');
    try
        for ax = findall(fig,'Type','axes')'
            ax.Color = 'w';  ax.XColor = 'k';  ax.YColor = 'k';
            ax.GridColor = 'k';  ax.GridAlpha = 0.15;
            ax.Title.Color = 'k';  ax.XLabel.Color = 'k';  ax.YLabel.Color = 'k';
        end
        for lg = findall(fig,'Type','legend')'
            lg.TextColor = 'k';  lg.Color = 'w';  lg.EdgeColor = [0.6 0.6 0.6];
        end
        for cb = findall(fig,'Type','colorbar')', cb.Color = 'k'; end
        for t = findobj(fig,'Type','tiledlayout')', t.Title.Color = 'k'; end
    catch
    end
end

function [x, mx, trace] = fft_dif_fixed(x, tw, F)
% Radix-2 DIF FFT, pipelined R2SDF, simulated clock by clock.
% One sample enters per clock. All S stages update in the same clock,
% each stage feeding the next. Output is in bit-reversed order.
    x = x(:);  N = numel(x);  S = log2(N);
    T  = 2*N - 1;                            % N input clocks + (N-1) clocks of latency
    in_stream = [x; zeros(N-1,1)];           % zeros flush the pipeline

    D   = zeros(1,S);                        % delay-line length per stage
    lat = zeros(1,S);                        % latency from input to the output of stage s
    sr  = cell(1,S);                         % feedback shift register per stage
    cnt = zeros(1,S);                        % block counter per stage (0 .. 2D-1)
    for s = 1:S
        D(s)   = N/2^s;                      % 32,16,8,4,2,1
        lat(s) = N - D(s);                   % D(1)+...+D(s)
        sr{s}  = complex(zeros(D(s),1));
    end
    trace = complex(zeros(N,S));

    for t = 1:T                              % ---- one iteration = one clock ----
        v = in_stream(t);                    % sample entering stage 1
        for s = 1:S
            d   = D(s);
            old = sr{s}(1);                  % value leaving the delay line

            if cnt(s) < d
                % first half of block: pass the stored value out, store the input
                o   = old;
                new = v;
            else
                % second half of block: butterfly(old, input)
                w   = tw((cnt(s)-d)*2^(s-1) + 1);
                o   = old + v;                         % sum -> next stage
                new = cmul_round(old - v, w, F);       % twiddled difference -> delay line
            end

            sr{s}  = [sr{s}(2:end); new];    % shift the delay line
            cnt(s) = cnt(s) + 1;
            if cnt(s) == 2*d, cnt(s) = 0; end

            v = o;                           % becomes the input of stage s+1 in the same clock

            k = t - lat(s);                  % which output sample this is (valid if 1..N)
            if k >= 1 && k <= N, trace(k,s) = o; end
        end
    end

    x  = trace(:,S);                         % final FFT output (bit-reversed order)
    mx = max(abs([real(trace(:)); imag(trace(:))]));
end

function [x, mx, trace] = fft_dif_ref(x, tw, F)
% Plain stage-by-stage radix-2 DIF (no clock, no delay lines).
% Used only to cross-check the R2SDF model above. Output is bit-reversed.
    x = x(:); N = numel(x); S = log2(N); mx = 0; trace = complex(zeros(N,S));
    for s = 1:S
        half = N/2^s;
        for b = 0:2*half:N-1
            for k = 0:half-1
                a = x(b+k+1);  c = x(b+k+half+1);
                w = tw(k*2^(s-1) + 1);
                x(b+k+1)      = a + c;
                x(b+k+half+1) = cmul_round(a - c, w, F);
            end
        end
        trace(:,s) = x;
        mx = max(mx, max(abs([real(x); imag(x)])));
    end
end

function y = cmul_round(d, w, F)
    re = real(d)*real(w) - imag(d)*imag(w);
    im = real(d)*imag(w) + imag(d)*real(w);
    y  = rnd(re,F) + 1j*rnd(im,F);
end

function r = rnd(v, F), r = floor((v + 2^(F-1)) / 2^F); end

function X = scale_out(X, sh, w)
    lim = 2^(w-1) - 1;
    X = min(max(rnd(real(X),sh), -lim), lim) + 1j*min(max(rnd(imag(X),sh), -lim), lim);
end

function v = satw(v, w), v = min(max(v, -2^(w-1)), 2^(w-1)-1); end