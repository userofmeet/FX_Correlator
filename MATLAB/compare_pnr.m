%% compare_pnr.m
%  MATLAB (float + fixed-point golden) vs post-layout netlist output of the
%  4-antenna FX correlator. Run from the Verification folder.
%  Needs: hex_files/stim_re.hex, stim_im.hex, golden.hex, pnr_out.txt
clear; clc; close all;
D = 'hex_files/';
N = 64; NA = 4; NINT = 256; NW = 16; OUT_SH = 4;
pairs = nchoosek(1:NA,2); NP = size(pairs,1);
plab  = arrayfun(@(p) sprintf('%d-%d',pairs(p,1),pairs(p,2)),1:NP,'UniformOutput',false);
%        bin  A1 A2 A3 A4   (sources heard by more than one antenna)
src = [  6    1  1  0  0
        18    0  1  1  0
        30    0  0  1  1
        42    1  0  0  1
        54    1  1  1  1 ];
 
%% ---------- read files ----------
sre = readhex([D 'stim_re.hex']);  sim = readhex([D 'stim_im.hex']);
x = zeros(N*NINT,NA);
for a = 1:NA                                   % antenna a = byte a-1 (LSB = A1)
    r = bitand(bitshift(sre,-8*(a-1)),255);  r = r - 256*(r>=128);
    q = bitand(bitshift(sim,-8*(a-1)),255);  q = q - 256*(q>=128);
    x(:,a) = r + 1j*q;
end
g = readhex([D 'golden.hex']);  g(g>=2^31) = g(g>=2^31) - 2^32;
G = reshape(g,NW,N).';                         % N x 16, MATLAB fixed-point golden
M = load([D 'pnr_out.txt']);                   % bin word value
P = zeros(N,NW);
P(sub2ind([N NW],M(:,1)+1,M(:,2)+1)) = M(:,3); % N x 16, post-layout netlist
 
%% ---------- floating-point reference ----------
accC = zeros(N,NP); accA = zeros(N,NA);
for f = 1:NINT
    X = fft(x((f-1)*N+(1:N),:))/2^OUT_SH;
    for p = 1:NP, accC(:,p) = accC(:,p) + X(:,pairs(p,1)).*conj(X(:,pairs(p,2))); end
    accA = accA + abs(X).^2;
end
F = zeros(N,NW);
F(:,1:2:12) = real(accC);  F(:,2:2:12) = imag(accC);  F(:,13:16) = accA;
 
%% ---------- error metrics ----------
eFix = P - G;  eFlt = P - F;
fprintf('Bit-exact with fixed-point model : %s  (%d / %d mismatches)\n', ...
        yn(isequal(P,G)), nnz(eFix), numel(P));
fprintf('Max |post-layout - fixed|         : %d LSB\n', max(abs(eFix(:))));
fprintf('Max |post-layout - float|         : %.1f LSB\n', max(abs(eFlt(:))));
fprintf('MSE  (post-layout - float)        : %.3e LSB^2\n', mean(eFlt(:).^2));
fprintf('SQNR (vs float)                   : %.1f dB\n', 10*log10(sum(F(:).^2)/sum(eFlt(:).^2)));
 
%% ---------- coherence / phase ----------
E = zeros(NP,N);
for s = 1:size(src,1)
    for p = 1:NP
        if src(s,1+pairs(p,1)) && src(s,1+pairs(p,2)), E(p,src(s,1)+1) = 1; end
    end
end
[CohP,CP] = coh(P,pairs);  [CohF,CF] = coh(F,pairs);
fprintf('Coherence shared bins (min)       : %.3f\n', min(CohP(E==1)));
fprintf('Coherence other bins (max)        : %.3f\n', max(CohP(E==0)));
fprintf('Phase diff post-layout vs float   : %.2e rad (max, shared bins)\n', ...
        max(abs(angle(CP(E==1).*conj(CF(E==1))))));
 
%% ---------- table rows ----------
rows = [6 1; 6 2; 18 7; 30 11; 42 5; 54 1; 54 13; 60 1];   % [bin, word(1-based)]
fprintf('\nbin word  float        fixed      post-layout  err(vs float)\n');
for k = 1:size(rows,1)
    b = rows(k,1)+1; w = rows(k,2);
    fprintf('%3d %3d  %12.1f %10d %10d  %+9.1f\n', rows(k,1), w-1, F(b,w), G(b,w), P(b,w), P(b,w)-F(b,w));
end
 
%% ---------- Figure: heatmap expected vs measured ----------
figure('Color','w','Position',[50 100 1500 380]);
tiledlayout(1,2,'TileSpacing','compact','Padding','compact');
nexttile; imagesc(0:N-1,1:NP,E,[0 1]); colorbar;
set(gca,'YTick',1:NP,'YTickLabel',plab); xlabel('bin'); ylabel('antenna pair');
title('EXPECTED (MATLAB setup): shared source per pair/bin');
nexttile; imagesc(0:N-1,1:NP,CohP,[0 1]); colorbar;
set(gca,'YTick',1:NP,'YTickLabel',plab); xlabel('bin'); ylabel('antenna pair');
title('MEASURED: post-layout netlist coherence');
exportgraphics(gcf,'compare_heatmap.png','Resolution',200);
 
%% ---------- Figure: overlay ----------
figure('Color','w','Position',[50 100 1400 650]);
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
for p = 1:NP
    nexttile; semilogy(0:N-1,abs(CF(p,:)),'r-','LineWidth',1.4); hold on;
    semilogy(0:N-1,abs(CP(p,:)),'bo','MarkerSize',4); grid on;
    title(['Baseline ' plab{p}]); xlabel('bin'); ylabel('|cross-correlation|');
    if p == 1, legend('MATLAB float','Post-layout','Location','southwest'); end
end
exportgraphics(gcf,'compare_plot.png','Resolution',200);
 
%% ---------- Figure: error ----------
figure('Color','w','Position',[50 100 1200 550]);
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
k = 0:N*NW-1;  ef = eFix.'; el = eFlt.';
nexttile; plot(k,ef(:),'.','Color',[0 .6 0]); grid on; ylim([-1 1]);
title('Post-layout - MATLAB fixed-point (all 1024 words)'); ylabel('error (LSB)');
nexttile; plot(k,el(:),'.','Color',[.9 .5 0]); grid on;
title('Post-layout - MATLAB floating-point'); ylabel('error (LSB)'); xlabel('word index (bin\times16 + word)');
exportgraphics(gcf,'compare_error.png','Resolution',200);
 
%% ---------- local functions ----------
function v = readhex(fn)
    fid = fopen(fn); c = textscan(fid,'%s'); fclose(fid);
    v = hex2dec(c{1});
end
function [Cn,C] = coh(M,pairs)                 % NP x N coherence and complex cross
    C  = (M(:,1:2:12) + 1j*M(:,2:2:12)).';
    A  = M(:,13:16);
    Cn = abs(C) ./ sqrt((A(:,pairs(:,1)).*A(:,pairs(:,2))).' + eps);
end
function s = yn(tf), if tf, s = 'YES'; else, s = 'NO'; end, end
 