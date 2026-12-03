%% gen_vectors.m
%  Writes the files the Verilog testbench needs, using the SAME model and stimulus as
%  fx_correlator_demo_4inputs.m (rng(1), same sources, same fixed-point FFT, scale_out, accumulation).
%    stim_re.hex, stim_im.hex : 16384 lines, 32-bit word {A3,A2,A1,A0} (8 bits each, two's complement)
%    golden.hex               : 1024 lines, 32-bit two's complement, order = bin 0..63 (natural), word 0..15
%                               word 2p/2p+1 = Re/Im of sum Xi*conj(Xj) for pairs (1,2)(1,3)(1,4)(2,3)(2,4)(3,4)
%                               word 12..15  = sum |X|^2 for antennas 1..4
%  Copy the three .hex files into the folder where you run the simulation.
clear; clc; rng(2);
N = 64;  NA = 4;  NINT = 256;
DW_IN = 8;  TW_F = 8;  OUT_SH = 4;  OUT_W = 16;  ACC_W = 28;
S = log2(N);  pairs = nchoosek(1:NA,2);  NP = size(pairs,1);  SIGMA = 10;

src = [  6  22   1 1 0 0    0.0  0.8  0.0  0.0
        18  22   0 1 1 0    0.0  0.4 -0.6  0.0
        30  22   0 0 1 1    0.0  0.0  1.0  2.0
        42  22   1 0 0 1    0.5  0.0  0.0 -1.2
        54  22   1 1 1 1    0.2  1.0  1.8 -0.9
        12  22   1 0 0 0    0.3  0.0  0.0  0.0
        24  22   0 1 0 0    0.0  0.7  0.0  0.0
        36  22   0 0 1 0    0.0  0.0  1.4  0.0
        48  22   0 0 0 1    0.0  0.0  0.0  2.2 ];
NS = size(src,1);

nsamp = N*NINT;  n = (0:nsamp-1).';
xin = zeros(nsamp,NA);
for a = 1:NA
    x = zeros(nsamp,1);
    for s = 1:NS
        if src(s,2+a) == 1
            x = x + src(s,2)*exp(1j*(2*pi*src(s,1)*n/N + src(s,6+a)));
        end
    end
    x = x + SIGMA*(randn(nsamp,1) + 1j*randn(nsamp,1))/sqrt(2);
    xin(:,a) = satw(round(real(x)),DW_IN) + 1j*satw(round(imag(x)),DW_IN);
end

tw  = round(exp(-1j*2*pi*(0:N/2-1)/N) * 2^TW_F);
brv = bin2dec(fliplr(dec2bin(0:N-1,S))).' + 1;
disp('Twiddle table [re im], compare with twiddle_rom.v:'); disp([real(tw(:)) imag(tw(:))].');

accC = zeros(N,NP);  accA = zeros(N,NA);
for f = 1:NINT
    X = zeros(N,NA);
    for a = 1:NA
        xf = xin((f-1)*N + (1:N), a);
        Xbr = fft_dif_ref(xf, tw, TW_F);          % identical results to the R2SDF model
        Xbr = scale_out(Xbr, OUT_SH, OUT_W);
        X(:,a) = Xbr(brv);
    end
    for p = 1:NP
        accC(:,p) = accC(:,p) + X(:,pairs(p,1)) .* conj(X(:,pairs(p,2)));
    end
    accA = accA + abs(X).^2;
end

% ---- golden: bin-major, 16 words per bin ----
G = zeros(N, 2*NP+NA);
for p = 1:NP, G(:,2*p-1) = real(accC(:,p));  G(:,2*p) = imag(accC(:,p)); end
for a = 1:NA, G(:,2*NP+a) = accA(:,a); end
fprintf('max |accumulator| = %d  (need %d signed bits, ACC_W = %d)\n', max(abs(G(:))), ceil(log2(max(abs(G(:)))+1))+1, ACC_W);

fid = fopen('golden.hex','w');
for b = 1:N, for w = 1:size(G,2), fprintf(fid,'%08X\n', uint32(mod(G(b,w),2^32))); end, end
fclose(fid);

u8 = @(v) mod(round(v),256);
for part = 1:2
    if part == 1, fn = 'stim_re.hex'; v = real(xin); else, fn = 'stim_im.hex'; v = imag(xin); end
    w = u8(v(:,1)) + 256*u8(v(:,2)) + 65536*u8(v(:,3)) + 16777216*u8(v(:,4));
    fid = fopen(fn,'w');  fprintf(fid,'%08X\n', uint32(w).');  fclose(fid);
end
disp('wrote stim_re.hex, stim_im.hex, golden.hex');
% ---- expected raw FFT output (bit-reversed order), frame 1, all 4 antennas ----
fid = fopen('fft_gold.hex','w');
for a = 1:NA
    Xb = fft_dif_ref(xin(1:N,a), tw, TW_F);
    for k = 1:N
        re16 = mod(real(Xb(k)),65536);  im16 = mod(imag(Xb(k)),65536);
        fprintf(fid,'%08X\n', uint32(re16*65536 + im16));
    end
end
fclose(fid);
disp('wrote fft_gold.hex');
function x = fft_dif_ref(x, tw, F)
    x = x(:); N = numel(x); S = log2(N);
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
