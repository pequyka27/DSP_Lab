// =========================================================================
// DSP Lab 7 - Chapter 7 Textbook Problems Verification in Scilab 2026.1.0
// =========================================================================
clc; clear;

// --- Problem 7.2 ---
n2 = 0:7;
x1_2a = [1 1 1 1 0 0 0 0];
x2_2a = sin(3*%pi/8 * n2);
y_2a = real(fft(fft(x1_2a, -1) .* fft(x2_2a, -1), 1));
Y_2a = fft(y_2a, -1);
mprintf("7.2(a) y = [%s]\n", strcat(msprintf("%.4f ", y_2a'), " "));

x1_2b = (0.25) .^ n2;
x2_2b = cos(3*%pi/8 * n2);
y_2b = real(fft(fft(x1_2b, -1) .* fft(x2_2b, -1), 1));
mprintf("7.2(b) y = [%s]\n", strcat(msprintf("%.4f ", y_2b'), " "));

// --- Problem 7.8 & 7.9 ---
x1_8 = [1 2 3 1];
x2_8 = [4 3 2 2];
y_8 = real(fft(fft(x1_8, -1) .* fft(x2_8, -1), 1));
mprintf("7.8/7.9 y = [%s]\n", strcat(string(clean(y_8)), ", "));

// --- Problem 7.12 ---
x12 = [0 1 2 3 4 0];
X12 = fft(x12, -1);
k12 = 0:5;
// Using W6^(2k) (shifted by 2) and W2^k = W6^(3k) (shifted by 3)
s12_shift2 = real(fft((exp(-2*%i*%pi*2*k12/6)) .* X12, 1));
s12_shift3 = real(fft(((-1).^k12) .* X12, 1));
y12_re = real(fft(real(abs(X12)), 1)); // Wait: Re{X(k)} vs Re{|X(k)|}
// Note: Re{X(k)} = real(X12), Im{X(k)} = imag(X12)
y12_realX = real(fft(real(X12), 1));
v12_imagX = fft(imag(X12), 1);
mprintf("7.12(a) s (W6^2k) = [%s]\n", strcat(string(clean(s12_shift2)), ", "));
mprintf("7.12(a) s (W2^k)  = [%s]\n", strcat(string(clean(s12_shift3)), ", "));
mprintf("7.12(b) y (Re(X)) = [%s]\n", strcat(string(clean(y12_realX)), ", "));
mprintf("7.12(c) v (Im(X)) Im = [%s]\n", strcat(string(clean(imag(v12_imagX))), ", "));

// --- Problem 7.14 ---
x1_14 = [0 1 2 3 4];
x2_14 = [0 1 0 0 0];
s_14  = [1 0 0 0 0];
y_14 = real(fft(fft(x1_14, -1) .* fft(x2_14, -1), 1));
X1_14 = fft(x1_14, -1);
S_14  = fft(s_14, -1);
x3_14 = real(fft(S_14 ./ X1_14, 1));
mprintf("7.14(a) y  = [%s]\n", strcat(string(clean(y_14)), ", "));
mprintf("7.14(b) x3 = [%s]\n", strcat(msprintf("%.4f ", x3_14'), " "));

// --- Problem 7.17 ---
x17 = [1 1 1 1 1 1 0 0];
X17 = fft(x17, -1);
mprintf("7.17 |X(k)| = [%s]\n", strcat(msprintf("%.4f ", abs(X17)'), " "));

// --- Problem 7.24 & 7.25 ---
x24 = [1 2 3 1];
X24 = fft(x24, -1);
disp("7.24 X(k):"); disp(clean(X24));

v25 = [3 2 1 0 1 2];
V25 = fft(v25, -1);
mprintf("7.25(b) V(k) = [%s]\n", strcat(msprintf("%.4f ", real(V25)'), " "));

// --- Problem 7.33 & 7.34: DCT via 2N-pt DFT ---
function C = dct_via_dft(x)
    x = matrix(x, 1, -1);
    N = length(x);
    // 2N-point even symmetric extension s(n)
    s = [x, x($:-1:1)];
    S = fft(s, -1);
    k = 0:(N - 1);
    W2N_half = exp(%i * %pi * k / (2 * N)); // W_{2N}^{-k/2}
    // Wait: V(k) = W_{2N}^{k/2} S(k) where W_{2N} = exp(-j*2*pi/(2N))
    W2N_pos_half = exp(-%i * %pi * k / (2 * N));
    V = real(W2N_pos_half .* S(1:N));
    // Orthogonal normalization (Eq. 7.5.15)
    alpha = [sqrt(1/N), sqrt(2/N) * ones(1, N - 1)];
    C = 0.5 * alpha .* V;
endfunction

function x_rec = idct_via_dft(C)
    C = matrix(C, 1, -1);
    N = length(C);
    alpha = [sqrt(1/N), sqrt(2/N) * ones(1, N - 1)];
    V = 2 * C ./ alpha;
    k = 0:(N - 1);
    S_first = exp(%i * %pi * k / (2 * N)) .* V; // W_{2N}^{-k/2} * V(k)
    // Hermitian symmetric 2N spectrum with S(N)=0
    S_full = [S_first, 0, conj(S_first($:-1:2))];
    s_rec = real(fft(S_full, 1));
    x_rec = s_rec(1:N);
endfunction

// Test 7.34 on Example 7.5.2: x(n) = n, N = 32, omit k0 = 27 (keep 5)
N34 = 32;
x34 = 0:(N34 - 1);
C34 = dct_via_dft(x34);
C34_trunc = C34;
C34_trunc(6:$) = 0; // keep 5 coefficients, zero last 27
x34_dct = idct_via_dft(C34_trunc);
err_dct_34 = mean((x34 - x34_dct).^2);
mprintf("7.34 MSE (DCT, k0=27) = %.4f\n", err_dct_34);

// Compare with DFT keeping 5 coefficients (k=0,1,2,30,31)
X34 = fft(x34, -1);
X34_trunc = zeros(1, N34);
X34_trunc([1 2 3 31 32]) = X34([1 2 3 31 32]);
x34_dft = real(fft(X34_trunc, 1));
err_dft_34 = mean((x34 - x34_dft).^2);
mprintf("7.34 MSE (DFT, k0=27) = %.4f\n", err_dft_34);

// Test 7.35: x(n) = a^n cos(2*pi*f0*n + phi), a=0.8, f0=0.05, phi=0, N=32
n35 = 0:31;
x35 = (0.8 .^ n35) .* cos(2 * %pi * 0.05 * n35);
C35 = dct_via_dft(x35);
C35_trunc = C35; C35_trunc(6:$) = 0;
x35_dct = idct_via_dft(C35_trunc);
X35 = fft(x35, -1);
X35_trunc = zeros(1, 32);
X35_trunc([1 2 3 31 32]) = X35([1 2 3 31 32]);
x35_dft = real(fft(X35_trunc, 1));
mprintf("7.35 MSE (DCT, k0=27) = %.6f\n", mean((x35 - x35_dct).^2));
mprintf("7.35 MSE (DFT, k0=27) = %.6f\n", mean((x35 - x35_dft).^2));

// --- Problem 7.28: Frequency-domain sampling of a^|n|, L=10 ---
L28 = 10; a28 = 0.95; n28 = -L28:L28;
x28 = a28 .^ abs(n28);
for N28 = [30, 15]
    k28 = 0:(N28 - 1);
    wk28 = 2 * %pi * k28 / N28;
    ck28 = (1 / N28) * (x28 * exp(-%i * n28' * wk28));
    xt28 = real(ck28 * exp(%i * k28' * (2 * %pi * n28 / N28)));
    mprintf("7.28 N=%d max(|x_tilde - x|) = %.6f\n", N28, max(abs(xt28 - x28)));
end

// --- Problem 7.29: x(n)=0.8^|n| aliased sequence ---
a29 = 0.8; N29 = 20; k29 = 0:(N29 - 1);
Xk29 = (1 - a29^2) ./ (1 - 2 * a29 * cos(2 * %pi * k29 / N29) + a29^2);
xn29 = real(fft(Xk29, 1));
n29 = 0:(N29 - 1);
xp29_exact = (a29.^n29 + a29.^(N29 - n29)) / (1 - a29^N29);
mprintf("7.29 N=20 max(|IDFT - x_p|) = %.3e\n", max(abs(xn29 - xp29_exact)));

// --- Problem 7.30: AM signal DFT peak indices ---
n30 = 0:255;
xam30 = (cos(2*%pi*(1/18)*n30) + cos(2*%pi*(5/128)*n30)) .* cos(2*%pi*(50/128)*n30);
X30b = abs(fft(xam30(1:128), -1));
[mx30, idx30] = gsort(X30b);
mprintf("7.30(b) Top 4 DFT bins (0-based): %s\n", strcat(string(idx30(1:4) - 1), ", "));

// --- Problem 7.31: 6-term Fourier series of sawtooth ---
t64 = (0:63) / 32;
x64 = zeros(1, 64);
for m = 1:6
    x64 = x64 + ((-1)^(m+1) / m) * sin(m * %pi * t64);
end
x64 = (2 / %pi) * x64;
mprintf("7.31(b) N=64 max|x64| = %.4f\n", max(abs(x64)));
