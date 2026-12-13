// =========================================================================
// DSP Lab 7 - Chapter 8 Examples & Algorithms in Scilab 2026.1.0
// (From Chapter78.pdf, Sections 8.1 - 8.4)
// =========================================================================
clc; clear;

// --- 1. Example 8.1.1: 15-point DFT via 5 x 3 Divide-and-Conquer ---
function X = dft15_dc(x)
    x = matrix(x, 1, -1);
    L = 5; M = 3; N = 15;
    // Step 1: Store column-wise (5 x 3)
    arr = matrix(x, L, M);
    // Step 2: M-point (3-point) DFT of each row
    F = zeros(L, M);
    for l = 0:(L - 1)
        F(l + 1, :) = fft(arr(l + 1, :), -1);
    end
    // Step 3: Multiply by twiddle factors W_15^(l*q)
    G = zeros(L, M);
    for l = 0:(L - 1)
        for q = 0:(M - 1)
            G(l + 1, q + 1) = exp(-%i * 2 * %pi * l * q / N) * F(l + 1, q + 1);
        end
    end
    // Step 4: L-point (5-point) DFT of each column
    Xmat = zeros(L, M);
    for q = 0:(M - 1)
        Xmat(:, q + 1) = fft(G(:, q + 1), -1);
    end
    // Step 5: Read row-wise
    X = matrix(Xmat.', 1, N);
endfunction

rand("seed", 10);
x15 = rand(1, 15);
X15_dc = dft15_dc(x15);
X15_ref = fft(x15, -1);
mprintf("8.1.1 (N=15=5x3) max err = %.3e\n", max(abs(X15_dc - X15_ref)));

// --- 2. Section 8.1.3: Radix-2 Decimation-in-Time FFT ---
function X = radix2_dit_fft(x)
    x = matrix(x, 1, -1);
    N = length(x);
    if N == 1 then
        X = x;
        return;
    end
    F1 = radix2_dit_fft(x(1:2:$));  // even indices
    F2 = radix2_dit_fft(x(2:2:$));  // odd indices
    k = 0:(N/2 - 1);
    W = exp(-%i * 2 * %pi * k / N);
    G2 = W .* F2;
    X = [F1 + G2, F1 - G2];
endfunction

x16 = rand(1, 16);
mprintf("8.1.3 Radix-2 DIT (N=16) max err = %.3e\n", max(abs(radix2_dit_fft(x16) - fft(x16, -1))));

// --- 3. Section 8.2.1: DFT of Two Real Sequences via One Complex FFT ---
function [X1, X2] = two_real_fft(x1, x2)
    x1 = matrix(x1, 1, -1); x2 = matrix(x2, 1, -1);
    N = length(x1);
    X = fft(x1 + %i * x2, -1);
    X_rev = [X(1), X($:-1:2)]; // X((N-k)_N)
    X_conj = conj(X_rev);
    X1 = 0.5 * (X + X_conj);
    X2 = (1 / (2 * %i)) * (X - X_conj);
endfunction

r1 = rand(1, 16); r2 = rand(1, 16);
[R1, R2] = two_real_fft(r1, r2);
mprintf("8.2.1 Two-real FFT max err = %.3e\n", max([abs(R1 - fft(r1,-1)), abs(R2 - fft(r2,-1))]));

// --- 4. Section 8.2.2: 2N-Point Real DFT via One N-Point Complex FFT ---
function G = real_2N_fft(g)
    g = matrix(g, 1, -1);
    N = length(g) / 2;
    x1 = g(1:2:$);
    x2 = g(2:2:$);
    [X1, X2] = two_real_fft(x1, x2);
    k = 0:(N - 1);
    W2N = exp(-%i * 2 * %pi * k / (2 * N));
    G = [X1 + W2N .* X2, X1 - W2N .* X2];
endfunction

g32 = rand(1, 32);
mprintf("8.2.2 2N-pt Real FFT (2N=32) max err = %.3e\n", max(abs(real_2N_fft(g32) - fft(g32, -1))));

// --- 5. Section 8.3.1: Goertzel Algorithm (Eqs. 8.3.8 - 8.3.9) ---
function Xk = goertzel_bin(x, k)
    x = matrix(x, 1, -1);
    N = length(x);
    w = 2 * %pi * k / N;
    c = 2 * cos(w);
    v1 = 0; v2 = 0;
    for n = 0:(N - 1)
        v0 = c * v1 - v2 + x(n + 1);
        v2 = v1;
        v1 = v0;
    end
    // At n = N with x(N)=0: v(N) = c*v1 - v2, y(N) = v(N) - W_N^k * v1
    vN = c * v1 - v2;
    WN_k = exp(-%i * w);
    Xk = vN - WN_k * v1;
endfunction

X16_ref = fft(x16, -1);
err_g = abs(goertzel_bin(x16, 3) - X16_ref(4));
mprintf("8.3.1 Goertzel (k=3, N=16) err = %.3e\n", err_g);

// --- 6. Section 8.3.2: Chirp-z Transform via FFT (Eqs. 8.3.16 - 8.3.25) ---
function X = czt_fft(x, L, r0, theta0, R0, phi0)
    x = matrix(x, 1, -1);
    N = length(x);
    M = L + N - 1;
    Nfft = 2 ^ ceil(log2(M));
    V = R0 * exp(%i * phi0);
    n = 0:(N - 1);
    g = x .* ((r0 * exp(%i * theta0)) .^ (-n)) .* (V .^ (-n.^2 / 2));
    // Place h(0..L-1) at 1..L and h(-(N-1)..-1) at the wrapped end of Nfft
    h_pad = zeros(1, Nfft);
    h_pad(1:L) = V .^ ((0:(L - 1)).^2 / 2);
    if N > 1 then
        neg_idx = -(N - 1):-1;
        h_pad((Nfft - (N - 1) + 1):Nfft) = V .^ (neg_idx.^2 / 2);
    end
    g_pad = [g, zeros(1, Nfft - N)];
    y_all = fft(fft(g_pad, -1) .* fft(h_pad, -1), 1);
    y = y_all(1:L);
    k = 0:(L - 1);
    X = (V .^ (-k.^2 / 2)) .* y;
endfunction

// Test CZT on unit circle (r0=1, R0=1, theta0=0, phi0=2*pi/16, L=16 -> equals 16-pt DFT)
X_czt = czt_fft(x16, 16, 1, 0, 1, 2 * %pi / 16);
mprintf("8.3.2 Chirp-z (unit circle, N=16) max err = %.3e\n", max(abs(X_czt - X16_ref)));

// --- 7. Section 8.4: Fixed-Point Bit-Width Verification (Ex. 8.4.1 & 8.4.2) ---
N_q = 1024; nu = 10; SNR_target = 30;
// Ex 8.4.1: SNR = 10*log10(2^(2b) / N^2) = 3*(2b - 2*nu) >= 30
b_direct = (SNR_target / 3 + 2 * nu) / 2;
// Ex 8.4.2: SNR = 10*log10(2^(2b - nu - 1)) = 3*(2b - nu - 1) >= 30
b_scaled = (SNR_target / 3 + nu + 1) / 2;
mprintf("8.4.1 Direct DFT required bits (N=1024, 30dB) = %.1f bits\n", b_direct);
mprintf("8.4.2 Stage-scaled FFT required bits (N=1024, 30dB) = %.1f bits\n", b_scaled);
