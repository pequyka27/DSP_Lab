// =========================================================================
// DSP Lab 7 - Exercise 7: Linear Convolution via Zero-Padded FFT in Scilab
// =========================================================================
clc; clear;

// Linear convolution using FFT with zero-padding
function y = linconv_fft(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    Lx = length(x);
    Lh = length(h);
    N_lin = Lx + Lh - 1;

    // Pad to next power of 2 >= N_lin for radix-2 FFT efficiency
    N_fft = 2 ^ ceil(log2(N_lin));
    x_pad = [x, zeros(1, N_fft - Lx)];
    h_pad = [h, zeros(1, N_fft - Lh)];

    Y = fft(x_pad, -1) .* fft(h_pad, -1);
    y_full = fft(Y, 1);
    y = y_full(1:N_lin);

    if isreal(x) & isreal(h) then
        y = real(y);
    end
endfunction

// --- Verification against Scilab conv() ---
// Test 1: Unequal-length deterministic sequences
x1 = [1, 2, 3, 4, 5];     // Length 5
h1 = [2, -1, 3];          // Length 3
y_fft_1 = linconv_fft(x1, h1);
y_conv_1 = conv(x1, h1);

disp("Test 1 (Deterministic unequal-length sequences):");
mprintf("linconv_fft = [%s]\n", strcat(string(clean(y_fft_1)), ", "));
mprintf("conv        = [%s]\n", strcat(string(y_conv_1), ", "));
mprintf("Max abs err = %.3e\n", max(abs(y_fft_1 - y_conv_1)));

// Test 2: Unequal-length random sequences (Lx = 50, Lh = 37)
rand("seed", 7);
x2 = rand(1, 50);
h2 = rand(1, 37);
y_fft_2 = linconv_fft(x2, h2);
y_conv_2 = conv(x2, h2);

disp("Test 2 (Random sequences, Lx=50, Lh=37):");
mprintf("Output length = %d\n", length(y_fft_2));
mprintf("Max abs err   = %.3e\n", max(abs(y_fft_2 - y_conv_2)));
