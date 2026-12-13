// =========================================================================
// DSP Lab 7 - Exercise 6: Circular Convolution in Scilab (FFT vs Direct)
// =========================================================================
clc; clear;

// Method A: Circular convolution using FFT
function y = circonv_fft(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    if length(x) <> length(h) then
        error("Sequences must have the same length.");
    end
    X = fft(x, -1);
    H = fft(h, -1);
    y = fft(X .* H, 1);
    if isreal(x) & isreal(h) then
        y = real(y);
    end
endfunction

// Method B: Direct time-domain circular convolution (without DFT/FFT)
function y = circonv_direct(x, h)
    x = matrix(x, 1, -1);
    h = matrix(h, 1, -1);
    N = length(x);
    if N <> length(h) then
        error("Sequences must have the same length.");
    end
    y = zeros(1, N);
    for m = 0:(N - 1)
        s = 0;
        for n = 0:(N - 1)
            idx = pmodulo(m - n, N) + 1;
            s = s + x(n + 1) * h(idx);
        end
        y(m + 1) = s;
    end
endfunction

// --- Verification ---
// Test 1: Sequences from Exercise 4
g = [1, 2, 1, -1];
h = [0, 1/3, -1/3, 1/3];
y_fft_1 = circonv_fft(g, h);
y_dir_1 = circonv_direct(g, h);

disp("Test 1 (Exercise 4 sequences):");
mprintf("circonv_fft    = [%s]\n", strcat(string(clean(y_fft_1)), ", "));
mprintf("circonv_direct = [%s]\n", strcat(string(clean(y_dir_1)), ", "));
mprintf("Max abs diff   = %.3e\n", max(abs(y_fft_1 - y_dir_1)));

// Test 2: Random length-16 sequences
rand("seed", 42);
x_rand = rand(1, 16);
h_rand = rand(1, 16);
y_fft_2 = circonv_fft(x_rand, h_rand);
y_dir_2 = circonv_direct(x_rand, h_rand);

disp("Test 2 (Random 16-point sequences):");
mprintf("Max abs diff   = %.3e\n", max(abs(y_fft_2 - y_dir_2)));
