// =========================================================================
// DSP Lab 7 - Exercise 8: Comparison of Four Linear Convolution Methods
// =========================================================================
clc; clear;

// Helper for older Scilab versions without ifft()
if ~isdef("ifft") then
    function y = ifft(X)
        y = fft(X, 1);
    endfunction
end

rand("seed", 123);
x = rand(1, 126);
g = rand(1, 126);

// METHOD 1: Direct linear convolution (N_lin = 126 + 126 - 1 = 251)
tic();
y1 = conv(x, g);
t1 = toc();

// METHOD 2: 246-point FFT/IFFT (126 + 120 = 246 < 251 -> WRONG: aliasing)
tic();
X2 = fft([x, zeros(1, 120)]);
G2 = fft([g, zeros(1, 120)]);
Y2 = X2 .* G2;
y2 = real(ifft(Y2));
t2 = toc();

// METHOD 3: 251-point FFT/IFFT (126 + 125 = 251 -> prime length!)
tic();
X3 = fft([x, zeros(1, 125)]);
G3 = fft([g, zeros(1, 125)]);
Y3 = X3 .* G3;
y3 = real(ifft(Y3));
t3 = toc();

// METHOD 4: 256-point FFT/IFFT (126 + 130 = 256 = 2^8 -> power of 2!)
tic();
X4 = fft([x, zeros(1, 130)]);
G4 = fft([g, zeros(1, 130)]);
Y4 = X4 .* G4;
y4 = real(ifft(Y4));
t4 = toc();

mprintf("Length of y1 (conv)     = %d\n", length(y1));
mprintf("Length of y2 (N=246)    = %d\n", length(y2));
mprintf("Length of y3 (N=251)    = %d\n", length(y3));
mprintf("Length of y4 (N=256)    = %d\n", length(y4));

mprintf("Error Method 2 (first 246 vs y1(1:246)) = %.3e\n", max(abs(y2 - y1(1:246))));
mprintf("Error Method 3 (y3 vs y1)               = %.3e\n", max(abs(y3 - y1)));
mprintf("Error Method 4 (y4(1:251) vs y1)        = %.3e\n", max(abs(y4(1:251) - y1)));
mprintf("Tail of Method 4 max(|y4(252:256)|)     = %.3e\n", max(abs(y4(252:256))));
