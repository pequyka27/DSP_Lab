// =========================================================================
// DSP Lab 7 - Verification of Analytical Exercises 1 to 5 in Scilab
// =========================================================================
clc; clear;

// --- Exercise 1: DFT of 2-point and 4-point signals ---
x1a = [20, 5];
X1a = fft(x1a, -1);
disp("Exercise 1a - X(k):");
disp(X1a);

x1b = [3, 2, 5, 1];
X1b = fft(x1b, -1);
disp("Exercise 1b - X(k):");
disp(X1b);

// --- Exercise 2: 9-point real signal DFT odd samples from even samples ---
X2_even = [3.1, 0, 2.5 + 4.6*%i, 0, -1.7 + 5.2*%i, 0, 9.3 + 6.3*%i, 0, 5.5 - 8.0*%i];
X2 = X2_even;
N2 = 9;
for k = 1:2:(N2-1)   // odd indices k = 1, 3, 5, 7 (0-based)
    X2(k + 1) = conj(X2(N2 - k + 1));
end
disp("Exercise 2 - Complete 9-point DFT X(k):");
disp(X2);
x2 = fft(X2, 1);
disp("Exercise 2 - Max imaginary part of IDFT (should be ~0):");
disp(max(abs(imag(x2))));

// --- Exercise 3: Circular frequency shift ---
X3 = [5, 6, 1, 2, 9];
N3 = 5;
x3 = fft(X3, 1);
n3 = 0:(N3 - 1);
W5 = exp(-2 * %i * %pi / N3);
g3 = (W5 .^ (-2 * n3)) .* x3;
G3 = fft(g3, -1);
disp("Exercise 3 - G(k) (direct computation):");
disp(clean(G3));

// --- Exercise 4: 4-point circular convolution ---
g4 = [1, 2, 1, -1];
h4 = [0, 1/3, -1/3, 1/3];
y4_fft = real(fft(fft(g4, -1) .* fft(h4, -1), 1));
disp("Exercise 4 - 4-point circular convolution:");
disp(clean(y4_fft));

// --- Exercise 5: 20-point sinusoid x(n) = sin(2*pi*2*n/20) ---
N5 = 20;
n5 = 0:(N5 - 1);
k5 = 0:(N5 - 1);
x5 = sin(2 * %pi * 2 * n5 / N5);
X5 = fft(x5, -1);

disp("Exercise 5 - Nonzero DFT coefficients [k, Re, Im]:");
for idx = 1:N5
    if abs(X5(idx)) > 1e-10 then
        disp([idx - 1, real(X5(idx)), imag(X5(idx))]);
    end
end

// Plot x(n) and |X(k)|, Im(X(k)) when graphics subsystem is available
if isdef("scf") then
    scf(0); clf();
    subplot(3, 1, 1);
    plot2d3(n5, x5);
    plot(n5, x5, "bo");
    xtitle("Exercise 5(a): Signal x(n) = sin(2*pi*2*n/20), 0 <= n <= 19", "n", "x(n)");
    xgrid();

    subplot(3, 1, 2);
    plot2d3(k5, abs(X5));
    plot(k5, abs(X5), "ro");
    xtitle("Exercise 5(b): Magnitude Spectrum |X(k)|", "k", "|X(k)|");
    xgrid();

    subplot(3, 1, 3);
    plot2d3(k5, imag(X5));
    plot(k5, imag(X5), "go");
    xtitle("Exercise 5(b): Imaginary Part Im{X(k)}", "k", "Im{X(k)}");
    xgrid();
end
