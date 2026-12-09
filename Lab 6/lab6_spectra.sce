// Lab 6: discrete-time amplitude and phase spectra
clear; clc;
w = linspace(-%pi, %pi, 1001);
z = exp(-%i*w);

// Exercise 3
X31 = 1 ./ (1 - 0.1*z);
X32 = 1 + z + z.^2 + z.^3;
scf(1); clf();
subplot(2,2,1); plot(w/%pi, abs(X31)); xtitle("x1[n]: magnitude", "omega/pi", "|X1|");
subplot(2,2,2); plot(w/%pi, atan(imag(X31), real(X31))); xtitle("x1[n]: phase", "omega/pi", "angle (rad)");
subplot(2,2,3); plot(w/%pi, abs(X32)); xtitle("x2[n]: magnitude", "omega/pi", "|X2|");
subplot(2,2,4); plot(w/%pi, atan(imag(X32), real(X32))); xtitle("x2[n]: phase", "omega/pi", "angle (rad)");

// Exercise 4: impulse-response spectrum
H = 1 ./ (1 + 0.1*z + 0.2*z.^2);
scf(2); clf();
subplot(2,1,1); plot(w/%pi, abs(H)); xtitle("Exercise 4: magnitude", "omega/pi", "|H|");
subplot(2,1,2); plot(w/%pi, atan(imag(H), real(H))); xtitle("Exercise 4: phase", "omega/pi", "angle (rad)");

// Exercise 5: output spectrum for x[n] = 0.5^n u[n]
Y = (1 + z) ./ (1 - 0.5*z);
scf(3); clf();
subplot(2,1,1); plot(w/%pi, abs(Y)); xtitle("Exercise 5: magnitude", "omega/pi", "|Y|");
subplot(2,1,2); plot(w/%pi, atan(imag(Y), real(Y))); xtitle("Exercise 5: phase", "omega/pi", "angle (rad)");
