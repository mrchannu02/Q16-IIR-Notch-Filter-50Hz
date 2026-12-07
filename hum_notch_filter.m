clc; clear; close all;
warning('off', 'dsp:designNotchPeakIIR:legacyFunctionRemoval');  % hide "iirnotch will be removed" notice

%% STEP 0: Load the audio
% hum_audio.wav = real voice recording + 50 Hz hum (made by make_hum_audio.m)
[x, fs] = audioread('hum_audio.wav');
x = x(:,1);                 % use one channel
N = length(x);
fprintf('Loaded hum_audio.wav: %.1f s, fs = %d Hz\n\n', N/fs, fs);

%% (a) DESIGN the notch filter
f0 = 50;                    % hum frequency (Hz)
Q  = 30;                    % quality factor
w0 = f0/(fs/2);             % normalised frequency
bw = w0/Q;                  % bandwidth = f0/Q
[b, a] = iirnotch(w0, bw);  % b = numerator, a = denominator
fprintf('(a) Notch at %d Hz, Q = %d, bandwidth = %.2f Hz\n', f0, Q, f0/Q);
fprintf('    b = [%.6f  %.6f  %.6f]\n', b);
fprintf('    a = [%.6f  %.6f  %.6f]\n\n', a);

% Pole-zero plot: zeros ON the unit circle at 50 Hz, poles just inside.
% At fs = 44.1 kHz, 50 Hz is a tiny angle, so the right panel zooms in near z = 1.
figure;
subplot(1,2,1); zplane(b, a); title('(a) Pole-zero plot');
subplot(1,2,2); zplane(b, a); title('(a) Zoom near z = 1');
th = 2*pi*f0/fs;                                 % 50 Hz as an angle
axis normal;                                     % allow a stretched (non-square) zoom
axis([1-6*th^2 1+2*th^2 -1.5*th 1.5*th]);

%% (b) RECURSIVE DIFFERENCE EQUATION
% y[n] = b0*x[n] + b1*x[n-1] + b2*x[n-2] - a1*y[n-1] - a2*y[n-2]
% Two zeros are padded in front so the loop can start at the very first
% sample (past inputs/outputs before the signal starts are taken as 0).
xp = [0; 0; x];
yp = zeros(N+2, 1);
for n = 3:N+2
    yp(n) = b(1)*xp(n) + b(2)*xp(n-1) + b(3)*xp(n-2) ...
          - a(2)*yp(n-1) - a(3)*yp(n-2);
end
y = yp(3:end);              % remove the padding
% Check against MATLAB's built-in:
y_check = filter(b, a, x);
fprintf('(b) Max difference from filter(): %.2e (should be ~0)\n\n', max(abs(y - y_check)));

%% (c) COMPARE SPECTRA
% The first 0.5 s is skipped because the notch takes a moment to settle
% (start-up transient), and a Hann window reduces spectral leakage.
skip = round(0.5*fs);
xs = x(skip+1:end);  ys = y(skip+1:end);  M = length(xs);
win  = 0.5 - 0.5*cos(2*pi*(0:M-1)'/(M-1));     % Hann window
nfft = 2^nextpow2(M);
f  = (0:nfft/2)' * fs/nfft;
Xs = abs(fft(xs.*win, nfft));  Xs = Xs(1:nfft/2+1);
Ys = abs(fft(ys.*win, nfft));  Ys = Ys(1:nfft/2+1);
X  = 20*log10(Xs/max(Xs) + eps);               % dB, same reference
Y  = 20*log10(Ys/max(Xs) + eps);

figure;
subplot(3,1,1); plot(f, X); xlim([0 1000]); ylim([-110 5]); grid on;
title('(c) Original spectrum'); xlabel('Hz'); ylabel('dB');
subplot(3,1,2); plot(f, Y); xlim([0 1000]); ylim([-110 5]); grid on;
title('(c) Filtered spectrum'); xlabel('Hz'); ylabel('dB');
subplot(3,1,3); plot(f, X, f, Y); xlim([30 70]); ylim([-110 5]); grid on;
title('(c) Zoom around 50 Hz'); xlabel('Hz'); ylabel('dB');
legend('Original', 'Filtered');

figure;
t = (0:N-1)/fs;
[~, ipk] = max(abs(y(skip:end)));                % centre the zoom on loud speech
tc = (ipk + skip) / fs;
plot(t, x, t, y); grid on; xlim([tc-0.05 tc+0.05]);
title('Time domain (100 ms zoom)'); xlabel('Time (s)'); legend('Original', 'Filtered');

%% (d) ATTENUATION and EFFECT ON OTHER FREQUENCIES
% Measured from the actual signals (50 Hz peak before vs after)
k = f > 48 & f < 52;
fprintf('(d) Measured reduction at 50 Hz (from spectra): %.1f dB\n', ...
        20*log10(max(Xs(k)) / max(Ys(k))));

% Filter response evaluated at the EXACT frequencies
fc = [50 40 45 55 60 100 500 1000];
Hc = freqz(b, a, fc, fs);
gc = 20*log10(abs(Hc(:)));
fprintf('    Filter gain at 50 Hz: %.1f dB (theory: -Inf, zero on unit circle)\n', gc(1));
for i = 2:length(fc)
    fprintf('    Gain at %4d Hz      : %.3f dB\n', fc(i), gc(i));
end

% Compare spectra in the speech band (200 Hz to 4 kHz)
band = f > 200 & f < 4000;
fprintf('    Mean change in speech band (200 Hz-4 kHz): %.4f dB\n\n', mean(Y(band) - X(band)));

% Magnitude response on a fine frequency grid (0.005 Hz steps)
fh = linspace(0, 200, 40001);
H  = freqz(b, a, fh, fs);
figure; plot(fh, 20*log10(abs(H))); xlim([0 200]); ylim([-60 3]); grid on;
title('(d) Notch filter magnitude response'); xlabel('Hz'); ylabel('dB');

%% (e) EFFECT OF Q
Qs = [5 10 30 60];
fq = linspace(30, 70, 40001);          % fine grid (0.001 Hz steps)
figure; hold on;
fprintf('(e) Effect of Q\n');
for q = Qs
    [bq, aq] = iirnotch(w0, w0/q);
    Hq  = freqz(bq, aq, fq, fs);
    mag = 20*log10(abs(Hq));
    plot(fq, mag, 'DisplayName', ['Q = ' num2str(q)]);
    % measure -3 dB bandwidth and gain 5 Hz away from the notch
    idx = find(mag < -3);
    g2  = freqz(bq, aq, [45 55], fs);  % (needs 2+ frequencies; a single number means "no. of points")
    g45 = 20*log10(abs(g2(1)));
    fprintf('    Q = %2d -> -3 dB bandwidth = %.2f Hz (theory %.2f Hz), gain at 45 Hz = %.2f dB\n', ...
            q, fq(idx(end)) - fq(idx(1)), f0/q, g45);
end
xlim([30 70]); ylim([-40 2]); grid on; legend;
title('(e) Effect of Q on notch'); xlabel('Hz'); ylabel('dB');

%% Listen and save
fprintf('\nPlaying original, then filtered...\n');
sound(x, fs); pause(N/fs + 1); sound(y, fs); pause(N/fs);
audiowrite('filtered_audio.wav', y/max(abs(y)), fs);
fprintf('Saved filtered_audio.wav\n');
