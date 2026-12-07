%% make_hum_audio.m
% Creates the test input for Q16.
% The speech is a REAL recording (wired microphone, 44.1 kHz).
% The recording setup did not pick up measurable mains hum, so a 50 Hz
% hum is ADDED here in software to simulate mains interference.
clc; clear; close all;

[v, fs] = audioread('voice_recording.wav');   % real voice recording
v = v(:,1);                                   % one channel
v = v - mean(v);                              % remove any DC offset
v = 0.6 * v / max(abs(v));                    % voice peak = 0.6

t   = (0:length(v)-1)' / fs;                  % time axis (s)
hum = 0.3 * sin(2*pi*50*t);                   % 50 Hz mains hum

x = v + hum;                                  % noisy recording
x = 0.95 * x / max(abs(x));                   % avoid clipping

audiowrite('hum_audio.wav', x, fs);
fprintf('Created hum_audio.wav: %.1f s, fs = %d Hz\n', length(x)/fs, fs);
fprintf('Voice peak 0.6, hum amplitude 0.3 at 50 Hz (before final scaling)\n');
