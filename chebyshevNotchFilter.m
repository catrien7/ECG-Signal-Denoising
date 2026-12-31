
%% Chebyshev Type II Notch Filter (Power Line Interference 50 Hz)

function filteredECG = chebyshevNotchFilter(ECGSignal)

%% 1. Filter Design

% Specifications
Fs = 360;           % Sampling Frequency

Fp1 = 48;           % Lower Passband Edge
Fp2 = 52;           % Upper Passband Edge

Fstop1 = 49;        % Lower Stopband Edge
Fstop2 = 51;        % Upper Stopband Edge

Rp = 0.5;           % Passband Attenuation (dB)
Rs = 10;            % Stopband Attenuation (dB)


% Prewarping Frequencies
Wp1 = 2*Fs*tan(pi*Fp1/Fs);
Wp2 = 2*Fs*tan(pi*Fp2/Fs);

Ws1 = 2*Fs*tan(pi*Fstop1/Fs);
Ws2 = 2*Fs*tan(pi*Fstop2/Fs);


% Band-Stop to Low-Pass Transformation
B = Ws2 - Ws1;
W0 = sqrt(Ws1*Ws2);

Wp_lp1 = B*Wp1/abs(W0^2-Wp1^2);
Wp_lp2 = B*Wp2/abs(W0^2-Wp2^2);

Wp_lp = max(Wp_lp1,Wp_lp2);
Ws_lp = 1;


% Calculate Filter Order Manually
N = ceil(acosh(sqrt((10^(Rs/10)-1)/(10^(Rp/10)-1))) / acosh(Ws_lp/Wp_lp));
fprintf(' Chebyshev Type II Notch Filter (Baseline Wander less than 0.5 Hz)\n');
fprintf('Filter Order = %d\n',N);


% Normalized Stopband Frequencies
Wn = [Fstop1 Fstop2]/(Fs/2);


% Chebyshev Type II Filter Design
[z,p,k] = cheby2(N,Rs,Wn,'stop');


% Convert Zeros, Poles and Gain to Second-Order Sections
[sos,g] = zp2sos(z,p,k);


%% 2. Filter Coefficients

disp('Second-Order Sections (SOS):');
disp(sos);

disp('Filter Gain:');
disp(g);

%% 3. Plotting
plotFilterAnalysis(sos,g,z,p,Fs,"Chebyshev Type II Notch Filter");


%% Apply Filter to ECG Signal

filteredECG = filtfilt(sos,g,ECGSignal);

end
