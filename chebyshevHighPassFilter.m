%% Chebyshev Type II High-Pass Filter (Baseline Wander less than 0.5 Hz)

function filteredECG = chebyshevHighPassFilter(ECGSignal)

%% 1. Filter Design

% Specifications
Fs = 360;           % Sampling Frequency
Fp = 0.5;           % Passband Edge Frequency
Fstop = 0.4;        % Stopband Edge Frequency

Rp = 0.5;           % Passband Ripple (dB)
Rs = 20;            % Stopband Attenuation (dB)


% Prewarping Frequencies
Wp = 2*Fs*tan(pi*Fp/Fs);
Ws = 2*Fs*tan(pi*Fstop/Fs);

% Calculate Filter Order Manually
N = ceil(acosh(sqrt((10^(Rs/10)-1)/(10^(Rp/10)-1))) / acosh(Wp/Ws)); 
fprintf(' Chebyshev Type II High-Pass Filter (Baseline Wander less than 0.5 Hz)\n');
fprintf('Filter Order = %d\n',N);

% Normalized Stopband Frequency
Wn = Fstop/(Fs/2);

% Chebyshev Type II Filter Design
[z,p,k] = cheby2(N,Rs,Wn,'high');

% Convert Zeros, Poles and Gain to Second-Order Sections
[sos,g] = zp2sos(z,p,k);


%% 2. Filter Coefficients

disp('Second-Order Sections (SOS):');
disp(sos);

disp('Filter Gain:');
disp(g);


%% 3. Plotting
plotFilterAnalysis(sos,g,z,p,Fs,"Chebyshev Type II High-Pass Filter");


%% Apply Filter to ECG Signal

filteredECG = filtfilt(sos,g,ECGSignal);

end


