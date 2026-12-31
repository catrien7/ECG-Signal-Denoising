
%% Chebyshev Type II Low-Pass Filter (Muscle Noise EMG)

function filteredECG = chebyshevLowPassFilter(ECGSignal)

%% 1. Filter Design

% Specifications
Fs = 360;           % Sampling Frequency
Fp = 100;           % Passband Edge Frequency
Fstop = 110;        % Stopband Edge Frequency

Rp = 0.5;           % Passband Attenuation (dB)
Rs = 20;            % Stopband Attenuation (dB)


% Prewarping Frequencies (Bilinear Transform)
Wp = 2*Fs*tan(pi*Fp/Fs);  % % analog passband freq
Ws = 2*Fs*tan(pi*Fstop/Fs);  % analog stopband freq


% Calculate Filter Order Manually
Rf= Ws/Wp;
N = ceil(acosh(sqrt((10^(Rs/10)-1)/(10^(Rp/10)-1))) / acosh(Rf)); 
fprintf(' Chebyshev Type II Low-Pass Filter (Baseline Wander less than 0.5 Hz)\n');
fprintf('Filter Order = %d\n',N);


% Normalized Stopband Frequency
Wn = Fstop/(Fs/2);


% Chebyshev Type II Filter Design
[z,p,k] = cheby2(N,Rs,Wn,'low');


% Convert Zeros, Poles and Gain to Second-Order Sections
[sos,g] = zp2sos(z,p,k);


%% 2. Filter Coefficients

disp('Second-Order Sections (SOS):');
disp(sos);

disp('Filter Gain:');
disp(g);

%% 3. Plotting
plotFilterAnalysis(sos,g,z,p,Fs,"Chebyshev Type II Low Pass Filter");

%% Apply Filter to ECG Signal

filteredECG = filtfilt(sos,g,ECGSignal);

end
