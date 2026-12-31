
function plotFilterAnalysis(sos,g,z,p,Fs,filterName)

%% Generate Filter Responses

% Frequency Response
[H,f] = freqz(sos,8192,Fs);
H = g*H;

% Impulse Response
impulse = [1 zeros(1,999)];
h = g*sosfilt(sos,impulse);

% Step Response
stepInput = ones(1,1000);
stepResponse = g*sosfilt(sos,stepInput);

% Time Axis
t = (0:length(h)-1)/Fs;


%% Plot All Responses in One Figure

figure('Name',filterName,'NumberTitle','off');

% 1. Magnitude Response
subplot(2,3,1);

plot(f,20*log10(abs(H)+eps),'LineWidth',1.5);
grid on;

xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title('Magnitude Response');


% 2. Phase Response
subplot(2,3,2);

plot(f,unwrap(angle(H))*180/pi,'LineWidth',1.5);
grid on;

xlabel('Frequency (Hz)');
ylabel('Phase (Degrees)');
title('Phase Response');


% 3. Impulse Response
subplot(2,3,3);

plot(t,h,'LineWidth',1.5);
grid on;

xlabel('Time (Seconds)');
ylabel('Amplitude');
title('Impulse Response');


% 4. Step Response
subplot(2,3,4);

plot(t,stepResponse,'LineWidth',1.5);
grid on;

xlabel('Time (Seconds)');
ylabel('Amplitude');
title('Step Response');


% 5. Pole-Zero Diagram
subplot(2,3,5);

theta = linspace(0,2*pi,500);

plot(cos(theta),sin(theta),'k--','LineWidth',1);
hold on;

plot(real(z),imag(z),'ob','MarkerSize',7,'LineWidth',1.5);

plot(real(p),imag(p),'xr','MarkerSize',7,'LineWidth',1.5);

grid on;
axis equal;

xlabel('Real Part');
ylabel('Imaginary Part');
title('Pole-Zero Diagram');

legend('Unit Circle','Zeros','Poles');


% Overall Figure Title
sgtitle(filterName);

end
